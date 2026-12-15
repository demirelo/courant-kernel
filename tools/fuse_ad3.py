#!/usr/bin/env python3
"""Generate the stage-fused translation unit from the frozen AD3 solver."""

import argparse
import hashlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "solver" / "ck_ad3.c"
SOURCE_SHA256 = "24fb2a26557dfba35991690602ebf43cb3d308e24c59e516404f6b6bcab4aeb6"


def replace_once(source, before, after):
    if source.count(before) != 1:
        raise ValueError(f"expected one frozen anchor {before!r}")
    return source.replace(before, after, 1)


def line_definition(blend):
    if blend:
        name = "blend"
        args = "const double *base, double stage_weight, "
        stage = """    const double value = view.center[x] + evaluate(weight, view, x, xm, xp, terms);
    return base[x] + stage_weight * (value - base[x]);"""
        call = "base, stage_weight, "
    else:
        name = "forward"
        args = call = ""
        stage = "    return evaluate(weight, view, x, xm, xp, terms) + view.center[x];"
    point = f"""static inline double fused_{name}_at(const ck_ad3_row *weight, row_views view, {args}
                                      size_t x, size_t xm, size_t xp, unsigned terms)
{{
{stage}
}}

"""
    loop = f"""static inline void fused_{name}_line(const ck_ad3_row *weight, row_views view, size_t n,
                                     {args}double *restrict output, unsigned terms)
{{
    output[0] = fused_{name}_at(weight, view, {call}0, n - 1, 1, terms);
    for (size_t x = 1; x + 1 < n; ++x) {{
        output[x] = fused_{name}_at(weight, view, {call}x, x - 1, x + 1, terms);
    }}
    output[n - 1] = fused_{name}_at(weight, view, {call}n - 1, n - 2, 0, terms);
}}
"""
    if blend:
        return point + loop
    # Keep a constant full-stencil mask available even if Clang leaves the
    # forward sweep out of line in the large row dispatch function.
    full = loop.replace("fused_forward_line(", "fused_forward_full_line(").replace(
        "double *restrict output, unsigned terms)", "double *restrict output)").replace(", terms);", ", 7);")
    return point + loop + "\n" + full


def fused_stencil(source):
    section_start = source.index("static inline void stencil_line(")
    stencil_start = source.index("static void stencil(", section_start)
    section_end = source.index("static bool repeat_eligible(", stencil_start)
    stencil = source[stencil_start:section_end]
    stencil = replace_once(
        stencil,
        "static void stencil(const ck_ad3_config *config, const double *restrict field,\n"
        "                    double *restrict delta, void *context)\n"
        "{\n    const ck_ad3_row weight = *(const ck_ad3_row *)context;",
        "static void fused_stencil(const ck_ad3_config *config, const ck_ad3_row *row_weight,\n"
        "                           const double *restrict field, const double *restrict base,\n"
        "                           double stage_weight, double *restrict next)\n"
        "{\n    const ck_ad3_row weight = *row_weight;",
    )
    begin = stencil.index("            double *output")
    end = stencil.index("\n        }\n", begin)
    loops = ["            double *output = next + at + row;",
             "            /* Dispatch once per row, with constant masks for common cases. */"]
    for blend in (False, True):
        name = "blend" if blend else "forward"
        args = "base + at + row, stage_weight, " if blend else ""
        loops.extend(("            } else {" if blend else "            if (base == NULL) {",
                      "                switch (terms) {"))
        for mask in (0, 1, 2, 4, 7) if blend else (0, 1, 2, 4):
            loops.append(f"                case {mask}: fused_{name}_line(&weight, view, n, {args}output, {mask}); break;")
        if not blend:
            loops.append("                case 7: fused_forward_full_line(&weight, view, n, output); break;")
        loops.extend((
            f"                default: fused_{name}_line(&weight, view, n, {args}output, terms); break;",
            "                }",
        ))
    loops.append("            }")
    return (source[:section_start] + line_definition(False) + "\n" + line_definition(True) + "\n" +
            stencil[:begin] + "\n".join(loops) + stencil[end:] + source[section_end:])


def fuse_driver(source):
    header = ("static ck_ad3_status run_repeated(const ck_ad3_config *config, size_t cells, const double *initial,\n"
              "                                  double *out, ck_ad3_stats *stats,")
    source = replace_once(source, header + " ck_ad3_rhs rhs, void *context)",
                          header + " const ck_ad3_row *row,\n"
                          "                                  ck_ad3_rhs rhs, void *context)")
    start = source.index("        rhs(config, base, first, context);")
    end = source.index("        double *old = base;", start)
    generic_stages = "".join("    " + line for line in source[start:end].splitlines(keepends=True))
    source = (source[:start] + """        if (row != NULL) {
            fused_stencil(config, row, base, NULL, 0, first);
            fused_stencil(config, row, first, base, 0.25, second);
            fused_stencil(config, row, second, base, 2.0 / 3, first);
        } else {
""" + generic_stages + "        }\n" + source[end:])
    call = "return run_repeated(config, cells, initial, out, stats,"
    row_call = call + " stencil, &row);"
    if source.count(row_call) != 2:
        raise ValueError("expected both frozen repeated-row calls")
    source = source.replace(row_call, call + " &row, NULL, NULL);")
    return replace_once(source, call + " rhs, context);", call + " NULL, rhs, context);")


def render():
    """Return a deterministic replacement for ck_ad3.c with the same exported symbols."""
    raw = SOURCE.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SOURCE_SHA256:
        raise ValueError("frozen AD3 source digest mismatch")
    source = fuse_driver(fused_stencil(raw.decode("utf-8")))
    return f"/* Generated by tools/fuse_ad3.py from ck_ad3.c SHA-256 {SOURCE_SHA256}. */\n" + source


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--output", type=Path, help="write to a new C source file")
    mode.add_argument("--check", type=Path, help="compare a generated C source file with a fresh render")
    args = parser.parse_args()
    try:
        expected = render().encode("utf-8")
        if args.check is not None:
            if args.check.read_bytes() != expected:
                raise ValueError("generated AD3 source differs")
        else:
            with args.output.open("xb") as stream:
                stream.write(expected)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
