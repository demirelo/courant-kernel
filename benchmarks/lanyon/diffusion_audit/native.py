"""Verified-pin C adapter. Map inputs and outputs to named public fields."""
import ctypes
import platform
import re
import subprocess

from model import sites

FLAGS = ("-std=c11", "-O2", "-fno-fast-math", "-ffp-contract=off")
LINK_FLAGS = ("-dynamiclib",) if platform.system() == "Darwin" else ("-shared", "-fPIC")
D = ctypes.c_double
PTR = ctypes.POINTER(D)
MUTANTS = ("wrong_sign", "wrong_row", "transpose", "missing_input", "wrong_spacing", "missing_output")


def signature_groups(model, normal):
    groups = []
    for i, axis in enumerate(model.axes):
        if normal == i:
            groups.append((("L" + axis, 0), ("R" + axis, 1)))
        else:
            transverse = i - int(i > normal)
            slot = 2 + 4 * transverse
            n = model.axes[normal]
            groups.append(tuple((normal_side + n + "_" + tangent_side + axis, slot + 2 * a + b)
                                for a, normal_side in enumerate("LR")
                                for b, tangent_side in enumerate("LR")))
    return groups


def declaration_tokens(text):
    return re.findall(r"[A-Za-z_]\w*|[^\s]", text)


def parse_axes(model, data):
    """Check the exact set and types of the audited directional entry points."""
    source = data.decode("ascii")
    prefix = model.prefix
    found = re.findall(
        rf"\bstatic\s+inline\s+void\s+({prefix}_[A-Za-z0-9]+_diffusive_flux"
        rf"|{prefix}_centered_diffusion_[A-Za-z0-9]+_interface_gradient)\s*\(([^{{}}]*)\)\s*\{{",
        source,
    )
    expected = {}
    for normal, axis in enumerate(model.axes):
        expected[f"{prefix}_{axis}_diffusive_flux"] = ", ".join((
            f"const {prefix}_coordinates *C", f"const {prefix}_parameters *P",
            f"const {prefix}_state *U", f"{prefix}_gradient *DU", f"{prefix}_diffusive_flux *diffusive_flux",
        ))
        names = []
        for group in signature_groups(model, normal):
            names.extend(f"const {prefix}_coordinates *C_{name}" for name, _ in group)
            names.extend(f"const {prefix}_state *U_{name}" for name, _ in group)
        names.extend((f"const {prefix}_parameters *P",
                      f"{prefix}_centered_diffusion_interface_gradient *interface_gradient"))
        expected[f"{prefix}_centered_diffusion_{axis}_interface_gradient"] = ", ".join(names)
    if len(found) != len(expected) or set(dict(found)) != set(expected):
        raise ValueError("missing, repeated or unexpected public diffusion axis")
    for name, args in found:
        if declaration_tokens(args) != declaration_tokens(expected[name]):
            raise ValueError(f"unexpected public signature {name}")


def adapter(model, mutation=None):
    if mutation is not None and (mutation not in MUTANTS or len(model.axes) != 3 or not model.tensor):
        raise ValueError("invalid negative control")
    prefix = model.prefix
    n = len(model.axes)
    parameter_indices = tuple(j * n + i for i in range(n) for j in range(n)) \
        if mutation == "transpose" else range(len(model.parameter_names))
    lines = [
        '#include "pin.c"',
        "#include <float.h>", "#include <fenv.h>", "#include <limits.h>",
        "#ifdef __FAST_MATH__", '#error "fast math is unsupported"', "#endif",
        '_Static_assert(CHAR_BIT == 8 && sizeof(double) == 8 && FLT_RADIX == 2 && DBL_MANT_DIG == 53',
        '    && DBL_MIN_EXP == -1021 && DBL_MAX_EXP == 1024 && FLT_EVAL_METHOD == 0,',
        '    "the audit requires binary64 double expressions");',
        "int ck_round_nearest(void) { return fegetround() == FE_TONEAREST; }",
        f"static {prefix}_parameters coeff(const double *q) {{",
        f"  return ({prefix}_parameters){{",
    ]
    lines.extend(f"    .{name} = {c}," for name, c in zip(model.advection_names, ("0.25", "-0.375", "0.625")))
    lines.extend(f"    .{name} = q[{i}]," for name, i in zip(model.parameter_names, parameter_indices, strict=True))
    lines.extend([
        "  };", "}",
        "int ck_parameters_valid(const double *q) {",
        f"  const {prefix}_parameters p = coeff(q);",
        f"  return {prefix}_parameters_valid(&p);", "}",
        "double ck_flux(int axis, const double *q, const double *values) {",
        f"  const {prefix}_parameters p = coeff(q);",
        f"  const {prefix}_coordinates at = {{",
        *(f"    .{a} = {value}," for a, value in zip(model.axes, ("0.875", "-0.6875", "0.28125"))),
        "  };",
        f"  const {prefix}_state u = {{.f = 0.375}};",
        f"  {prefix}_gradient g = {{",
        *(f"    .f_{a} = values[{i}]," for i, a in enumerate(model.axes)),
        "  };",
        f"  {prefix}_diffusive_flux f = {{.diffusive_flux_f = NAN}};",
        "  switch (axis) {",
    ])
    for i, axis in enumerate(model.axes):
        actual_axis = "y" if mutation == "wrong_row" and axis == "x" else axis
        lines.append(f"    case {i}: {prefix}_{actual_axis}_diffusive_flux(&at, &p, &u, &g, &f); break;")
    result = "-f.diffusive_flux_f" if mutation == "wrong_sign" else "f.diffusive_flux_f"
    count = len(sites(n, 0))
    lines.extend([
        "    default: return NAN;", "  }", f"  return {result};", "}",
        "void ck_gradient(int axis, const double *q, const double *coords, const double *values, double *out) {",
        f"  const {prefix}_parameters p = coeff(q);",
        f"  {prefix}_coordinates c[{count}];", f"  {prefix}_state u[{count}];",
        f"  {prefix}_centered_diffusion_interface_gradient g = {{",
        *(f"    .interface_f_{a} = NAN," for a in model.axes), "  };",
        f"  for (int i = 0; i < {count}; ++i) {{",
        *(f"    c[i].{a} = coords[{n} * i + {j}];" for j, a in enumerate(model.axes)),
        "    u[i].f = values[i];", "  }",
    ])
    if mutation == "missing_input":
        lines.append("  if (axis == 0) u[3].f = 0.0;")
    if mutation == "wrong_spacing":
        lines.append("  if (axis == 0) c[1].x = c[0].x + 2.0 * (c[1].x - c[0].x);")
    lines.append("  switch (axis) {")
    for i, axis in enumerate(model.axes):
        args = [f"&{kind}[{slot}]" for group in signature_groups(model, i)
                for kind in ("c", "u") for _, slot in group]
        args.extend(("&p", "&g"))
        lines.append(f"    case {i}: {prefix}_centered_diffusion_{axis}_interface_gradient("
                     + ", ".join(args) + "); break;")
    lines.extend(("    default: return;", "  }"))
    for i, axis in enumerate(model.axes):
        if mutation != "missing_output" or axis != "y":
            lines.append(f"  out[{i}] = g.interface_f_{axis};")
    return "\n".join(lines + ["}", ""])


def array(values):
    return (D * len(values))(*values)


class Public:
    def __init__(self, cc, model, data, build, mutation=None):
        """The caller verifies the pin digest before any source inspection."""
        parse_axes(model, data)
        dest = build / (mutation or model.variant)
        dest.mkdir()
        (dest / "pin.c").write_bytes(data)
        (dest / "adapter.c").write_text(adapter(model, mutation))
        command = [cc, *FLAGS, *LINK_FLAGS, "adapter.c", "-lm", "-o", "audit.so"]
        result = subprocess.run(command, cwd=dest, capture_output=True, text=True, timeout=60)
        if result.returncode:
            raise ValueError(result.stderr.strip().replace(str(build), "<build>"))
        mod = ctypes.CDLL(str(dest / "audit.so"))
        mod.ck_round_nearest.argtypes = []
        mod.ck_round_nearest.restype = ctypes.c_int
        if not mod.ck_round_nearest():
            raise ValueError("binary64 environment requires round-to-nearest")
        self._valid = mod.ck_parameters_valid
        self._flux = mod.ck_flux
        self._gradient = mod.ck_gradient
        self._valid.argtypes, self._valid.restype = (PTR,), ctypes.c_int
        self._flux.argtypes, self._flux.restype = (ctypes.c_int, PTR, PTR), D
        self._gradient.argtypes, self._gradient.restype = (ctypes.c_int, PTR, PTR, PTR, PTR), None

    def valid(self, q):
        return bool(self._valid(array(q)))

    def flux(self, axis, q, gradients):
        return self._flux(axis, array(q), array(gradients))

    def gradient(self, geo, q, states):
        coords = array(tuple(value for point in geo.coordinates for value in point))
        out = array((float("nan"),) * len(geo.coordinates[0]))
        self._gradient(geo.normal, array(q), coords, array(states), out)
        return tuple(out)


def compiler_provenance(cc):
    version = subprocess.check_output((cc, "--version"), text=True, timeout=10).splitlines()
    if not version or "clang" not in version[0].lower():
        raise ValueError("the audited compiler must be Clang")
    return {
        "version": version,
        "target": subprocess.check_output((cc, "-dumpmachine"), text=True, timeout=10).strip(),
        "architecture": platform.machine(), "platform": platform.platform(),
        "flags": (*FLAGS, *LINK_FLAGS, "-lm"),
        "binary64": {"mantissa_bits": 53, "float_eval_method": 0, "rounding": "FE_TONEAREST",
                     "contraction": "off", "fast_math": False},
    }
