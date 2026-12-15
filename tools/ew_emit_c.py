"""Emit explicit Euler waves and issue two authenticated solver sources."""

import argparse
import hashlib
import re
from pathlib import Path

import eu_emit_c as prior
import ew_synthesis as ew


ROOT = ew.ROOT
HERE = ROOT / "benchmarks/lanyon/ew_generated"
SOURCE = ROOT / ew.C_SOURCE
SWEEPS = HERE / "sweeps.c.inc"
DRIVER = ROOT / "solver/euler.c"
R38 = ROOT / "benchmarks/lanyon/eu_generated/generated.inc"
PROBE = ROOT / "benchmarks/lanyon/euler/probe.c"
PINNED_COMPONENTS = PROBE.with_name("euler_pinned.inc")
REVISION = "a736aa5f8b17efd225c4692404e2442361d06729"
PIN_GIT_BLOB = "0ccb1cf3ad6bdbca3d6a7bcedb54cb122b63814f"
PIN_REL = Path("CompressibleEuler") / REVISION / "implementations/compressible_euler_2d.c"
PIN_ROOTS = (ROOT.parents[1] / "work/public-pde", ROOT / ".lake/public-pde")
PINS = {
    DRIVER: "cfd91de865c0e412cff72e98568b058d484caac39e9f918912faaf41f19974f9",
    R38: "6c01165d2a9bd795fe07e1691dcbccc2287daeef453b9609dde66af63bf7c4c6",
    PROBE: "a0669f2f9fb77cefa94eccfb7a4696c6897bddfb7502b9e722490a18389cdb77",
    PINNED_COMPONENTS: "ffcc8421da5e3f946c9d67720bfbe2440578c57728ac0db7cd6fabfc41fee955",
}
_LAX = b"static inline ck_euler_state lax_face(face_state left, face_state right, double *max_speed)\n"
_UPDATE = b"static void update(void *opaque, size_t worker)\n"
_PROBE_STOP = b'#include "euler.c"\n'
_SWEEP_ARGUMENT = {
    f"{axis}_{term}": expr
    for axis in ("x", "y")
    for term, expr in (
        ("minus", "minus_wave.q[m]"),
        ("plus", "plus_wave.q[m]"),
        ("internal", "ew_internal(minus_trace.flux.q[m], plus_trace.flux.q[m])"),
    )
}
_SPEED = """    const double speed = fmax(left.speed, right.speed);
    if (speed > *max_speed) {
        *max_speed = speed;
    }
"""
_WAVE_DECL = """static inline void ew_waves(face_state left, face_state right, bool y_axis,
                            double *max_speed, ck_euler_state *minus, ck_euler_state *plus)
{
"""
_PUBLIC_COMPONENT = "compressible_euler_2d_wave_propagation"


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def git_blob(data):
    return hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()


def pin_source(path=None):
    if path is None:
        paths = [root / PIN_REL for root in PIN_ROOTS]
        path = next((p for p in paths if p.is_file()), None)
        if path is None:
            raise FileNotFoundError(f"Missing offline Euler pin: {PIN_REL}")
    data = Path(path).read_bytes()
    if git_blob(data) != PIN_GIT_BLOB:
        raise ValueError(f"Public Euler git blob changed: {path}")
    return data


def _read_pin(path):
    data = path.read_bytes()
    if sha256(data) != PINS[path]:
        raise ValueError(f"Reviewed source bytes changed: {path.relative_to(ROOT)}")
    return data


def _anchor(source, marker):
    if source.count(marker) != 1:
        raise ValueError(f"Expected one splice anchor: {marker!r}")
    return source.index(marker)


def shared_sweeps(sweep_mutation=None):
    if sweep_mutation is not None and sweep_mutation not in _SWEEP_ARGUMENT:
        raise ValueError(f"Unknown sweep mutation: {sweep_mutation}")
    template = SWEEPS.read_text()
    for name, expr in _SWEEP_ARGUMENT.items():
        slot = f"@{name.upper()}@"
        if template.count(slot) != 1:
            raise ValueError(f"Invalid sweep template slot: {slot}")
        template = template.replace(slot, "0.0" if name == sweep_mutation else expr)
    if re.search(r"@[A-Z_]+@", template):
        raise ValueError("Unresolved sweep template slot")
    return template


def _scalar_helpers(graph):
    rows = []
    for name in ("internal", "carry", "directional", "accumulated"):
        stage = graph.stage(name)
        names = {i.name: i.name for i in stage.inputs}
        params = ", ".join(f"double {n}" for n in names)
        body, roots, _ = prior._statement_code(stage, names)
        value, = roots.values()
        rows.append(f"static inline double ew_{name}({params})\n{{\n{body}\n    return {value};\n}}\n\n")
    return "".join(rows)


def _generated_waves(graph):
    names = {"left_u": "left.conserved.q[m]", "right_u": "right.conserved.q[m]",
             "left_flux": "left.flux.q[m]", "right_flux": "right.flux.q[m]",
             "speed": "speed"}
    body, roots, _ = prior._statement_code(graph.stage("wave"), names, indent=8)
    return (_WAVE_DECL + "    (void)y_axis;\n" + _SPEED +
            "    for (size_t m = 0; m < VARS; ++m) {\n" + body + "\n" +
            f'        minus->q[m] = {roots["minus"]};\n'
            f'        plus->q[m] = {roots["plus"]};\n'
            "    }\n}\n\n")


def _public_waves(wave_mutation):
    kinds = {f"{axis}_{term}" for axis in ("x", "y") for term in ("minus", "plus", "axis")}
    if wave_mutation is not None and wave_mutation not in kinds:
        raise ValueError(f"Unknown public wave mutation: {wave_mutation}")
    rows = [
        _WAVE_DECL, _SPEED,
        "    const compressible_euler_2d_state l = state(left.conserved.q);\n",
        "    const compressible_euler_2d_state r = state(right.conserved.q);\n",
        "    compressible_euler_2d_wave_propagation_fluctuation wminus, wplus;\n",
        "    if (y_axis) {\n",
    ]
    for axis in ("y", "x"):
        call_axis = ("x" if axis == "y" else "y") if wave_mutation == f"{axis}_axis" else axis
        for term, sign, other_sign in (("minus", "left", "right"), ("plus", "right", "left")):
            call_sign = other_sign if wave_mutation == f"{axis}_{term}" else sign
            rows.append(f"        {_PUBLIC_COMPONENT}_{call_axis}_{call_sign}_fluctuation"
                        f"(&origin, &origin, &l, &r, &gas, &w{term});\n")
        rows.append("    } else {\n" if axis == "y" else "    }\n")
    rows += ["    read_fluctuation(wminus, minus->q);\n", "    read_fluctuation(wplus, plus->q);\n", "}\n\n"]
    return "".join(rows)


def render(graph, *, sweep_mutation=None):
    """Render the direct-wave replacement, including its shared traversals."""
    ew.validate(graph)
    return ("/* Generated by tools/ew_emit_c.py from the typed Euler wave graph. */\n\n" +
            _generated_waves(graph) + _scalar_helpers(graph) + shared_sweeps(sweep_mutation))


def _sections():
    driver = _read_pin(DRIVER)
    start = _anchor(driver, prior.START)
    lax = _anchor(driver, _LAX)
    update = _anchor(driver, _UPDATE)
    if not start < lax < update:
        raise ValueError("Euler driver splice anchors out of order")
    generated = _read_pin(R38)
    probe = _read_pin(PROBE)
    end_probe = _anchor(probe, _PROBE_STOP)
    if not probe.endswith(_PROBE_STOP):
        raise ValueError("Euler probe include is not final")
    _read_pin(PINNED_COMPONENTS)
    generated_prefix = driver[:start] + generated[:_anchor(generated, _LAX)]
    public_prefix = probe[:end_probe] + driver[:lax]
    return generated_prefix, public_prefix, driver[update:]


def generated_source(graph=None, *, sweep_mutation=None):
    """Issue a full generated solver TU defining ck_euler_solve."""
    generated_prefix, _, suffix = _sections()
    if graph is None:
        graph = ew.synthesize()
    return generated_prefix + render(graph, sweep_mutation=sweep_mutation).encode() + suffix


def public_source(*, sweep_mutation=None, wave_mutation=None, pin_path=None):
    """Issue a full locally pinned solver TU defining lanyon_euler_solve."""
    pin_source(pin_path)
    _, public_prefix, suffix = _sections()
    replacement = (_public_waves(wave_mutation) + _scalar_helpers(ew.synthesize()) +
                   shared_sweeps(sweep_mutation))
    return public_prefix + replacement.encode() + suffix


def _function_body(source, name):
    """Read one simple, pinned public function definition."""
    pattern = r"(?m)^" + re.escape(name) + r"\([^{}]*\)\s*\{([^{}]*)\}"
    bodies = re.findall(pattern, source)
    if len(bodies) != 1:
        raise ValueError(f"Cannot identify one pinned definition for {name}")
    return bodies[0]


def recomputation_counts(pin_path=None):
    """Count spelled-out formulas in the pinned component call tree."""
    source = pin_source(pin_path).decode()
    counts = {}
    for axis in ("x", "y"):
        prefix = f"{_PUBLIC_COMPONENT}_{axis}_"
        waves = _function_body(source, prefix + "wave_family")
        speeds = _function_body(source, prefix + "speed_family")
        pair = tuple(_function_body(source, prefix + sign + "_fluctuation") for sign in ("left", "right"))
        wave_calls = sum(body.count(prefix + "wave_family(") for body in pair)
        speed_calls = sum(body.count(prefix + "speed_family(") for body in pair)
        flux_differences = wave_calls * len(re.findall(r"wave_family->wave[12]\.wave_\w+\s*=", waves))
        cached_face_speed_maxima = 1  # The same outer diagnostic maximum is also used by C's direct pair.
        counts[axis] = {
            "direct": {"flux_component_differences": 4, "flux_component_expressions_inlined": 0,
                       "acoustic_face_radius_expressions": 0, "sqrt_expressions": 0,
                       "wave_family_calls": 0, "speed_family_calls": 0,
                       "cached_face_speed_maxima": cached_face_speed_maxima},
            "pinned": {
                "flux_component_differences": flux_differences,
                "flux_component_expressions_inlined": 2 * flux_differences,
                "acoustic_face_radius_expressions": wave_calls * waves.count("fmax(fmax(fabs(")
                                                   + speed_calls * speeds.count("fmax(fmax(fabs("),
                "sqrt_expressions": wave_calls * waves.count("sqrt(") + speed_calls * speeds.count("sqrt("),
                "wave_family_calls": wave_calls, "speed_family_calls": speed_calls,
                "cached_face_speed_maxima": cached_face_speed_maxima,
            },
        }
    return {
        "scope": "One interior face and all four components. Excludes trace physical evaluations. "
                 "Counts source expressions before compiler optimizations.",
        "axes": counts,
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args(argv)
    data = render(ew.synthesize()).encode()
    if args.check:
        if SOURCE.read_bytes() != data:
            parser.exit(1, f"Stale C source: {SOURCE.relative_to(ROOT)}\n")
    else:
        SOURCE.write_bytes(data)


if __name__ == "__main__":
    main()
