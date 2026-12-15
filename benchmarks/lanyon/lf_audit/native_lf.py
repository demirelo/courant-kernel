"""Inventory and call the pinned scalar-interface Lax–Friedrichs routines."""
from dataclasses import dataclass, field
import ctypes
import hashlib
import math
import os
from pathlib import Path
import re
import struct
import sys
from tempfile import mkdtemp

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "flux_audit"), str(HERE.parent)]

from inventory import Entry, blob_hash, read_manifest
from models import Model, model_for
from native import ADAPTER_HEADERS, DOUBLE_PTR, FLAGS, Compiler as FluxCompiler, CompilerError
from subset import check_structs, source_text, tokens

CACHE = Path(os.environ.get("CK_PDE_CACHE", HERE.parents[2] / ".lake/public-pde"))
RUNNABLE = ("standard_lf", "scalar_dg_named")
PARTS = ("wave_family", "speed_family", "left_fluctuation", "right_fluctuation")
EXPORTED = PARTS[1:]
STATUS = {1: "left_state_invalid", 2: "right_state_invalid", 4: "parameters_invalid",
          8: "rounding_mode_invalid", 16: "axis_invalid"}


def sha256(data):
    return hashlib.sha256(data).hexdigest()


@dataclass(frozen=True)
class AxisAPI:
    axis: str
    speed: str
    minus: str
    plus: str
    physical_flux: str


@dataclass(frozen=True)
class Pin:
    entry: Entry
    model: Model
    axes: tuple[str, ...]
    classification: str
    reason: str
    source_sha256: str
    interfaces: tuple[AxisAPI, ...]
    routine_prefix: str | None
    standard_api_missing: tuple[str, ...]
    scalar_equivalent_to: str | None
    source: bytes = field(repr=False)
    includes: tuple[str, ...] = field(repr=False)

    def record(self):
        return {
            "repository": self.entry.repository, "variant": self.entry.variant, "revision": self.entry.revision,
            "git_blob_sha1": self.entry.expected_blob, "source_sha256": self.source_sha256,
            "model_prefix": self.model.prefix, "classification": self.classification, "reason": self.reason,
            "routine_prefix": self.routine_prefix, "state_fields": list(self.model.state),
            "parameter_fields": list(self.model.parameters), "axes": list(self.axes),
            "interfaces": [vars(pair) for pair in self.interfaces],
            "standard_api_missing": list(self.standard_api_missing),
            "scalar_component_equivalent_to": self.scalar_equivalent_to,
        }


def definition(text, name):
    matches = re.findall(rf"\bstatic\s+inline\s+void\s+{re.escape(name)}\s*\(([^;{{}}]*)\)\s*\{{", text)
    if len(matches) > 1:
        raise ValueError(f"duplicate function definition {name}")
    return matches[0] if matches else None


def routine_names(stem, axis, parts=EXPORTED):
    return tuple(f"{stem}_{axis}_{part}" for part in parts)


def function_types(signature):
    parts = []
    for parameter in signature.split(","):
        match = re.fullmatch(r"\s*((?:const\s+)?\w+)\s*\*\s*\w+\s*", parameter)
        if not match:
            raise ValueError(f"unexpected pointer parameter {parameter!r}")
        parts.append(" ".join(match[1].split()))
    return tuple(parts)


def check_signature(model, text, stem, name, output):
    types = tuple(f"const {model.prefix}_{role}" for role in
                  ("coordinates", "coordinates", "state", "state", "parameters"))
    signature = definition(text, name)
    if signature is None or function_types(signature) != (*types, f"{stem}_{output}"):
        raise ValueError(f"incompatible scalar-interface signature for {name}")


def body_tokens(text, name, old, new):
    pattern = rf"\bstatic\s+inline\s+void\s+{re.escape(name)}\s*\(([^;{{}}]*)\)\s*\{{([^{{}}]*)\}}"
    match = re.search(pattern, text)
    if not match:
        raise ValueError(f"cannot compare definition {name}")
    return tokens((match[1] + "{" + match[2] + "}").replace(old, new))


def compare_scalar_components(model, text, dg, standard, reference):
    for axis in model.axes:
        for dg_name, name in zip(routine_names(dg, axis, PARTS), routine_names(standard, axis, PARTS), strict=True):
            if body_tokens(text, dg_name, dg, standard) != body_tokens(reference, name, standard, standard):
                raise ValueError(f"DG-named scalar routine differs from standard LF {dg_name}")


def inventory(cache=CACHE):
    """Read and verify offline C pins, then classify their declared component APIs."""
    entries, _ = read_manifest()
    verified = {}
    for entry in entries:
        if entry.kind != "C":
            continue
        source = entry.cache_path(Path(cache)).read_bytes()
        if blob_hash(source) != entry.expected_blob:
            raise ValueError(f"pin mismatch {entry.repository}/{entry.variant}")
        verified[entry.repository, entry.variant] = (entry, source, *source_text(source))

    rows = []
    for entry, source, text, includes in verified.values():
        model = model_for(entry.repository, entry.variant)
        check_structs(text, model)
        standard = model.prefix + "_lax_friedrichs"
        dg_degree = re.search(r"_dg_(p[12])$", entry.variant)
        dg = f"{model.prefix}_{dg_degree[1]}_dg" if dg_degree else None
        wave = model.prefix + "_wave_propagation"
        missing = tuple(name for axis in model.axes for name in routine_names(standard, axis)
                        if definition(text, name) is None)

        def complete(stem):
            return stem is not None and all(definition(text, name) is not None
                                             for axis in model.axes for name in routine_names(stem, axis))

        equivalent = None
        if not missing:
            stem, classification, reason = standard, "standard_lf", "Declared on the physical state"
        elif model.state == ("f",) and complete(dg):
            equivalent = model.prefix
            reference = verified[entry.repository, equivalent][2]
            compare_scalar_components(model, text, dg, standard, reference)
            stem, classification, reason = dg, "scalar_dg_named", "Scalar wave, speed and fluctuation formulas match standard LF"
        elif complete(wave):
            stem, classification, reason = wave, "wave_propagation", "Declares wave propagation instead of LF"
        else:
            stem, classification, reason = None, "unsupported", "Missing complete recognized left/right and speed APIs"

        pairs = []
        if stem is not None:
            for axis in model.axes:
                names = routine_names(stem, axis)
                if classification in RUNNABLE:
                    for name, output in zip(names, ("speed_family", "fluctuation", "fluctuation"), strict=True):
                        check_signature(model, text, stem, name, output)
                flux = f"{model.prefix}_{axis}_flux"
                if not definition(text, flux):
                    raise ValueError(f"missing matching physical flux {flux}")
                pairs.append(AxisAPI(axis, *names, flux))
        rows.append(Pin(entry, model, model.axes, classification, reason, sha256(source), tuple(pairs),
                        stem, missing, equivalent, source, includes))
    return tuple(rows)


def initializer(typename, name, fields, pointer, field_prefix=""):
    if not fields:
        return [f"  const {typename} {name} = {{}};"]
    values = [f".{field_prefix}{key} = " + ("NAN" if pointer is None else f"{pointer}[{i}]")
              for i, key in enumerate(fields)]
    return [f"  {typename} {name} = {{ " + ", ".join(values) + " };" if pointer is None else
            f"  const {typename} {name} = {{ " + ", ".join(values) + " };"]


def adapter(pin):
    prefix, stem = pin.model.prefix, pin.routine_prefix
    if pin.classification not in RUNNABLE:
        raise ValueError(f"no runnable LF adapter for {pin.entry.variant}")
    lines = [
        '#include "pin.c"', *(f"#include <{h}>" for h in ADAPTER_HEADERS),
        "#ifdef __FAST_MATH__", '#error "fast math is unsupported"', "#endif",
        "_Static_assert(sizeof(double) == 8 && FLT_RADIX == 2 && DBL_MANT_DIG == 53 &&",
        '  DBL_MIN_EXP == -1021 && DBL_MAX_EXP == 1024 && FLT_EVAL_METHOD == 0, "binary64 required");',
        "int ck_audit_lf(int axis, int guard, const double *cl, const double *cr, const double *p,",
        "                const double *ul, const double *ur, double *out) {",
        "  if (fegetround() != FE_TONEAREST) return 8;",
    ]
    model = pin.model
    for role, name in (("coordinates", "cl"), ("coordinates", "cr"), ("parameters", "p"),
                       ("state", "ul"), ("state", "ur")):
        lines.extend(initializer(f"{prefix}_{role}", name.upper(), model.fields[role], name))
    lines.extend([
        f"  int status = !{prefix}_state_valid(&UL);",
        f"  status |= (!{prefix}_state_valid(&UR)) << 1;",
        f"  status |= (!{prefix}_parameters_valid(&P)) << 2;",
        "  if (status) return status;",
    ])
    lines.append(f"  {stem}_speed_family speeds = {{ .speed1 = NAN, .speed2 = NAN }};")
    for name in ("minus", "plus"):
        lines.extend(initializer(f"{stem}_fluctuation", name, model.state, None, "fluctuation_"))
    for name in ("left", "right"):
        lines.extend(initializer(f"{prefix}_flux", name, model.state, None, "flux_"))
    lines.extend(["  int applied = 0;", "  switch (axis) {"])
    for i, pair in enumerate(pin.interfaces):
        lines.extend([f"    case {i}:",
                      f"      {pair.speed}(&CL, &CR, &UL, &UR, &P, &speeds);",
                      f"      {pair.physical_flux}(&CL, &P, &UL, &left);",
                      f"      {pair.physical_flux}(&CR, &P, &UR, &right);"])
        if model.kind in ("burgers", "advection"):
            if model.kind == "burgers":
                zero_speed = "UL.f == 0.0 && UR.f == 0.0"
            else:
                velocity = "a" if len(model.axes) == 1 else "a" + pair.axis
                zero_speed = f"P.{velocity} == 0.0"
            lines.extend([f"      if (guard && {zero_speed} && isfinite(left.flux_f) && left.flux_f == right.flux_f) {{",
                          "        minus.fluctuation_f = plus.fluctuation_f = 0.0;",
                          "        applied = 1;", "        break;", "      }"])
        lines.extend([f"      {pair.minus}(&CL, &CR, &UL, &UR, &P, &minus);",
                      f"      {pair.plus}(&CL, &CR, &UL, &UR, &P, &plus);", "      break;"])
    lines.extend(["    default: return 16;", "  }", "  out[0] = speeds.speed1;", "  out[1] = speeds.speed2;",
                  "  out[2] = (double)applied;"])
    output = (f"{name}.{prefix}{state}" for name, prefix in
              (("minus", "fluctuation_"), ("plus", "fluctuation_"), ("left", "flux_"), ("right", "flux_"))
              for state in model.state)
    lines.extend(f"  out[{i}] = {value};" for i, value in enumerate(output, 3))
    lines.extend(["  return 0;", "}", ""])
    return "\n".join(lines)


@dataclass(frozen=True)
class Result:
    status: int
    speed1: float
    speed2: float
    minus: dict[str, float]
    plus: dict[str, float]
    flux_left: dict[str, float]
    flux_right: dict[str, float]
    guarded: bool


class Compiled:
    def __init__(self, pin, call, metadata):
        self.pin = pin
        self.call = call
        self.metadata = metadata

    def __call__(self, axis, left, right, guarded=False):
        model = self.pin.model
        ordinal = self.pin.axes.index(axis)
        if guarded and model.kind not in ("burgers", "advection"):
            raise ValueError("a guard is defined only for scalar Burgers and advection")

        def values(names, inputs):
            data = tuple(float(inputs[name]) for name in names)
            if not all(math.isfinite(x) for x in data):
                raise ValueError("LF audit inputs must be finite")
            return data

        params = values(model.parameters, left)
        right_params = values(model.parameters, right)
        if any(struct.pack("<d", a) != struct.pack("<d", b) for a, b in zip(params, right_params, strict=True)):
            raise ValueError("the pin uses one parameter structure for both states")
        inputs = (values(model.axes, left), values(model.axes, right), params,
                  values(model.state, left), values(model.state, right))
        arrays = [(ctypes.c_double * len(data))(*data) for data in inputs]
        width = len(model.state)
        size = 3 + width * 4
        out = (ctypes.c_double * size)(*([math.nan] * size))
        status = self.call(ordinal, guarded, *arrays, out)
        groups = [dict(zip(model.state, out[i:i + width], strict=True)) for i in range(3, size, width)]
        return Result(status, out[0], out[1], *groups, status == 0 and out[2] == 1)


class Compiler(FluxCompiler):
    def __init__(self, cc, scratch):
        scratch = Path(scratch).resolve()
        scratch.mkdir(parents=True, exist_ok=True)
        super().__init__(str(cc), scratch)

    def compile(self, pin):
        """Build a field-name-based wrapper around the original C bytes."""
        if blob_hash(pin.source) != pin.entry.expected_blob or sha256(pin.source) != pin.source_sha256:
            raise ValueError(f"pin changed {pin.entry.variant}")
        adapter_bytes = adapter(pin).encode("ascii")
        directory = Path(mkdtemp(prefix=pin.entry.variant + "-", dir=self.scratch))
        (directory / "pin.c").write_bytes(pin.source)
        (directory / "adapter.c").write_bytes(adapter_bytes)
        self.register_headers(pin.includes, directory)
        library = directory / "lf.so"
        self.run(*FLAGS, *self.link_flags, "adapter.c", "-lm", "-o", library.name, directory=directory)
        try:
            call = ctypes.CDLL(str(library)).ck_audit_lf
        except (OSError, AttributeError) as exc:
            raise CompilerError(str(exc).replace(str(self.scratch), "<build>")) from exc
        call.argtypes = [ctypes.c_int, ctypes.c_int, *([DOUBLE_PTR] * 6)]
        call.restype = ctypes.c_int
        metadata = pin.record() | {"adapter_sha256": sha256(adapter_bytes), "compile_flags": list(FLAGS),
                                   "link_flags": list(self.link_flags + ("-lm",))}
        return Compiled(pin, call, metadata)
