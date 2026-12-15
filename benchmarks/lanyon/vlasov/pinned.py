"""Build and exercise one verified Lanyon flux adapter per variant."""

import ctypes as ct
import hashlib
import json
from pathlib import Path
import re
import subprocess
import urllib.request

import numpy as np

HERE = Path(__file__).resolve().parent
MANIFEST = HERE.parent / "upstream.json"
AXES = ("x", "y", "z")
FIELDS = ("Ex", "Ey", "Ez")
DP = ct.POINTER(ct.c_double)
TOLERANCE = 1e-12
VARIANTS = ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))


def tag(nx, nv):
    return f"{nx}x{nv}v"


def verify(data, expected):
    blob = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
    if blob != expected:
        raise ValueError(f"Git blob mismatch ({blob} instead of {expected})")


def struct_members(source, type_name):
    match = re.search(r"typedef struct\s*\{([^}]+)\}\s*" + re.escape(type_name) + r"\s*;", source)
    if not match:
        raise ValueError(f"Missing {type_name}")
    return re.findall(r"\bdouble\s+(\w+)\s*;", match[1])


def adapter_text(name, coordinates, fields):
    coord_init = ", ".join(f".{axis} = point[{i}]" for i, axis in enumerate(coordinates))
    state_init = ", ".join(f".{field} = E[{i}]" for i, field in enumerate(fields))
    calls = "\n".join(f"    case {i}: {name}_{axis}_flux(&C, &P, &U, &F); break;"
                      for i, axis in enumerate(coordinates))
    outputs = "\n".join(f"    out[{i}] = F.flux_{field};"
                        for i, field in enumerate(("f", *fields)))
    return f"""#include <math.h>
#define main lanyon_unused_main
#include <{name}.c>
#undef main

int probe(unsigned axis, const double *point, const double *E, double f, double q, double m, double *out)
{{
    const {name}_coordinates C = {{{coord_init}}};
    const {name}_parameters P = {{.q = q, .m = m}};
    const {name}_state U = {{.f = f, {state_init}}};
    {name}_flux F = {{{', '.join(f'.flux_{field} = NAN' for field in ('f', *fields))}}};
    switch (axis) {{
{calls}
    default: return 0;
    }}
{outputs}
    return 1;
}}
"""


def discrepancy(got, target):
    finite = np.isfinite(got)
    normalized = np.abs(got - target) / np.maximum(1, np.abs(target))
    return {"max_normalized_error": float(np.max(normalized[finite])) if finite.any() else None,
            "failed": int(np.count_nonzero(~finite | (normalized > TOLERANCE))),
            "nonfinite": int(np.count_nonzero(~finite))}


def compare(lib, nx, nv):
    rng = np.random.default_rng(41953)
    count = 128
    coords = rng.uniform(-1, 1, (count, nx + nv)) + np.arange(nx + nv) * 0.2
    field = rng.uniform(0.11, 1.1, (count, nv)) * np.arange(1, nv + 1)
    field[::2, ::2] *= -1
    density = rng.uniform(0.1, 1.7, count)
    charge = np.where(np.arange(count) % 3 == 0, 2.0, -2.0)
    mass = 3.0
    expected = np.column_stack((coords[:, nx:nx + nx], charge[:, None] / mass * field)) * density[:, None]
    measured = np.empty((count, nx + nv, nv + 1))
    probe = lib.probe
    probe.argtypes = [ct.c_uint, DP, DP, ct.c_double, ct.c_double, ct.c_double, DP]
    probe.restype = ct.c_int
    for i, (point, electric) in enumerate(zip(coords, field)):
        for j in range(nx + nv):
            output = measured[i, j]
            rc = probe(j, point.ctypes.data_as(DP), electric.ctypes.data_as(DP), density[i],
                       charge[i], mass, output.ctypes.data_as(DP))
            if rc != 1:
                raise ValueError(f"Missing raw axis flux at axis {j}")
    axis_names = (*AXES[:nx], *("v" + axis for axis in AXES[:nv]))
    axis_gates = {axis: discrepancy(measured[:, j, 0], expected[:, j])
                  for j, axis in enumerate(axis_names)}
    field_values = measured[:, :, 1:]
    zero = discrepancy(field_values, np.zeros_like(field_values))
    zero["nonzero_values"] = int(np.count_nonzero(field_values))
    swapped = expected.copy()
    swapped[:, [0, nx]] = swapped[:, [nx, 0]]
    reversed_a = expected.copy()
    reversed_a[:, nx:] *= -1
    detected = {"swapped_axis": discrepancy(measured[:, :, 0], swapped)["failed"] > 0,
                "flipped_acceleration": discrepancy(measured[:, :, 0], reversed_a)["failed"] > 0}
    return {"seed": 41953, "samples": count, "axis_flux": axis_gates, "zero_field_flux": zero,
            "mutation_detected": detected,
            "pass": all(a["failed"] == 0 for a in axis_gates.values()) and zero["nonzero_values"] == 0
                    and all(detected.values())}


def collect(directory, local, compiler, flags):
    manifest = json.loads(MANIFEST.read_text())["ElectrostaticVlasov"]
    revision = manifest["revision"]
    results = {}
    for nx, nv in VARIANTS:
        variant = tag(nx, nv)
        name = "es_vlasov_" + variant
        filename = name + ".c"
        url = f"https://raw.githubusercontent.com/lanyonai/ElectrostaticVlasov/{revision}/implementations/{filename}"
        expected = manifest["variants"][name]["C"]
        record = {"url": url, "expected_git_blob": expected, "pass": False, "status": "error"}
        results[variant] = record
        try:
            if local:
                data = (local / filename).read_bytes()
            else:
                with urllib.request.urlopen(url, timeout=25) as response:
                    data = response.read()
            verify(data, expected)
            try:
                verify(data + b"\n", expected)
            except ValueError:
                record["altered_blob_detected"] = True
            else:
                raise ValueError("Altered Git blob passed validation")
            record["sha256"] = hashlib.sha256(data).hexdigest()
            source = data.decode()
            state_fields = struct_members(source, name + "_state")
            flux_fields = struct_members(source, name + "_flux")
            record["state_fields"] = state_fields
            record["flux_fields"] = flux_fields
            if state_fields != ["f", *FIELDS[:nv]] or flux_fields != ["flux_" + field for field in state_fields]:
                raise ValueError("Electric field layout differs from expected component count or names")
            coordinates = (*AXES[:nx], *("v" + axis for axis in AXES[:nv]))
            upstream = directory / filename
            adapter = directory / (name + "_adapter.c")
            library = directory / (name + ".so")
            upstream.write_bytes(data)
            adapter.write_text(adapter_text(name, coordinates, FIELDS[:nv]))
            subprocess.run([compiler, *flags, "-shared", "-fPIC", "-isystem", str(directory),
                            str(adapter), "-lm", "-o", str(library)], check=True, capture_output=True, text=True)
            record.update(compare(ct.CDLL(str(library)), nx, nv))
            record["status"] = "pass" if record["pass"] else "fail"
        except subprocess.CalledProcessError as error:
            record["failure"] = error.stderr or str(error)
        except Exception as error:
            record["failure"] = str(error)
            record["error_type"] = type(error).__name__
    return results
