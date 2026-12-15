"""Probe the public MHD flux, limiter, and full LF package independently."""

import argparse
import ctypes as ct
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import urllib.request

import numpy as np

from run import CH, FLAGS, GAMMA, HERE, ROOT, PTR, configure, initial_state, native, require, solve


SOURCE = "hyperbolic_ideal_mhd_2d.c"
PIN = json.loads((HERE.parent / "upstream.json").read_text())["IdealMHD"]
REVISION = PIN["revision"]
BLOB = PIN["variants"]["hyperbolic_ideal_mhd_2d"]["C"]
URL = f"https://raw.githubusercontent.com/lanyonai/IdealMHD/{REVISION}/implementations/{SOURCE}"
TOLERANCE = 1e-12


def populate(folder, source_dir):
    if source_dir is not None:
        data = (source_dir / SOURCE).read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=30) as response:
            data = response.read()
    actual = hashlib.sha1(b"blob " + str(len(data)).encode() + b"\x00" + data).hexdigest()
    require(actual == BLOB, f"Wrong public MHD Git blob: {actual}")
    (folder / SOURCE).write_bytes(data)
    return hashlib.sha256(data).hexdigest()


def compile_shared(folder, file, name, extra=()):
    compiler = os.environ.get("CC", "clang")
    link = ("-dynamiclib",) if sys.platform == "darwin" else ("-shared", "-fPIC")
    lib = folder / name
    subprocess.run([compiler, *FLAGS, *link, *extra, "-I", str(folder), str(file), "-lm", "-o",
                    str(lib)], check=True)
    return ct.CDLL(str(lib))


def states(random):
    rho = random.uniform(0.2, 2.0, size=(256, 3))
    thermal = random.uniform(0.2, 2.0, size=(256, 3))
    velocity = random.uniform(-1.0, 1.0, size=(256, 3, 3))
    magnetic = random.uniform(-1.0, 1.0, size=(256, 3, 3))
    psi = random.uniform(-0.1, 0.1, size=(256, 3))
    energy = thermal / (GAMMA - 1.0) + 0.5 * (rho * np.sum(velocity ** 2, axis=2) +
                                               np.sum(magnetic ** 2, axis=2))
    return np.concatenate((rho[:, :, None], rho[:, :, None] * velocity, magnetic,
                           energy[:, :, None], psi[:, :, None]), axis=2)


def reference(q, axis, chi):
    rho, m, b, e, psi = q[:, 0], q[:, 1:4], q[:, 4:7], q[:, 7], q[:, 8]
    u = m / rho[:, None]
    b2 = np.sum(b * b, axis=1)
    p = (GAMMA - 1.0) * (e - 0.5 * (np.sum(m * u, axis=1) + b2))
    ptotal = p + 0.5 * b2
    un, bn = u[:, axis], b[:, axis]
    flux = np.empty_like(q)
    flux[:, 0] = m[:, axis]
    flux[:, 1:4] = m * un[:, None] - b * bn[:, None]
    flux[:, 1 + axis] += ptotal
    flux[:, 4:7] = b * un[:, None] - u * bn[:, None]
    flux[:, 4 + axis] = psi
    flux[:, 7] = (e + ptotal) * un - bn * np.sum(u * b, axis=1)
    flux[:, 8] = chi ** 2 * bn
    a2, va2 = GAMMA * p / rho, b2 / rho
    transverse = np.sum(np.delete(b, axis, axis=1) ** 2, axis=1) / rho
    fast = np.sqrt(0.5 * (a2 + va2 + np.sqrt((a2 - va2) ** 2 + 4.0 * a2 * transverse)))
    return flux, np.maximum(chi, np.abs(un) + fast)


def scaled_error(output, expected):
    return np.abs(output - expected) / np.maximum(1.0, np.abs(expected))


def axis_probes(function, random, axis):
    q = states(random)
    outputs = np.empty((256, 10, 9))
    speeds = np.empty((256, 6))
    for i in range(len(q)):
        function(PTR(q[i].ctypes.data), axis, PTR(outputs[i].ctypes.data), PTR(speeds[i].ctypes.data))
    left, ls = reference(q[:, 0], axis, 1.0)
    right, rs = reference(q[:, 1], axis, 1.0)
    physical_lf = np.maximum(ls, rs)
    public_lf = np.max(np.abs(speeds[:, 2:4]), axis=1)
    public_gap = public_lf - physical_lf
    state_jump = q[:, 1] - q[:, 0]
    flux_jump = right - left
    ref_minus = 0.5 * (flux_jump - physical_lf[:, None] * state_jump)
    ref_plus = 0.5 * (flux_jump + physical_lf[:, None] * state_jump)
    flux_delta = scaled_error(outputs[:, 4:6], np.stack((ref_minus, ref_plus), axis=1))
    ref_flux = np.stack((left, right), axis=1)
    ref_flux[:, :, 8] *= CH * CH
    outputs[:, 0:4, 8] *= CH * CH
    a, b = q[:, 1] - q[:, 0], q[:, 2] - q[:, 1]
    slope = np.where((a > 0.0) & (b > 0.0), np.minimum(a, b),
                     np.where((a < 0.0) & (b < 0.0), np.maximum(a, b), 0.0))
    ref_traces = np.stack((q[:, 1] - 0.5 * slope, q[:, 1] + 0.5 * slope), axis=1)
    speed_tol = TOLERANCE * np.maximum(1.0, physical_lf)
    finite_gap = public_gap[np.isfinite(public_gap)]
    finite_waves = flux_delta[np.isfinite(flux_delta)]
    result = {
        "axis": "y" if axis else "x", "pairs": len(q),
        "native_flux_scaled_max": float(np.max(scaled_error(outputs[:, 0:2], ref_flux))),
        "pinned_corrected_flux_scaled_max": float(np.max(scaled_error(outputs[:, 2:4], ref_flux))),
        "native_speed_scaled_max": float(np.max(scaled_error(speeds[:, 0:2],
                                                np.maximum(CH, np.stack((ls, rs), axis=1))))),
        "native_trace_scaled_max": float(np.max(scaled_error(outputs[:, 6:8], ref_traces))),
        "pinned_trace_scaled_max": float(np.max(scaled_error(outputs[:, 8:10], ref_traces))),
        "nonzero_slopes": int(np.count_nonzero(slope)),
        "pinned_ch1_valid": bool(np.all(speeds[:, 4] == 1.0)),
        "pinned_ch3_valid": bool(np.all(speeds[:, 5] == 1.0)),
        "pinned_ch1_lf_speed_min_signed_gap": float(np.min(finite_gap)),
        "pinned_ch1_lf_speed_max_signed_gap": float(np.max(finite_gap)),
        "pinned_ch1_lf_speed_above": int(np.count_nonzero(public_gap > speed_tol)),
        "pinned_ch1_lf_speed_below": int(np.count_nonzero(public_gap < -speed_tol)),
        "pinned_ch1_lf_speed_nonfinite": int(np.count_nonzero(~np.isfinite(public_gap))),
        "pinned_ch1_lf_scaled_max": float(np.max(finite_waves)),
        "pinned_ch1_fluctuation_nonfinite": int(np.count_nonzero(~np.isfinite(flux_delta))),
        "pinned_speed_after_ch3_floor_scaled_max": float(np.nanmax(scaled_error(
            np.maximum(CH, public_lf), np.maximum(CH, physical_lf)))),
    }
    result["isolated_components_agree"] = all(result[key] <= TOLERANCE for key in (
        "native_flux_scaled_max", "pinned_corrected_flux_scaled_max", "native_speed_scaled_max",
        "native_trace_scaled_max", "pinned_trace_scaled_max")) and result["nonzero_slopes"] > 0
    result["public_full_lf_agrees"] = (result["pinned_ch1_lf_speed_above"] == 0 and
        result["pinned_ch1_lf_speed_below"] == 0 and result["pinned_ch1_lf_speed_nonfinite"] == 0 and
        result["pinned_ch1_lf_scaled_max"] <= TOLERANCE and result["pinned_ch1_fluctuation_nonfinite"] == 0)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--skip-adapter-run", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="ck-mhd2-probe-") as temp:
        folder = Path(temp)
        sha256 = populate(folder, args.source_dir)
        library = compile_shared(folder, HERE / "probe.c", "probe_shared")
        function = library.mhd2_probe
        function.argtypes = [PTR, ct.c_int, PTR, PTR]
        function.restype = None
        random = np.random.default_rng(41793)
        probes = [axis_probes(function, random, axis) for axis in (0, 1)]
        result = {"pin": REVISION, "git_blob": BLOB, "source_sha256": sha256, "seed": 41793,
                  "tolerance": TOLERANCE, "axes": probes, "timing_ratio_published": False}
        if all(p["isolated_components_agree"] for p in probes) and not args.skip_adapter_run:
            ck = native(folder)
            upstream = configure(compile_shared(folder, ROOT / "solver/mhd2.c", "mhd2_pinned_shared",
                                                ("-DCK_MHD2_PINNED_COMPONENTS",)))
            q = initial_state(128)
            q_bytes = q.tobytes()
            a, ar, *_ = solve(ck, q, 8)
            b, br, *_ = solve(upstream, q, 8)
            require(q.tobytes() == q_bytes, "MHD2 provider changed input bytes")
            gap = float(np.max(np.abs(a - b)))
            result["flux_minmod_adapter_at_128"] = {
                "max_abs_gap": gap, "native_steps": ar.steps, "adapter_steps": br.steps,
                "native_retries": ar.retries, "adapter_retries": br.retries,
                "native_flattened": ar.flattened, "adapter_flattened": br.flattened,
                "agrees": gap <= 1e-9 and ar.steps == br.steps and ar.retries == br.retries and
                          ar.flattened == br.flattened,
            }
        args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
