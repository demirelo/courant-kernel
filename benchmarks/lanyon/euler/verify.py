"""Check Euler conservation, rotation symmetry, reference fields and public components."""

import ctypes as c

import numpy as np

from reference import GAMMA, cell_averages, conserved, pressure, star
PTR = c.POINTER(c.c_double)


CASES = {
    "sonic_sod": ((1.0, 0.75, 1.0), (0.125, 0.0, 0.1), 0.3, 0.2),
    "double_rarefaction": ((1.0, -2.0, 0.4), (1.0, 2.0, 0.4), 0.5, 0.15),
}


def pointer(array):
    return array.ctypes.data_as(PTR)


def physical(q, axis):
    normal = axis + 1
    p = pressure(q)
    velocity = q[normal] / q[0]
    flux = np.array([q[normal], velocity * q[1], velocity * q[2], velocity * (q[3] + p)])
    flux[normal] += p
    speed = abs(velocity) + np.sqrt(GAMMA * p / q[0])
    return flux, speed


def fluctuation(l, r, axis):
    fl, al = physical(l, axis)
    fr, ar = physical(r, axis)
    a = max(al, ar)
    delta = r - l
    jump = fr - fl
    return 0.5 * (jump - a * delta), 0.5 * (jump + a * delta), a


def expected_probe(l, m, r, axis):
    d1, d2 = m - l, r - m
    slope = np.maximum(0, np.minimum(d1, d2)) + np.minimum(0, np.maximum(d1, d2))
    minus, plus, speed = fluctuation(l, r, axis)
    return np.concatenate((physical(l, axis)[0], physical(r, axis)[0], minus, plus,
                           m - 0.5 * slope, m + 0.5 * slope, [-speed, speed]))


def probe_components(lib):
    probe = lib.lanyon_euler_probe
    probe.argtypes = (c.c_int, PTR, PTR, PTR, PTR)
    probe.restype = None
    rng = np.random.default_rng(7828)
    primitive = rng.uniform([0.125, -2, -2, 0.02], [1.8, 2, 2, 2], size=(128, 4, 4))
    test = conserved(*np.moveaxis(primitive, -1, 0))
    largest = np.zeros(26)
    flux_identity = 0.0
    for states in test:
        left, middle_left, middle_right, right = states
        center = 0.7 * left + 0.3 * right
        for axis in (0, 1):
            observed = np.empty(26)
            probe(axis, pointer(left), pointer(center), pointer(right), pointer(observed))
            target = expected_probe(left, center, right, axis)
            largest = np.maximum(largest, np.abs(observed - target))
            a_minus, a_plus, _ = fluctuation(left, middle_left, axis)
            b_minus, _, _ = fluctuation(middle_right, right, axis)
            f_left = physical(left, axis)[0] + a_minus
            f_right = physical(middle_right, axis)[0] + b_minus
            inner_jump = physical(middle_right, axis)[0] - physical(middle_left, axis)[0]
            flux_identity = max(flux_identity, float(np.max(np.abs(f_right - f_left - a_plus - b_minus - inner_jump))))
    matches = bool(np.max(largest) <= 5e-13)
    if flux_identity > 5e-13:
        raise AssertionError(f"Within-cell fluctuation identity failed by {flux_identity}")
    return {"cases_per_axis": len(test), "flux_max_abs_diff": float(largest[:8].max()),
            "fluctuations_max_abs_diff": float(largest[8:16].max()),
            "minmod_max_abs_diff": float(largest[16:24].max()), "speed_pair_max_abs_diff": float(largest[24:].max()),
            "native_flux_fluctuation_identity_max_abs_diff": flux_identity, "all_match_threshold": matches}


def rotate(q):
    rotated = np.rot90(q, -1).copy()
    rotated[:, :, [1, 2]] = rotated[:, :, [2, 1]] * [-1.0, 1.0]
    return rotated


def check_geometry(lib, advance, quadrant, config_type, report_type):
    constant = np.broadcast_to(conserved(0.7, 0.3, -0.9, 0.8), (13, 16, 4)).copy()
    uniform, info = advance(lib, constant, 0.2, 1)
    uniform_diff = float(np.abs(uniform - constant).max())
    initial = quadrant(40)
    out, _ = advance(lib, initial, 0.42, 1)
    rotated_out, _ = advance(lib, rotate(initial), 0.42, 1)
    rotation_diff = float(np.abs(rotate(out) - rotated_out).max())
    if max(uniform_diff, rotation_diff) > 2e-10:
        raise AssertionError(f"Geometric checks failed: {uniform_diff}, {rotation_diff}")
    bad = constant.copy()
    bad[0, 0, 3] = 0.0
    out_bad = np.full_like(bad, -17.0)
    diagnostic = report_type()
    status = lib.ck_euler_solve(config_type(16, 13, 0.2, 1), pointer(bad), pointer(out_bad), c.byref(diagnostic))
    if status != 3 or not np.all(out_bad == -17.0):
        raise AssertionError("Inadmissible input was accepted or mutated output")

    y, x = np.mgrid[:13, :16]
    odd_grid = conserved(0.7 + 0.01 * x, 0.03 * y, 0.02 * x, 0.4 + 0.01 * y)
    rough = np.random.default_rng(6734).random((4, 4, 3, 4))[-1]
    rho, u, v, p = rough
    retry_grid = conserved(np.exp(4 * rho - 3), 24 * u - 12, 24 * v - 12, np.exp(8 * p - 8))
    checks = {}
    for fixture, data, final_time in (("odd_grid", odd_grid, 0.2), ("quadrant", initial, 0.42),
                                       ("retry_and_flatten", retry_grid, 0.05)):
        serial, serial_info = advance(lib, data, final_time, 1)
        parallel, parallel_info = advance(lib, data, final_time, 8)
        np.testing.assert_array_equal(serial.view(np.uint64), parallel.view(np.uint64))
        counts = {key: serial_info[key] for key in ("steps", "retries", "flattened")}
        if any(counts[key] != parallel_info[key] for key in counts):
            raise AssertionError(f"Worker counts changed the policy for {fixture}")
        checks[fixture] = {"bitwise_field_equal": True, "parallel_partitions": parallel_info["workers"], **counts}
    guards = checks["retry_and_flatten"]
    if guards["retries"] == 0 or guards["flattened"] == 0:
        raise AssertionError("The low-pressure guard fixture did not exercise both guards")
    return {"uniform_linf": uniform_diff, "uniform_steps": info["steps"], "rotation_linf": rotation_diff,
            "partition_checks": checks}


def test_riemann(lib, advance):
    results = {}
    for name, (l, r, cut, time) in CASES.items():
        outcome = {"star_pressure_velocity": star(l, r), "axes": {}}
        for axis, axis_name in enumerate(("x", "y")):
            axis_results = []
            for cells in (100, 200, 400):
                q = np.zeros((cells, 4))
                split = round(cells * cut)
                q[:split] = conserved(l[0], l[1], 0.0, l[2])
                q[split:] = conserved(r[0], r[1], 0.0, r[2])
                expected = cell_averages(l, r, cut, time, cells)
                if axis == 0:
                    out, stats = advance(lib, q[None, :, :], time, 1)
                    profile = out[0]
                else:
                    out, stats = advance(lib, q[:, None, [0, 2, 1, 3]], time, 1)
                    profile = out[:, 0, [0, 2, 1, 3]]
                errors = {"density_l1": float(np.mean(np.abs(profile[:, 0] - expected[:, 0]))),
                          "pressure_l1": float(np.mean(np.abs(pressure(profile) - pressure(expected))))}
                if cells == 100 and max(errors.values()) > 0.06:
                    raise AssertionError(f"100-cell Riemann accuracy failed for {name} along {axis_name}: {errors}")
                if axis_results and any(val >= 0.9 * axis_results[-1][key] for key, val in errors.items()):
                    raise AssertionError(f"Riemann refinement failed for {name} along {axis_name}: {errors}")
                stats.update(errors)
                stats["nx" if axis == 0 else "ny"] = cells
                stats["ny" if axis == 0 else "nx"] = 1
                axis_results.append(stats)
            outcome["axes"][axis_name] = axis_results
        results[name] = outcome
    return results


def checks(library, advance, quadrant, config_type, report_type):
    probes = probe_components(library)
    print("Pinned component probes:", probes, flush=True)
    results = {"public_component_probes": probes,
               "geometric_checks": check_geometry(library, advance, quadrant, config_type, report_type),
               "thin_grid_riemann": test_riemann(library, advance)}
    print("Uniform state, rotation, conservation and thin-grid refinements passed", flush=True)
    return results
