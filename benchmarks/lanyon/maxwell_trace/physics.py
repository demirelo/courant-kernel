"""Periodic axis, phase, conservation and seam checks for the traces."""

import numpy as np

from trace import require


ROUND_TOL = 2e-13
TV_TOL = 1e-12


def scalar_step(q, scale, speed):
    def stage(u):
        a = u - np.roll(u, 1)
        b = np.roll(u, -1) - u
        slope = np.where((a > 0) & (b > 0), np.minimum(a, b),
                         np.where((a < 0) & (b < 0), np.maximum(a, b), 0.))
        if speed == 1:
            face = u + 0.5 * slope
        else:
            face = -np.roll(u - 0.5 * slope, -1)
        return u - scale * (face - np.roll(face, 1))

    return 0.5 * q + 0.5 * stage(stage(q))


def axis_metrics(case, frames, scale):
    mode = case.axis_mode
    axial = frames[:, 0, :, :] if mode.axis == 0 else frames[:, :, 0, :]
    broadcast = axial[:, None, :, :] if mode.axis == 0 else axial[:, :, None, :]
    orthogonal_gap = float(np.max(np.abs(frames - broadcast)))
    require(orthogonal_gap <= ROUND_TOL, f"{case.name} changed along the inactive axis")
    longs = (mode.axis, mode.axis + 3)
    stationary_gap = float(np.max(np.abs(frames[:, :, :, longs] - case.initial[:, :, longs])))
    require(stationary_gap == 0., f"{case.name} moved a longitudinal field")

    characteristic = {}
    for speed in (1, -1):
        wave = axial[:, :, mode.electric] + speed * mode.flux_sign * axial[:, :, mode.magnetic]
        expected = wave[0]
        gap = 0.
        for actual in wave[1:]:
            expected = scalar_step(expected, scale, speed)
            gap = max(gap, float(np.max(np.abs(actual - expected))))
        tv = np.sum(np.abs(wave - np.roll(wave, 1, axis=1)), axis=1)
        max_increase = float(max(0., np.max(np.diff(tv))))
        min_value, max_value = float(np.min(wave)), float(np.max(wave))
        require(gap <= ROUND_TOL and max_increase <= TV_TOL, f"{case.name} failed scalar wave or TV check for speed {speed}")
        require(min_value >= np.min(wave[0]) - ROUND_TOL and max_value <= np.max(wave[0]) + ROUND_TOL,
                f"{case.name} exceeded the initial characteristic range")
        characteristic[str(speed)] = {"max_scalar_replay_abs_error": gap, "max_tv_increase": max_increase,
                                      "tv_history": tv.tolist(), "observed_range": [min_value, max_value]}
    return {"orthogonal_variation": orthogonal_gap, "stationary_longitudinal_abs_change": stationary_gap,
            "characteristics": characteristic}


def check(case, frames, scale):
    mean = np.mean(frames, axis=(1, 2))
    changes = np.max(np.abs(mean - mean[0]), axis=0)
    require(float(np.max(changes)) <= 3e-14, f"{case.name} component mean drifted")
    result = {"max_abs_component_mean_drift": changes.tolist()}
    final = frames[-1]
    if case.exact is not None:
        result["component_l1"] = np.mean(np.abs(final - case.exact), axis=(0, 1)).tolist()
    if case.reverse is not None:
        component = case.axis_mode.electric if case.axis_mode is not None else 2
        forward = result["component_l1"][component]
        reversed_phase = float(np.mean(np.abs(final[:, :, component] - case.reverse[:, :, component])))
        require(forward < 0.2 * reversed_phase, f"{case.name} did not distinguish the forward phase")
        result["reverse_phase_l1"] = reversed_phase
    if case.axis_mode is not None:
        result.update(axis_metrics(case, frames, scale))
    if case.name == "diagonal":
        energy = 0.5 * np.mean(np.sum(frames * frames, axis=-1), axis=(1, 2))
        maximum = float(max(0., np.max(np.diff(energy))))
        inactive = float(np.max(np.abs(frames[:, :, :, (0, 1, 5)])))
        require(maximum <= ROUND_TOL and inactive == 0. and result["component_l1"][2] < 0.015,
                "Diagonal energy, inactive field or accuracy check failed")
        result.update(diagonal_energy_history=energy.tolist(), max_diagonal_energy_increase=maximum,
                      max_inactive_abs=inactive)
    if case.name == "mixed":
        smallest_excitation = float(np.min(np.max(np.abs(final), axis=(0, 1))))
        require(smallest_excitation > 0.1 and max(result["component_l1"]) < 0.04, "Mixed polarization check failed")
        result["minimum_component_peak_magnitude"] = smallest_excitation
    if case.name == "periodic_corner_impulse":
        wrapped = [float(np.max(np.abs(frames[1, 0, -1]))), float(np.max(np.abs(frames[1, -1, 0])))]
        require(all(value > 0. for value in wrapped), "Corner impulse did not traverse both periodic seams")
        result["wrapped_neighbor_peak_magnitudes_at_step_one"] = wrapped
    return result
