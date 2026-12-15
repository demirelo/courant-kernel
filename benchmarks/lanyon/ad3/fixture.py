"""Shared binary64 AD3 fixtures and independent Fourier-mode references."""
from array import array
import cmath
import math

VELOCITY = (3 / 8, -5 / 16, 1 / 4)
DIFFUSION = {
    "iso": (1 / 32, 0.0, 0.0, 0.0, 1 / 32, 0.0, 0.0, 0.0, 1 / 32),
    "full": (1 / 32, 1 / 128, -1 / 256, -1 / 512, 3 / 64, 1 / 128,
             -1 / 512, 1 / 256, 1 / 64),
}
AXIS_PAIRS = ((0, 1), (0, 2), (1, 2))
TIMING_CAP = 3 / 4
CONVERGENCE_TIME = 1 / 8


def coefficient_bound(n, a, D):
    axial = 4 * sum(D[k * 4] for k in range(3))
    mixed = sum(abs(D[3 * i + j] + D[3 * j + i]) for i, j in AXIS_PAIRS)
    return n * sum(map(abs, a)) + n * n * (axial + mixed)


def make_config(n, steps, tensor, time=None):
    D = DIFFUSION[tensor]
    bound = coefficient_bound(n, VELOCITY, D)
    cap_dt = TIMING_CAP / bound
    if time is not None:
        steps = math.ceil(time * bound / TIMING_CAP)
    return {"n": n, "steps": steps, "dt": cap_dt if time is None else time / steps,
            "a": VELOCITY, "D": D}


def symbol(config, mode):
    """Independent centered-difference symbol before multiplication by dt."""
    n, a, D = config["n"], config["a"], config["D"]
    theta = tuple(math.tau * k / n for k in mode)
    wave = tuple(math.sin(t) for t in theta)
    axial = 4 * sum(D[4 * i] * math.sin(t / 2) ** 2 for i, t in enumerate(theta))
    mixed = sum((D[3 * i + j] + D[3 * j + i]) * wave[i] * wave[j] for i, j in AXIS_PAIRS)
    return complex(-n * n * (axial + mixed), -n * sum(a[i] * wave[i] for i in range(3)))


def amplification(config, mode):
    z = config["dt"] * symbol(config, mode)
    return (1 + z + z * z / 2 + z * z * z / 6) ** config["steps"]


def continuous_amplification(config, mode, time):
    a, D = config["a"], config["D"]
    omega = tuple(math.tau * k for k in mode)
    diffusion = sum(omega[i] * D[3 * i + j] * omega[j] for i in range(3) for j in range(3))
    advection = sum(u * w for u, w in zip(a, omega, strict=True))
    return cmath.exp(complex(-diffusion, -advection) * time)


def sampled_fields(n, harmonics, mean):
    """Evaluate two x-fast cell-center fields from shared harmonic phases.

    Each harmonic is (integer mode, initial complex amplitude,
    final complex amplitude). Real parts are the physical field.
    """
    table = [(amp, end, tuple(tuple(cmath.exp(1j * math.tau * k * (i + 0.5) / n)
                                   for i in range(n)) for k in mode))
             for mode, amp, end in harmonics]
    initial = array("d")
    final = array("d")
    for z in range(n):
        for y in range(n):
            terms = [(amp * ey[y] * ez[z], end * ey[y] * ez[z], ex)
                     for amp, end, (ex, ey, ez) in table]
            for x in range(n):
                initial.append(mean + sum((amp * ex[x]).real for amp, _, ex in terms))
                final.append(mean + sum((end * ex[x]).real for _, end, ex in terms))
    return initial, final


def timing_fixture(n, steps, tensor):
    """Return config, contiguous binary64 initial data and independent expected data."""
    cfg = make_config(n, steps, tensor)
    figures = (
        ((1, 2, -3), 0.42 * cmath.exp(0.21j)),
        ((3, -1, 1), 0.27j * cmath.exp(-0.37j)),
        ((n // 2 - 1, 1, -2), 0.16 * cmath.exp(-0.55j)),
    )
    initial, expected = sampled_fields(n, [(mode, amp, amp * amplification(cfg, mode))
                                           for mode, amp in figures], 0.125)
    return cfg, initial, expected


def convergence_fixture(n, tensor):
    """Use cell-average data for one continuous Fourier mode at fixed time."""
    cfg = make_config(n, 1, tensor, time=CONVERGENCE_TIME)
    mode = (1, -1, 1)
    width = math.pi / n
    amp = -1j * (math.sin(width) / width) ** 3
    final_amp = amp * continuous_amplification(cfg, mode, CONVERGENCE_TIME)
    initial, expected = sampled_fields(n, [(mode, amp, final_amp)], 0.0)
    return cfg, initial, expected
