"""Deterministic Maxwell traces and exact periodic wave fixtures."""

from dataclasses import dataclass
from pathlib import Path
import random
import runpy

import numpy as np


HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent / "maxwell/run.py"
TIME = 0.137
CFL = 0.4
COMPONENTS = ("Ex", "Ey", "Ez", "Bx", "By", "Bz")
DENSE_SEED = 81743929


@dataclass
class AxisMode:
    axis: int
    direction: int
    electric: int
    magnetic: int
    flux_sign: int


@dataclass
class Case:
    name: str
    initial: np.ndarray
    exact: np.ndarray | None = None
    reverse: np.ndarray | None = None
    axis_mode: AxisMode | None = None


def cases():
    wave = runpy.run_path(str(ORIGINAL))["field"]
    diagonal = [("tm", 2, 2, 1.0, 0.0)]
    yield Case("diagonal", wave(100, 0., diagonal), wave(100, TIME, diagonal), wave(100, -TIME, diagonal))

    pairs = ((0, "tm", 2, 4, -1), (0, "te", 1, 5, 1), (1, "tm", 2, 3, 1), (1, "te", 0, 5, -1))
    n = 32
    for axis, polarization, e, b, flux_sign in pairs:
        longitudinal = ((np.arange(n) % 7) - 3) / 8
        stationary = longitudinal[None, :] if axis == 0 else longitudinal[:, None]
        for direction in (1, -1):
            mx, my = (2 * direction, 0) if axis == 0 else (0, 2 * direction)
            modes = [(polarization, mx, my, 1.0, 0.19)]
            initial, exact, reverse = [wave(n, time, modes) for time in (0., TIME, -TIME)]
            for state in (initial, exact, reverse):
                state[:, :, axis] = 0.5 + stationary
                state[:, :, axis + 3] = -0.5 + 0.5 * stationary
            name = f"axis_{'xy'[axis]}_{polarization}_{'positive' if direction == 1 else 'negative'}"
            yield Case(name, initial, exact, reverse, AxisMode(axis, direction, e, b, flux_sign))

    mixed = [("tm", 2, 2, 1.0, 0.0), ("te", -1, 3, 0.7, 0.37)]
    yield Case("mixed", wave(64, 0., mixed), wave(64, TIME, mixed))
    n = 7
    seam = np.zeros((n, n, 6), dtype=np.float64)
    seam[0, 0] = (0.5, -0.25, 1.0, -0.5, 0.75, -0.125)
    yield Case("periodic_corner_impulse", seam)

    rng = random.Random(DENSE_SEED)
    dense = np.array([rng.randrange(-256, 257) / 256 for _ in range(n * n * 6)]).reshape(n, n, 6)
    yield Case("seeded_dense", dense)
    zeros = np.resize(np.array([0., -0., -0., 0., 0., -0.]), (n, n, 6))
    yield Case("signed_zero", zeros)
