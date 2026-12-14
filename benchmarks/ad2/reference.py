"""Independent continuum reference for the periodic tracer comparison.

Use x along the second array axis. Propagate a complex plane wave and
integrate its Fourier series over each cell before taking the real part.
"""
import numpy as np

MODES = [(1, 0), (2, 0), (3, 0), (3, 2), (3, -2), (4, 1), (5, 0), (6, 0)]
PHASES = np.arange(4) * (np.pi / 4)
N, D, T = 256, 0.002, 1.0
TAU = 2 * np.pi


def faces(n, shear=False, shift=(0, 0)):
    """Positive x and y velocities averaged over the east and north faces."""
    a = TAU * np.arange(n) / n
    psi = (-np.cos(a[:, None]) * np.ones((1, n)) if shear else
           np.outer(np.sin(a), np.sin(a))) / TAU**2
    psi = np.roll(psi, shift[::-1], axis=(0, 1))
    east = np.roll(psi, -1, axis=1)
    north = np.roll(psi, -1, axis=0)
    corner = np.roll(east, -1, axis=0)
    return n * (corner - east), n * (north - corner)


def plane(n, m, l):
    angles = (np.arange(n) + 0.5) * TAU / n
    return (np.sinc(m / n) * np.sinc(l / n) *
            np.exp(1j * (m * angles[None, :] + l * angles[:, None])))


def tracers(basis, shift=(0, 0)):
    """Translate the solution operator while keeping all initial fields fixed."""
    n = len(basis[0])
    x, y = shift
    a = np.empty((n, n, 32))
    for k, ((m, l), response) in enumerate(zip(MODES, basis, strict=True)):
        phase = PHASES + TAU * (m * x + l * y) / n
        shifted = np.roll(response, (y, x), axis=(0, 1))
        a[:, :, 4*k:4*k+4] = 0.5 + 0.5 * (shifted[:, :, None] * np.exp(1j * phase)).real
    return a


def evolve(m, l, cutoff, steps, shear, n=N):
    """Fourier-Galerkin evolution of q_t = -v.grad q + D laplacian(q)."""
    k = np.arange(-cutoff, cutoff+1)
    x, y = np.meshgrid(k, k)
    u = np.zeros_like(x, dtype=float)
    u[cutoff + l, cutoff + m] = 1
    decay = -TAU**2 * D * (x*x + y*y)
    shifts = []

    def src(i):
        return slice(None, -1) if i == 1 else slice(1, None) if i == -1 else slice(None)

    # v = (sin X cos Y, -cos X sin Y)/(2π), or (sin Y, 0)/(2π).
    # Each nonzero Fourier coefficient only couples adjacent modes.
    for sx in ((0,) if shear else (-1, 1)):
        for sy in (-1, 1):
            a, b = (src(sy), src(sx)), (src(-sy), src(-sx))
            gain = -sy*x/2 if shear else (sy*y - sx*x)/4
            shifts.append((a, b, gain[a]))

    def rhs(z):
        r = z * decay
        for a, b, gain in shifts:
            r[b] += z[a] * gain
        return r

    h = T/steps
    for _ in range(steps):
        a = rhs(u)
        b = rhs(u + (h/2)*a)
        c = rhs(u + (h/2)*b)
        d = rhs(u + h*c)
        u += (h/6)*(a + 2*b + 2*c + d)
    assert n > 2*cutoff
    grid = np.zeros((n, n), dtype=complex)
    grid[y % n, x % n] = u * np.sinc(x/n) * np.sinc(y/n) * np.exp(1j*np.pi*(x+y)/n)
    return np.fft.ifft2(grid, norm="forward")


def refined(shear):
    answers, changes = [], []
    for m, l in MODES:
        coarse = evolve(m, l, 32, 600, shear)
        fine = evolve(m, l, 48, 1200, shear)
        delta = float(np.max(np.abs(fine - coarse)))
        if not np.isfinite(delta) or delta > 1e-5:
            raise ValueError(f"unresolved reference at {(m,l)}: {delta}")
        answers.append(fine)
        changes.append(delta)
    return answers, changes
