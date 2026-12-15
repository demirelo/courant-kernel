"""Certified Cole–Hopf cell averages and periodic grid translations."""

from fractions import Fraction
from itertools import product

from flint import arb, ctx
import numpy as np


GRIDS = {2: (32, 64, 128), 3: (16, 32, 64)}
TIMING_GRIDS = {d: ns[1:] for d, ns in GRIDS.items()}
BACKGROUNDS = {"zero": 0.0, "positive": 0.5, "negative": -0.5}
TIMING_NAMES = ("positive", "negative")
VARIANTS = (*range(24), 25)
TIME = 1/16
VISCOSITY = 1/64
PRECISION_BITS = (192, 256)
FOURIER_TERMS = 64
QUADRATURE_ORDER = 28


def amplitude(t):
    return (-(2 * arb.pi())**2 * VISCOSITY * t).exp() / 2


def round_ball(ball):
    low, high = float(ball.lower()), float(ball.upper())
    if low != high:
        raise ValueError("Analytic enclosure did not determine one binary64 cell average")
    return 0.0 if low == 0.0 else low


def line_values(n, b, t):
    with ctx.workprec(PRECISION_BITS[0]):
        a = amplitude(t)
        w = 2 * arb.pi()
        logs = [(1 + a * (w * (arb(i) / n - b*t)).cos()).log() for i in range(n+1)]
        endpoint = [b - 2*VISCOSITY*n*(right - left) for left, right in zip(logs, logs[1:])]
    with ctx.workprec(PRECISION_BITS[1]):
        a = amplitude(t)
        h = arb.pi()/n
        values, radius = [], 0.0
        for i, check in enumerate(endpoint):
            z = h*(2*i+1) - 2*arb.pi()*b*t
            ratio = -a*z.sin()*h.sin()/(1+a*z.cos()*h.cos())
            mean = b - 4*VISCOSITY*n*ratio.atanh()
            if not mean.overlaps(check) or round_ball(mean) != round_ball(check):
                raise ValueError("Independent line averages disagree")
            values.append(round_ball(mean))
            radius = max(radius, float(mean.rad().upper()), float(check.rad().upper()))
    return values, {"precision_bits": list(PRECISION_BITS), "checked_phases": n,
                    "rounding_certified": True, "max_enclosure_radius": radius}


def quadrature(n, d, b, scaled_time, phase, points, a):
    # Integrate one coordinate with the endpoint logarithm, then apply
    # independent tensor Gauss–Legendre quadrature to the d-1 remaining axes.
    center = (arb(phase) + arb(d)/2) / n - b*scaled_time
    h, turn = 1/(2*arb(n)), 2*arb.pi()
    total = arb(0)
    for nodes in product(points, repeat=d-1):
        x, weight = center, arb(1)
        for point, w in nodes:
            x = x + h*point
            weight = weight*w/2
        low = (1+a*(turn*(x-h)).cos()).log()
        high = (1+a*(turn*(x+h)).cos()).log()
        total += weight*(b - 2*VISCOSITY*n*(high-low))
    # For one complex coordinate within radius 1/8, |A cos(theta)| and
    # |A sin(theta)| ≤ cosh(pi/4)/2, giving |U| < 2 there. Each quadrature
    # and the exact average have norm 1 and agree on Taylor degrees < 2q.
    z = arb(4)/n
    remainder = 4*(d-1)*z**(2*QUADRATURE_ORDER)/(1-z)
    return total, remainder


def diagonal_values(n, d, b, t, *, check_quadrature=True):
    scaled_time = d*t
    with ctx.workprec(PRECISION_BITS[0]):
        a, pi = amplitude(scaled_time), arb.pi()
        r = a/(1+(1-a*a).sqrt())
        tail = 8*pi*VISCOSITY*r**(FOURIER_TERMS+1)/(1-r)
        tail_upper = tail.upper()
        if not tail_upper < arb("1e-30"):
            raise ValueError("Diagonal Fourier tail exceeds the approved bound")
        weights = []
        for k in range(1, FOURIER_TERMS+1):
            kh = pi*k/n
            weights.append(8*pi*VISCOSITY*(-1)**(k+1)*r**k*(kh.sin()/kh)**d)
        averages = []
        for phase in range(n):
            offset = Fraction(2*phase+d, 2*n) - Fraction(b)*Fraction(scaled_time)
            if (2*offset).denominator == 1:
                # The sine series is exactly zero at integer or half turns.
                averages.append(arb(b))
                continue
            theta = 2*pi*arb(offset.numerator)/offset.denominator
            value = b + sum(w*(k*theta).sin() for k, w in enumerate(weights, 1))
            averages.append(value + arb(0, tail_upper))
    checks = []
    with ctx.workprec(PRECISION_BITS[1]):
        if check_quadrature:
            points = [arb.legendre_p_root(QUADRATURE_ORDER, k, weight=True) for k in range(QUADRATURE_ORDER)]
            a = amplitude(scaled_time)
            for phase in (0, n//3, (3*n)//4):
                mean, remainder = quadrature(n, d, b, scaled_time, phase, points, a)
                if not (mean + arb(0, remainder.upper())).overlaps(averages[phase]):
                    raise ValueError("Certified diagonal Fourier and quadrature averages disagree")
                checks.append({"phase": phase, "gap": float(abs(mean.mid()-averages[phase].mid()).upper()),
                               "quadrature_remainder_bound": float(remainder.upper())})
        values = [round_ball(x) for x in averages]
        radius = max(float(x.rad().upper()) for x in averages)
    return values, {"precision_bits": list(PRECISION_BITS), "checked_phases": n, "rounding_certified": True,
                    "max_enclosure_radius": radius, "fourier_terms": FOURIER_TERMS, "fourier_tail_bound": float(tail_upper),
                    "quadrature_order": QUADRATURE_ORDER, "quadrature": checks}


def analytic(name, d, n, b, t, *, check_quadrature=True):
    if name == "diagonal":
        values, evidence = diagonal_values(n, d, b, t, check_quadrature=check_quadrature)
        indices = np.indices((n,)*d, sparse=True)
        field = np.asarray(values, dtype=np.float64)[sum(indices) % n]
    elif name in "xyz"[:d] and len(name) == 1:
        values, evidence = line_values(n, b, t)
        shape = [1]*d
        shape[d-1-"xyz".index(name)] = n
        field = np.broadcast_to(np.asarray(values, dtype=np.float64).reshape(shape), (n,)*d)
    else:
        raise ValueError("Unknown Cole–Hopf grid fixture")
    return np.ascontiguousarray(field), evidence


def pde_residual(fixture,d,b,t,z):
    """Enclose the chain-rule residual at one analytic point."""
    with ctx.workprec(PRECISION_BITS[1]):
        axes = d if fixture == "diagonal" else 1
        s = axes*t
        k,amp = 2*arb.pi(),amplitude(s)
        theta = k*(arb(z)-b*s)
        cos,sin = theta.cos(),theta.sin()
        phi = 1 + amp*cos
        phi_z,phi_zz,phi_zzz = -k*amp*sin,-k*k*amp*cos,k**3*amp*sin
        amp_s,theta_s = -VISCOSITY*k*k*amp,-k*b
        phi_s = amp_s*cos - amp*theta_s*sin
        phi_sz = -k*(amp_s*sin + amp*theta_s*cos)
        a,c,e = phi_z/phi,phi_zz/phi,phi_zzz/phi
        u = b - 2*VISCOSITY*a
        u_s = -2*VISCOSITY*(phi_sz/phi - a*phi_s/phi)
        u_z = -2*VISCOSITY*(c-a*a)
        u_zz = -2*VISCOSITY*(e-3*c*a+2*a**3)
        residual = axes*u_s + axes*u*u_z - VISCOSITY*axes*u_zz
        if not residual.contains(0):
            raise ValueError("Analytic field does not satisfy the continuous viscous Burgers equation")
        result = float(abs(residual).upper())
        if result > 1e-50:
            raise ValueError("Continuous equation check has insufficient precision")
        return result


def timing_shift(variant, d):
    if type(variant) is not int or variant not in VARIANTS or d not in TIMING_GRIDS:
        raise ValueError("Expected grid dimension 2/3 and timing variant 0–23 or warm-up 25")
    return tuple(variant*(2**axis) for axis in range(d))


def translate(field, shift):
    return np.ascontiguousarray(np.roll(field, tuple(reversed(shift)), axis=tuple(range(field.ndim))))


def undo_translation(field, variant):
    return translate(field, tuple(-x for x in timing_shift(variant, field.ndim)))


def timing_initial(name, d, n, variant=0):
    if name not in TIMING_NAMES or d not in TIMING_GRIDS or n not in TIMING_GRIDS[d]:
        raise ValueError("Timing requires a signed background and one of the two finest grids")
    shift = timing_shift(variant,d)
    initial, _ = analytic("diagonal", d, n, BACKGROUNDS[name], 0.0, check_quadrature=False)
    return initial if variant == 0 else translate(initial, shift)
