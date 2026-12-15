"""Independent conservative periodic Rusanov fluxes and exact stencil controls."""

from fractions import Fraction
from itertools import product

import numpy as np


def slope(left, center, right):
    a, b = center-left, right-center
    return min(a,b) if a > 0 and b > 0 else max(a,b) if a < 0 and b < 0 else Fraction(0)


def face_pairs(q, axis):
    left_cell, right_cell = np.roll(q, 1, axis), np.roll(q, -1, axis)
    a, b = q-left_cell, right_cell-q
    limited = np.maximum(0, np.minimum(a, b)) + np.minimum(0, np.maximum(a, b))
    half = 0.5*limited
    return q+half, np.roll(q-half, -1, axis), right_cell


def euler(q, dt, viscosity):
    n = q.shape[0]
    increment = np.zeros_like(q)
    for axis in range(q.ndim):
        left, right, right_cell = face_pairs(q, axis)
        speed = np.maximum(abs(left), abs(right))
        physical_flux = 0.25*(left*left + right*right)
        flux = physical_flux - 0.5*speed*(right-left) - viscosity*n*(right_cell-q)
        increment += flux-np.roll(flux, 1, axis)
    return q - (dt*n)*increment


def trajectory(initial, steps, dt, viscosity):
    phases = np.empty((steps,3,*initial.shape), dtype=np.float64)
    q = initial
    for first, second, blend in phases:
        first[:] = euler(q,dt,viscosity)
        second[:] = euler(first,dt,viscosity)
        blend[:] = 0.5*q + 0.5*second
        q = blend
    return phases


def zero_pairs(q):
    return [int(np.count_nonzero((left == 0) & (right == 0)))
            for axis in reversed(range(q.ndim)) for left,right,_ in (face_pairs(q,axis),)]


def points(d,n):
    return product(range(n), repeat=d)


def neighbor(coord, axis, offset, n):
    dest = list(coord)
    dest[axis] = (dest[axis]+offset) % n
    return tuple(dest)


def rational_euler(q, d, n, dt, nu, mutation=None):
    # q uses xyz keys, unlike the array indices of the binary64 oracle.
    result = q.copy()
    active = [0]*d
    zero = [0]*d
    label, target = mutation if mutation is not None else (None, None)
    for axis in range(d):
        direction = (axis+1) % d if label == "axis" and target == axis else axis
        halves = {}
        for i in q:
            span = slope(q[neighbor(i,direction,-1,n)],q[i],q[neighbor(i,direction,1,n)])
            halves[i] = 0 if label == "slope" and target == axis else span/2
            active[axis] += halves[i] != 0
        faces = {}
        for i in q:
            j = neighbor(i,direction,1,n)
            if label == "seam" and target == axis and j[direction] == 0:
                j = neighbor(j,direction,1,n)
            left, right = q[i] + halves[i], q[j] - halves[j]
            speed = max(abs(left),abs(right))
            zero[axis] += speed == 0
            wave_flux = (left*left+right*right)/4 - speed*(right-left)/2
            diffusion = nu*n*(q[j]-q[i])
            if target == axis:
                if label == "flux_sign":
                    wave_flux = -wave_flux
                elif label == "viscosity_sign":
                    diffusion = -diffusion
                elif label == "viscosity_factor":
                    diffusion = 2*diffusion
                elif label == "dx_power":
                    diffusion = diffusion/n
            faces[i] = wave_flux-diffusion
        for i in q:
            result[i] -= dt*n*(faces[i]-faces[neighbor(i,direction,-1,n)])
    return result, active, zero


def rational_step(q, d, n, dt, nu, mutation=None):
    a, active1, zero1 = rational_euler(q,d,n,dt,nu,mutation)
    b, active2, zero2 = rational_euler(a,d,n,dt,nu,mutation)
    return (a,b,{i:(q[i]+b[i])/2 for i in q}), (active1,active2), (zero1,zero2)


def rational_field(q,d,n):
    field = np.empty((n,)*d, dtype=np.float64)
    for coord,value in q.items():
        field[coord[::-1]] = float(value)
    return field


def probe_values(q, d, n, axis, i, viscosity):
    j = neighbor(i,axis,1,n)
    il, jr = neighbor(i,axis,-1,n), neighbor(j,axis,1,n)
    limited = slope(q[il],q[i],q[j])/2
    left, right = q[i]+limited, q[j]-slope(q[i],q[j],q[jr])/2
    radius, jump = max(abs(left),abs(right)), right-left
    flux_jump = (right**2-left**2)/2
    grad = []
    for direction in range(d):
        if direction == axis:
            grad.append(n*(q[j]-q[i]))
        else:
            def diff(k):
                return q[neighbor(k,direction,1,n)]-q[neighbor(k,direction,-1,n)]
            grad.append(n*(diff(i)+diff(j))/4)
    return {"trace_left": q[i]-limited, "trace_right": left, "flux": q[i]**2/2,
            "minus": (flux_jump-radius*jump)/2, "plus": (flux_jump+radius*jump)/2,
            "interface_state": (q[i]+q[j])/2, "gradient": grad, "viscous_flux": viscosity*grad[axis]}, radius == 0
