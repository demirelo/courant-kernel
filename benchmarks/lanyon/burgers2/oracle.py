"""Direct quadrature residual used to check small C stencils."""

import numpy as np
from numpy.polynomial.legendre import legder, legval, legvander

from reference import quadrature


def tensor_basis(x_basis, y_basis):
    return np.einsum("...j,...i->...ji", y_basis, x_basis).reshape(-1, x_basis.shape[-1] ** 2)


def volume_setup(degree):
    nodes, weights, basis = quadrature(degree, 8)
    derivative = np.column_stack([legval(nodes, legder(row)) for row in np.eye(degree + 1)])
    terms = tensor_basis(basis[None, :, :], basis[:, None, :])
    x_test = tensor_basis(derivative[None, :, :], basis[:, None, :])
    y_test = tensor_basis(basis[None, :, :], derivative[:, None, :])
    test = np.stack([x_test, y_test]) * np.outer(weights, weights).reshape(1, -1, 1)
    return terms, test


def volume_oracle(states, degree):
    terms, test = volume_setup(degree)
    flux = 0.5 * (states @ terms.T) ** 2
    return np.einsum("sq,aqk->sak", flux, test)


def volume_contribution_scale(states, degree):
    terms, test = volume_setup(degree)
    coeffs = 0.5 * np.einsum("qr,qs,aqk->akrs", terms, terms, test)
    if np.max(np.abs(coeffs - coeffs.transpose(0, 1, 3, 2))) > 1e-14:
        raise AssertionError("nonsymmetric input-pair coefficients")
    return np.maximum(1, np.einsum("sr,st,akrt->sak", np.abs(states), np.abs(states), np.abs(coeffs)))


def flux(left, right):
    return (left**2 + right**2) / 4 - np.maximum(np.abs(left), np.abs(right)) * (right - left) / 2


def rhs(field, degree):
    ny, nx, modes = field.shape
    width = degree + 1
    _, weights, basis = quadrature(degree, 4)
    positive = legvander(1, degree)
    negative = legvander(-1, degree)
    x_high, x_low = tensor_basis(positive, basis), tensor_basis(negative, basis)
    y_high, y_low = tensor_basis(basis, positive), tensor_basis(basis, negative)
    east = flux(field @ x_high.T, np.roll(field @ x_low.T, -1, axis=1)) * weights
    north = flux(field @ y_high.T, np.roll(field @ y_low.T, -1, axis=0)) * weights
    west, south = np.roll(east, 1, axis=1), np.roll(north, 1, axis=0)
    face_x = -east @ x_high + west @ x_low
    face_y = -north @ y_high + south @ y_low
    volume = volume_oracle(field.reshape(-1, modes), degree).reshape(ny, nx, 2, modes)
    inv_mass = np.outer(np.arange(width) + 0.5, np.arange(width) + 0.5).ravel()
    return inv_mass * (2 * nx * (volume[:, :, 0, :] + face_x) + 2 * ny * (volume[:, :, 1, :] + face_y))


def rhs_1d(field, degree):
    nx = field.shape[0]
    nodes, weights, basis = quadrature(degree, 8)
    derivative = np.column_stack([legval(nodes, legder(row)) for row in np.eye(degree + 1)])
    plus, minus = legvander(1, degree).ravel(), legvander(-1, degree).ravel()
    east = flux(field @ plus, np.roll(field @ minus, -1))
    volume = (0.5 * (field @ basis.T) ** 2 * weights) @ derivative
    return (2 * nx * (np.arange(degree + 1) + 0.5)) * (
        volume - east[:, None] * plus + np.roll(east, 1)[:, None] * minus
    )


def one_step(initial, degree, dt):
    stage = initial + dt * rhs(initial, degree)
    stage = 0.75 * initial + 0.25 * (stage + dt * rhs(stage, degree))
    return initial / 3 + (2 / 3) * (stage + dt * rhs(stage, degree))
