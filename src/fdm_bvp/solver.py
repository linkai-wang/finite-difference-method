"""Centered differences and Thomas elimination on a uniform grid."""

import operator
from collections.abc import Callable

import numpy as np
from numpy.typing import NDArray

ScalarFunction = Callable[[float], float]


def solve_dirichlet(
    a: float, b: float, alpha: float, beta: float, p: ScalarFunction,
    q: ScalarFunction, f: ScalarFunction, intervals: int,
) -> tuple[NDArray[np.float64], NDArray[np.float64], float]:
    """Solve u'' + p*u' + q*u = f with u(a)=alpha and u(b)=beta.

    Use at least two intervals. The scalar functions are sampled at interior
    nodes. Return all nodes, all solution values and the infinity norm of the
    residual of the h²-scaled discrete system with boundaries eliminated.
    This residual measures algebraic consistency, not continuous solution error.

    Thomas elimination takes O(N) work and storage. It uses no pivoting.
    A small pivot relative to its stencil row raises numpy.linalg.LinAlgError,
    even if a pivoting solver could solve the same system.
    """
    if isinstance(intervals, (bool, np.bool_)):
        raise ValueError("intervals must be an integer of at least two")
    try:
        n = operator.index(intervals)
    except TypeError as error:
        raise ValueError("intervals must be an integer of at least two") from error
    if n < 2:
        raise ValueError("intervals must be an integer of at least two")
    try:
        a, b, alpha, beta = map(float, (a, b, alpha, beta))
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError("endpoints and boundary values must be finite real numbers") from error
    if not np.isfinite([a, b, alpha, beta]).all() or a >= b:
        raise ValueError("use finite endpoints with a < b and finite boundary values")
    if not all(callable(fun) for fun in (p, q, f)):
        raise ValueError("p, q and f must be callable scalar functions")

    h = (b - a) / n
    h_squared = h * h
    if not np.isfinite(h_squared) or h_squared == 0:
        raise ValueError("grid spacing squared is outside floating-point range")
    x = np.linspace(a, b, n + 1)
    if not np.all(x[1:] > x[:-1]):
        raise ValueError("grid nodes must be distinct in floating-point arithmetic")
    interior = x[1:-1]
    samples = []
    for name, fun in (("p", p), ("q", q), ("f", f)):
        try:
            values = np.array([float(fun(float(xi))) for xi in interior])
        except (TypeError, ValueError, OverflowError) as error:
            raise ValueError(f"{name} must return real scalar values on interior nodes") from error
        if not np.isfinite(values).all():
            raise ValueError(f"{name} returned a non-finite value on the grid")
        samples.append(values)
    p_values, q_values, f_values = samples

    with np.errstate(over="ignore", invalid="ignore"):
        lower = 1 - (h / 2) * p_values
        diagonal = -2 + h_squared * q_values
        upper = 1 + (h / 2) * p_values
        rhs = h_squared * f_values
        rhs[0] -= lower[0] * alpha
        rhs[-1] -= upper[-1] * beta
    if not all(np.isfinite(band).all() for band in (lower, diagonal, upper, rhs)):
        raise ValueError("the discrete coefficients or right-hand side are non-finite")

    # Compare each pivot with the original row scale. This is a local safeguard,
    # not an estimate of the condition number of the full matrix.
    row_scale = np.maximum.reduce([np.abs(lower), np.abs(diagonal), np.abs(upper)])
    pivot_tolerance = 8 * np.finfo(float).eps * row_scale
    pivots, reduced_rhs = diagonal.copy(), rhs.copy()
    solution = np.empty_like(x)
    solution[0], solution[-1] = alpha, beta
    with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
        for row in range(n - 1):
            pivot = pivots[row]
            if not np.isfinite(pivot) or abs(pivot) <= pivot_tolerance[row]:
                raise np.linalg.LinAlgError(f"Thomas elimination has an unsafe pivot at interior node {row + 1}")
            if row < n - 2:
                multiplier = lower[row + 1] / pivot
                pivots[row + 1] -= multiplier * upper[row]
                reduced_rhs[row + 1] -= multiplier * reduced_rhs[row]

        solution[-2] = reduced_rhs[-1] / pivots[-1]
        for row in range(n - 3, -1, -1):
            solution[row + 1] = (reduced_rhs[row] - upper[row] * solution[row + 2]) / pivots[row]

        u = solution[1:-1]
        residual = diagonal * u - rhs
        residual[1:] += lower[1:] * u[:-1]
        residual[:-1] += upper[:-1] * u[1:]
    if not np.isfinite(solution).all() or not np.isfinite(residual).all():
        raise np.linalg.LinAlgError("Thomas elimination produced non-finite results")
    return x, solution, float(np.max(np.abs(residual)))
