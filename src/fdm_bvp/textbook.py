"""Burden and Faires, Numerical Analysis, 9th ed., Section 11.3, Example 1."""

import numpy as np

from .solver import solve_dirichlet


LEFT, RIGHT = 1.0, 2.0
LEFT_VALUE, RIGHT_VALUE = 1.0, 2.0
LOG_TWO = np.log(2.0)
C2 = (8.0 - 12.0 * np.sin(LOG_TWO) - 4.0 * np.cos(LOG_TWO)) / 70.0
C1 = 1.1 - C2


def first_derivative_coefficient(x):
    return 2.0 / x


def solution_coefficient(x):
    return -2.0 / x**2


def forcing(x):
    return np.sin(np.log(x)) / x**2


def exact_solution(x):
    """Closed form from Section 11.1, Example 2, on the same interval."""
    x = np.asarray(x, dtype=float)
    t = np.log(x)
    return C1 * x + C2 / x**2 - 0.3 * np.sin(t) - 0.1 * np.cos(t)


def solve_textbook(intervals):
    """Return the nodal comparison and the infinity norm of the scaled residual."""
    x, numerical, residual = solve_dirichlet(
        LEFT,
        RIGHT,
        LEFT_VALUE,
        RIGHT_VALUE,
        first_derivative_coefficient,
        solution_coefficient,
        forcing,
        intervals,
    )
    exact = exact_solution(x)
    return {
        "x": x,
        "numerical": numerical,
        "exact": exact,
        "absolute_error": np.abs(numerical - exact),
        "residual": float(residual),
    }


def verify_textbook():
    """Check the analytic ODE and boundary data, using analytic differentiation."""
    x = np.linspace(LEFT, RIGHT, 201)
    sine, cosine = np.sin(np.log(x)), np.cos(np.log(x))
    y_prime = C1 - 2.0 * C2 / x**3 + (0.1 * sine - 0.3 * cosine) / x
    y_double_prime = 6.0 * C2 / x**4 + (0.2 * sine + 0.4 * cosine) / x**2
    ode_defect = (
        y_double_prime
        + first_derivative_coefficient(x) * y_prime
        + solution_coefficient(x) * exact_solution(x)
        - forcing(x)
    )
    boundary_defect = exact_solution(x[[0, -1]]) - [LEFT_VALUE, RIGHT_VALUE]
    np.testing.assert_allclose(ode_defect, 0.0, rtol=0, atol=1e-12)
    np.testing.assert_allclose(boundary_defect, 0.0, rtol=0, atol=1e-12)

    return {
        "exact_ode_defect": float(np.max(np.abs(ode_defect))),
        "exact_boundary_defect": float(np.max(np.abs(boundary_defect))),
    }
