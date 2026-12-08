import numpy as np
import pytest

from fdm_bvp import solve_dirichlet


def zero(x):
    return 0.0


@pytest.mark.parametrize("intervals", [2, 12])
def test_linear_exact_solution_and_end_values(intervals):
    x, u, residual = solve_dirichlet(-2, 3, -1, 9, zero, zero, zero, intervals)
    np.testing.assert_allclose(u, 2 * x + 3, atol=4e-14, rtol=0)
    np.testing.assert_array_equal(u[[0, -1]], [-1, 9])
    assert residual < 2e-14


def test_manufactured_solution_with_first_derivative_and_reaction():
    # For y=exp(x), y'=y''=exp(x), with p=1+x and q=-3.
    x, u, residual = solve_dirichlet(
        -0.5, 1, np.exp(-0.5), np.e, lambda x: 1 + x, lambda x: -3,
        lambda x: (x - 1) * np.exp(x), 80,
    )
    error = np.max(np.abs(u - np.exp(x)))
    assert 1e-7 < error < 2e-4
    assert residual < 1e-13


def test_variables_match_independent_dense_assembly():
    def p(x): return x - 1.2
    def q(x): return -x**2
    def f(x): return np.cos(x)

    x, u, residual = solve_dirichlet(-0.5, 1.5, 3, -1, p, q, f, 12)
    h = x[1] - x[0]
    # Assemble an unscaled system with two full rows for the boundary data.
    matrix = np.zeros((len(x), len(x)))
    matrix[0, 0] = matrix[-1, -1] = 1
    forcing = f(x)
    forcing[[0, -1]] = [3, -1]
    for i in range(1, len(x) - 1):
        matrix[i, i-1:i+2] = (np.array([1, -2, 1]) / h**2
                             + p(x[i]) * np.array([-1, 0, 1]) / (2*h)
                             + q(x[i]) * np.array([0, 1, 0]))
    np.testing.assert_allclose(u, np.linalg.solve(matrix, forcing), atol=2e-13, rtol=0)
    assert max(abs((matrix @ u - forcing)[1:-1])) * h**2 < 1e-13
    assert residual < 1e-13


@pytest.mark.parametrize("bad", [
    {"intervals": 1}, {"intervals": 2.5}, {"intervals": True}, {"a": 1},
    {"a": -float("inf")}, {"beta": float("nan")}, {"f": 2},
    {"p": lambda x: float("nan")}, {"q": lambda x: complex(1, 1)},
    {"a": 1e16, "b": 1e16 + 2}, {"b": 1e200},
])
def test_invalid_data(bad):
    arguments = dict(a=0, b=1, alpha=0, beta=1, p=zero, q=zero, f=zero, intervals=3)
    with pytest.raises(ValueError):
        solve_dirichlet(**(arguments | bad))


@pytest.mark.parametrize("reaction", [18, np.nextafter(18.0, np.inf)])
def test_unsafe_pivot_even_though_dense_matrix_is_invertible(reaction):
    # The neighboring entries are 1 on this two-row system. A pivoting
    # solver could use them, but the first Thomas pivot is too small.
    with pytest.raises(np.linalg.LinAlgError, match="interior node 1"):
        solve_dirichlet(0, 1, 0, 1, zero, lambda x: reaction, zero, 3)
