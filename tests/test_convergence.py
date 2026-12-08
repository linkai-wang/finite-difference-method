import numpy as np

from fdm_bvp import solve_dirichlet
from fdm_bvp.convergence import run_convergence
from fdm_bvp.textbook import verify_textbook


def test_sine_manufactured_solution_is_second_order():
    errors = []
    for n in (12, 24, 48):
        x, u, _ = solve_dirichlet(0, 1, 0, 0, lambda x: 0, lambda x: 0,
                                 lambda x: -np.pi**2 * np.sin(np.pi*x), n)
        errors.append(np.max(np.abs(u - np.sin(np.pi*x))))
    assert errors[-1] > 1e-5  # this fixture exercises truncation error
    np.testing.assert_allclose(np.log2(np.array(errors[:-1]) / errors[1:]), 2, atol=0.01, rtol=0)


def test_textbook_exact_formula_and_grid_refinement():
    assert verify_textbook()["exact_ode_defect"] < 1e-12
    rows = run_convergence()
    assert [row["intervals"] for row in rows] == [10, 20, 40, 80, 160, 320]
    np.testing.assert_allclose([row["order"] for row in rows[1:]], 2, atol=0.015, rtol=0)
