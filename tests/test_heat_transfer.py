import numpy as np

from fdm_bvp.heat_transfer import compute_heat_study


def test_wall_matches_independent_analytic_profile_and_physical_checks():
    study = compute_heat_study()
    x, numerical = study["x"], study["numerical"]
    # Compute the independent exponential form using the paper's printed data.
    length = 528e-6
    m = np.sqrt(2 * 50_000 / (387.6 * 86e-6))
    coefficients = np.linalg.solve([[1, 1], [np.exp(m*length), np.exp(-m*length)]], [12.62, 8.09])
    analytical = 300 + coefficients @ np.array([np.exp(m*x), np.exp(-m*x)])
    np.testing.assert_allclose(numerical, analytical, atol=1e-4, rtol=0)
    np.testing.assert_array_equal(numerical[[0, -1]], [312.62, 308.09])
    assert np.all(np.diff(numerical) < 0) and np.all(numerical > 300)
    assert study["base_heat_rate"] > study["tip_heat_rate"] > 0
    assert study["heat_balance_residual"] / study["lateral_heat_rate"] < 5e-4


def test_fixed_end_sensitivity():
    cases = [compute_heat_study(h) for h in (25_000, 50_000, 75_000)]
    assert np.all(np.diff([row["midpoint_k"] for row in cases]) < 0)
    assert np.all(np.diff([row["lateral_heat_rate"] for row in cases]) > 0)
    assert cases[0]["tip_heat_rate"] > 0 > cases[-1]["tip_heat_rate"]
    assert cases[-1]["numerical"].min() < cases[-1]["numerical"][-1]
    for row in cases:
        np.testing.assert_array_equal(row["numerical"][[0, -1]], [312.62, 308.09])
        assert row["max_error"] < 1e-4
