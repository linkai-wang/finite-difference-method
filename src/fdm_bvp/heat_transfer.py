"""Steady heat transfer in a rectangular copper microchannel wall.

Physical inputs come from Kim and Mudawar (2010), Tables 1 and 2 and §4.
The closed-form temperature and axial heat rates follow their Eqs. 15–17.
The published interface temperatures are prescribed for this wall subproblem.
"""

import numpy as np

from .solver import solve_dirichlet


LENGTH_M = 528e-6                  # m, channel height / fin length
THICKNESS_M = 86e-6                # m, thickness between the coolant channels
CONDUCTIVITY = 387.6               # W/(m K), copper
CONVECTION_COEFFICIENT = 50_000.0   # W/(m² K), uniform on both sides
COOLANT_K = 300.0                  # K, bulk fluid
BASE_K = 312.62                    # K, fin-base interface (1D analytical)
TIP_K = 308.09                     # K, fin-tip interface (1D analytical)
PAPER_BASE_HEAT_RATE = 561.63       # W/m of channel depth, 1D analytical
PAPER_TIP_HEAT_RATE = 50.14         # W/m of channel depth, 1D analytical
INTERVALS = 40                     # project mesh choice

def exact_temperature(x, convection=CONVECTION_COEFFICIENT):
    """Return the wall temperature in K for x in meters, using Eq. 15."""
    x = np.asarray(x, dtype=float)
    m = np.sqrt(2 * convection / (CONDUCTIVITY * THICKNESS_M))
    theta_base = BASE_K - COOLANT_K
    theta_tip = TIP_K - COOLANT_K
    return COOLANT_K + (
        theta_base * np.sinh(m * (LENGTH_M - x)) + theta_tip * np.sinh(m * x)
    ) / np.sinh(m * LENGTH_M)


def compute_heat_study(convection=CONVECTION_COEFFICIENT):
    """Solve the wall problem and measure errors and heat rates."""
    if not np.isfinite(convection) or convection <= 0:
        raise ValueError("the convection coefficient must be finite and positive")
    m_squared = 2 * convection / (CONDUCTIVITY * THICKNESS_M)
    m = np.sqrt(m_squared)
    theta_base = BASE_K - COOLANT_K
    theta_tip = TIP_K - COOLANT_K
    x, temperature_excess, residual = solve_dirichlet(
        0.0, LENGTH_M, theta_base, theta_tip,
        lambda x: 0.0, lambda x: -m_squared, lambda x: 0.0, INTERVALS,
    )
    numerical = COOLANT_K + temperature_excess
    exact = exact_temperature(x, convection)

    # Independently express theta as A exp(mx) + B exp(-mx). Differentiate
    # that form analytically to verify the ODE and its boundary conditions.
    growing_at_tip = np.exp(m * LENGTH_M)
    decaying_at_tip = np.exp(-m * LENGTH_M)
    growing_coefficient = (
        theta_tip - theta_base * decaying_at_tip
    ) / (growing_at_tip - decaying_at_tip)
    decaying_coefficient = theta_base - growing_coefficient
    growing_term = growing_coefficient * np.exp(m * x)
    decaying_term = decaying_coefficient * np.exp(-m * x)
    theta_check = growing_term + decaying_term
    # In this dimensional equation the two terms have units K/m².
    ode_residual = m**2 * theta_check - m_squared * (exact - COOLANT_K)
    exact_boundary_error = np.max(np.abs(theta_check[[0, -1]] - [theta_base, theta_tip]))

    # Second-order one-sided derivatives of the FDM result. Times k and wall
    # thickness, Fourier's law yields axial heat rates per m of channel depth.
    spacing = LENGTH_M / INTERVALS
    base_derivative = (
        -3 * temperature_excess[0] + 4 * temperature_excess[1] - temperature_excess[2]
    ) / (2 * spacing)
    tip_derivative = (
        3 * temperature_excess[-1] - 4 * temperature_excess[-2] + temperature_excess[-3]
    ) / (2 * spacing)
    k_times_thickness = CONDUCTIVITY * THICKNESS_M
    base_heat_rate = -k_times_thickness * base_derivative
    tip_heat_rate = -k_times_thickness * tip_derivative
    # The lateral convection integral accounts for both sides of the wall.
    integrated_excess = spacing * (
        0.5 * (temperature_excess[0] + temperature_excess[-1]) + temperature_excess[1:-1].sum()
    )
    lateral_heat_rate = 2 * convection * integrated_excess
    exact_base_heat_rate = -k_times_thickness * m * (growing_term[0] - decaying_term[0])
    exact_tip_heat_rate = -k_times_thickness * m * (growing_term[-1] - decaying_term[-1])

    midpoint = INTERVALS // 2
    return {
        "x": x,
        "numerical": numerical,
        "exact": exact,
        "residual": float(residual),
        "max_error": float(np.max(np.abs(numerical - exact))),
        "midpoint_k": float(numerical[midpoint]),
        "midpoint_exact_k": float(exact[midpoint]),
        "base_heat_rate": float(base_heat_rate),
        "tip_heat_rate": float(tip_heat_rate),
        "lateral_heat_rate": float(lateral_heat_rate),
        "heat_balance_residual": float(abs(base_heat_rate - tip_heat_rate - lateral_heat_rate)),
        "exact_base_heat_rate": float(exact_base_heat_rate),
        "exact_tip_heat_rate": float(exact_tip_heat_rate),
        "paper_base_heat_rate": PAPER_BASE_HEAT_RATE,
        "paper_tip_heat_rate": PAPER_TIP_HEAT_RATE,
        "biot": convection * THICKNESS_M / (2 * CONDUCTIVITY),
        "m": float(m),
        "closed_form_ode_residual": float(np.max(np.abs(ode_residual))),
        "exact_boundary_error": float(exact_boundary_error),
        "physical_checks": {
            "above_coolant": bool(np.all(numerical > COOLANT_K)),
            "temperature_decreases": bool(np.all(np.diff(numerical) < 0)),
            "base_heat_rate_exceeds_tip": bool(base_heat_rate > tip_heat_rate > 0),
        },
    }
