"""Approximate u(x) = sin(pi*x) on [0, 1]."""

from math import pi, sin

from fdm_bvp import solve_dirichlet

x, u, residual = solve_dirichlet(
    0, 1, 0, 0, lambda x: 0, lambda x: 0, lambda x: -(pi**2) * sin(pi * x), 40
)
print(f"u({x[20]:.1f}) ≈ {u[20]:.8f}; scaled residual {residual:.2e}")
