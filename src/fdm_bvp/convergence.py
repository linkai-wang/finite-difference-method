"""Measure the maximum nodal error under repeated mesh halving."""

from math import log2

from .textbook import LEFT, RIGHT, solve_textbook


def run_convergence():
    """Return one error, observed order and residual per grid."""
    rows = []
    for intervals in (10, 20, 40, 80, 160, 320):
        comparison = solve_textbook(intervals)
        error = float(comparison["absolute_error"].max())
        reduction = rows[-1]["error"] / error if rows else None
        rows.append({
            "intervals": intervals,
            "h": (RIGHT - LEFT) / intervals,
            "error": error,
            "order": log2(reduction) if reduction is not None else None,
            "reduction": reduction,
            "residual": comparison["residual"],
        })
    return rows
