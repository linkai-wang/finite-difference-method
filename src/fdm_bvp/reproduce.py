"""Regenerate poster data, tables and vector figures with Python and NumPy."""

import csv
import json
from pathlib import Path
import argparse

import numpy as np

from .convergence import run_convergence
from .heat_transfer import (BASE_K, CONDUCTIVITY, CONVECTION_COEFFICIENT, COOLANT_K,
                           INTERVALS, LENGTH_M, THICKNESS_M, TIP_K, compute_heat_study)
from . import plotting
from .web_figures import draw_web_figures
from .textbook import (C1, C2, first_derivative_coefficient, forcing,
                              solution_coefficient, solve_textbook, verify_textbook)


def write_csv(path, columns, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(columns)
        writer.writerows(rows)


def scientific_tex(value):
    coefficient, power = f"{value:.2e}".split("e")
    return rf"{coefficient}\mathbin{{\times}}10^{{{int(power)}}}"


def write_tex(folder, book, convergence, heat, slope):
    # Data consumed by poster/main.tex to keep displayed results in sync.
    macros = {
        "BookCOne": f"{C1:.8f}", "BookCTwo": f"{C2:.8f}",
        "BookFirst": f"{book['numerical'][1]:.8f}",
        "BookWorstCoarse": scientific_tex(convergence[0]["error"]),
        "BookWorstFine": scientific_tex(convergence[-1]["error"]),
        "FinestOrder": f"{convergence[-1]['order']:.5f}",
        "FitOrder": f"{slope:.3f}", "FinestReduction": f"{convergence[-1]['reduction']:.2f}",
        "HeatMidpoint": f"{heat['midpoint_k']:.5f}",
        "HeatIntervals": str(INTERVALS), "HeatStep": f"{LENGTH_M * 1e6 / INTERVALS:.1f}",
        "HeatLength": f"{LENGTH_M * 1e6:.0f}", "HeatThickness": f"{THICKNESS_M * 1e6:.0f}",
        "HeatConductivity": f"{CONDUCTIVITY:.1f}", "HeatH": f"{CONVECTION_COEFFICIENT:,.0f}".replace(",", r"\,"),
        "HeatCoolant": f"{COOLANT_K:.0f}", "HeatBase": f"{BASE_K:.2f}", "HeatTip": f"{TIP_K:.2f}",
        "HeatError": scientific_tex(heat["max_error"]),
        "HeatBaseRate": f"{heat['base_heat_rate']:.2f}", "HeatTipRate": f"{heat['tip_heat_rate']:.2f}",
        "PaperBaseRate": f"{heat['paper_base_heat_rate']:.2f}", "PaperTipRate": f"{heat['paper_tip_heat_rate']:.2f}",
    }
    # The first interior equation is shown in the worked calculation.
    h = convergence[0]["h"]
    x1 = book["x"][1]
    macros["WorkedA"] = f"{(-2 + h**2 * solution_coefficient(x1)):.8f}"
    macros["WorkedC"] = f"{(1 + h * first_derivative_coefficient(x1) / 2):.8f}"
    macros["WorkedRhs"] = f"{(h**2 * forcing(x1) - (1 - h * first_derivative_coefficient(x1) / 2)):.8f}"
    (folder / "poster_values.tex").write_text(
        "".join(rf"\newcommand{{\{name}}}{{{value}}}" + "\n" for name, value in macros.items()), encoding="ascii")

    book_rows = []
    for i in (1, 3, 5, 7, 9):
        book_rows.append(
            f"{book['x'][i]:.1f} & {book['numerical'][i]:.8f} & {book['exact'][i]:.8f} & "
            + f"${scientific_tex(book['absolute_error'][i])}$" + r" \\" + "\n"
        )
    (folder / "textbook_rows.tex").write_text("".join(book_rows), encoding="ascii")

    convergence_rows = []
    for row in convergence:
        order = f"{row['order']:.5f}" if row["order"] is not None else "--"
        convergence_rows.append(
            f"{row['intervals']} & {1e3 * row['h']:.6g} & ${scientific_tex(row['error'])}$ & {order}" + r" \\" + "\n"
        )
    (folder / "convergence_rows.tex").write_text("".join(convergence_rows), encoding="ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path.cwd(), help="Root for results/ and figures/")
    root = parser.parse_args().output
    figures, results = root / "figures", root / "results"
    figures.mkdir(parents=True, exist_ok=True)
    results.mkdir(parents=True, exist_ok=True)

    book = solve_textbook(10)
    book_checks = verify_textbook()
    convergence = run_convergence()
    heat = compute_heat_study()
    sensitivity = [(hc, compute_heat_study(hc)) for hc in (25_000, 50_000, 75_000)]
    slope = float(np.polyfit(np.log([row["h"] for row in convergence]),
                             np.log([row["error"] for row in convergence]), 1)[0])

    np.testing.assert_array_equal(book["numerical"][[0, -1]], [1, 2])
    np.testing.assert_array_equal(heat["numerical"][[0, -1]], [BASE_K, TIP_K])
    np.testing.assert_array_less([row["residual"] for row in convergence], 1e-12)
    np.testing.assert_allclose([row["order"] for row in convergence[1:]], 2, atol=0.02, rtol=0)
    np.testing.assert_array_less(heat["residual"], 1e-12)
    np.testing.assert_array_less(heat["max_error"], 1e-4)
    np.testing.assert_array_less(heat["closed_form_ode_residual"], 1e-6)
    np.testing.assert_array_less(heat["exact_boundary_error"], 1e-12)
    np.testing.assert_array_less(heat["heat_balance_residual"], 0.2)
    np.testing.assert_equal(list(heat["physical_checks"].values()), [True, True, True])
    np.testing.assert_array_less([case["max_error"] for _, case in sensitivity], 1e-4)
    np.testing.assert_array_less(np.diff([case["midpoint_k"] for _, case in sensitivity]), 0)
    np.testing.assert_array_less(-np.diff([case["lateral_heat_rate"] for _, case in sensitivity]), 0)

    write_csv(results / "textbook.csv", ("x", "FDM", "exact", "absolute_error"),
              zip(*(book[key] for key in ("x", "numerical", "exact", "absolute_error"))))
    write_csv(results / "convergence.csv", tuple(convergence[0]), (row.values() for row in convergence))
    write_csv(results / "wall_temperature.csv", ("x_m", "FDM_K", "exact_K", "absolute_error_K"),
              zip(heat["x"], heat["numerical"], heat["exact"], np.abs(heat["numerical"] - heat["exact"])))
    metrics = ("midpoint_k", "lateral_heat_rate", "base_heat_rate", "tip_heat_rate", "max_error", "heat_balance_residual")
    write_csv(results / "convection_sensitivity.csv", ("h_c_W_per_m2_K", *metrics),
              ((hc, *(case[key] for key in metrics)) for hc, case in sensitivity))
    write_csv(results / "convection_profiles.csv", ("h_c_W_per_m2_K", "x_m", "FDM_K", "exact_K"),
              ((hc, x, u, exact) for hc, case in sensitivity
               for x, u, exact in zip(case["x"], case["numerical"], case["exact"])))
    validation = {"textbook": book_checks, "convergence": convergence, "fitted_order": slope,
                  "heat": {key: value for key, value in heat.items() if not isinstance(value, np.ndarray)}}
    (results / "verification.json").write_text(json.dumps(validation, indent=2) + "\n", encoding="ascii")
    write_tex(results, book, convergence, heat, slope)

    plotting.stencil(figures)
    plotting.textbook_plot(figures, book)
    plotting.convergence_plot(figures, convergence)
    plotting.fin_diagram(figures)
    plotting.heat_plot(figures, heat)
    draw_web_figures(figures, book, convergence, heat, sensitivity)
    print(f"Textbook: E(h) = {convergence[0]['error']:.8g} to {convergence[-1]['error']:.8g}; "
          f"fit = {slope:.6f}, finest pair = {convergence[-1]['order']:.6f}.")
    print(f"Copper wall: midpoint {heat['midpoint_k']:.8f} K; max error {heat['max_error']:.8g} K.")
    print("Numerical checks passed. Rebuilt results/ and figures/.")


if __name__ == "__main__":
    main()
