"""Compact figures for web display, independent of poster typography."""

import numpy as np

from .plotting import NAVY, ORANGE, TEAL, plt
from .heat_transfer import LENGTH_M, exact_temperature
from .textbook import exact_solution


def draw_web_figures(folder, book, convergence, wall, sensitivity):
    with plt.rc_context({"font.size": 10, "axes.labelsize": 11, "legend.fontsize": 9}):
        fig, axes = plt.subplots(1, 2, figsize=(9, 3.45), layout="constrained")
        ax = axes[0]
        x = np.linspace(book["x"][0], book["x"][-1], 200)
        ax.plot(x, exact_solution(x), color=NAVY, label="Exact solution")
        ax.plot(book["x"], book["numerical"], "o", mfc="white", color=TEAL, label="FDM · N = 10")
        ax.set(title="Textbook benchmark", xlabel="Position x", ylabel="Solution u(x)")
        ax = axes[1]
        h = np.array([row["h"] for row in convergence])
        error = np.array([row["error"] for row in convergence])
        ax.loglog(h, 2 * error[0] * (h / h[0])**2, "--", color=ORANGE, label="Slope 2 reference")
        ax.loglog(h, error, "o-", mfc="white", color=NAVY, label="Maximum nodal error")
        ax.set(title="Mesh refinement", xlabel="Step size h", ylabel="Error E(h)")
        for ax in axes:
            ax.grid(True, alpha=0.7)
            ax.legend(frameon=False)
        fig.savefig(folder / "benchmark_and_convergence.png", dpi=155)
        plt.close(fig)

        fig, axes = plt.subplots(1, 2, figsize=(9, 3.55), layout="constrained", sharex=True)
        ax = axes[0]
        x = np.linspace(0, LENGTH_M, 200)
        ax.plot(x * 1e6, exact_temperature(x), color=NAVY, label="Analytical wall profile")
        ax.plot(wall["x"][::4] * 1e6, wall["numerical"][::4], "o", mfc="white", color=TEAL, label="FDM · every fourth node")
        ax.set(title="Copper microchannel wall", xlabel="Position (µm)", ylabel="Temperature (K)")
        ax = axes[1]
        for (coefficient, study), color, style in zip(sensitivity, (TEAL, NAVY, ORANGE), ("--", "-", "-.")):
            ax.plot(study["x"] * 1e6, study["numerical"], style, color=color, label=f"{coefficient / 1000:g} kW/(m² K)")
        ax.set(title="Convection sensitivity (fixed ends)", xlabel="Position (µm)", ylabel="Temperature (K)")
        for ax in axes:
            ax.grid(True, alpha=0.7)
            ax.legend(frameon=False)
        fig.savefig(folder / "wall_and_sensitivity.png", dpi=155)
        plt.close(fig)
