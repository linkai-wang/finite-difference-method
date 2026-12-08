"""Draw the five poster figures at their intended physical scale."""

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle
from matplotlib.ticker import FixedLocator, LogFormatterMathtext, NullLocator
import numpy as np

from .heat_transfer import LENGTH_M, exact_temperature
from .textbook import exact_solution


NAVY = "#24323F"
TEAL = "#087E81"
ORANGE = "#A7421C"
DARK = "#202B37"
PALE = "#EAF4F1"
FIGURE_WIDTH = 10.67

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 22.5, "axes.labelsize": 25,
    "legend.fontsize": 21, "pdf.fonttype": 42, "mathtext.fontset": "dejavusans",
    "text.color": DARK, "axes.labelcolor": DARK, "xtick.color": DARK,
    "ytick.color": DARK, "axes.edgecolor": "#748494", "axes.spines.right": False,
    "axes.spines.top": False, "grid.color": "#E0E7EE", "axes.linewidth": 1.2,
    "xtick.major.size": 5, "ytick.major.size": 5,
})


def save(fig, folder, name):
    fig.savefig(folder / f"{name}.pdf", metadata={"CreationDate": None})
    plt.close(fig)


def chart(height):
    fig, ax = plt.subplots(figsize=(FIGURE_WIDTH, height))
    fig.subplots_adjust(left=0.14, right=0.975, bottom=0.26, top=0.94)
    ax.grid(True)
    ax.set_axisbelow(True)
    return fig, ax


def stencil(folder):
    fig, ax = plt.subplots(figsize=(FIGURE_WIDTH, 1.85), layout="none")
    ax.set_position([0, 0, 1, 1])
    ax.set(xlim=(-0.7, 8.7), ylim=(-2.37, 2.31))
    ax.axis("off")
    ax.add_patch(Rectangle((2.58, -0.34), 2.84, 0.68, color=PALE, linewidth=0))
    ax.plot([0, 8], [0, 0], color="#8CA1B5", lw=2)
    ax.scatter([0, 8], [0, 0], marker="s", color=NAVY, s=165, zorder=3)
    ax.scatter([1, 2, 6, 7], [0]*4, facecolor="white", edgecolor=TEAL, s=115, linewidths=2, zorder=3)
    ax.scatter([3, 4, 5], [0]*3, color=TEAL, s=[135, 235, 135], zorder=3)
    for node, label in zip((0, 3, 4, 5, 8), (r"$x_0$", r"$x_{i-1}$", r"$x_i$", r"$x_{i+1}$", r"$x_N$")):
        ax.text(node, -0.49, label, fontsize=26, ha="center", va="top")
    ax.annotate("", xy=(5, 0.56), xytext=(4, 0.56), arrowprops={"arrowstyle": "<->", "color": TEAL, "lw": 1.8})
    ax.text(4.5, 0.62, r"$h$", ha="center", color=TEAL, va="bottom")
    ax.text(4, 1.77, "Three-point stencil", ha="center", color=NAVY, weight="bold")
    ax.text(0, 0.64, r"Known $\alpha$", color=NAVY, ha="left")
    ax.text(8, 0.64, r"Known $\beta$", color=NAVY, ha="right")
    ax.text(4, -2.06, "Interior values are unknown", ha="center", color=TEAL)
    save(fig, folder, "stencil")


def textbook_plot(folder, study):
    fig, ax = chart(3.30)
    dense = np.linspace(1, 2, 301)
    ax.plot(dense, exact_solution(dense), color=NAVY, lw=3.6, label="Exact")
    ax.plot(study["x"], study["numerical"], "o", ms=10, mfc="white", mew=2.5, color=TEAL, label=r"FDM ($N=10$)")
    ax.set(xlabel=r"Position $x$", ylabel=r"Solution $u(x)$", xticks=[1, 1.25, 1.5, 1.75, 2], yticks=[1, 1.25, 1.5, 1.75, 2])
    ax.legend(loc="upper left", frameon=False)
    save(fig, folder, "textbook_solution")


def convergence_plot(folder, rows):
    fig, ax = plt.subplots(figsize=(155 / 25.4, 3.12))
    fig.subplots_adjust(left=0.22, right=0.94, bottom=0.28, top=0.95)
    ax.grid(True)
    ax.set_axisbelow(True)
    h = np.array([row["h"] for row in rows])
    error = np.array([row["error"] for row in rows])
    ax.loglog(h, 2 * error[0] * (h / h[0])**2, "--", lw=3, color=ORANGE, label="Reference slope 2")
    ax.loglog(h, error, "o-", ms=9, mfc="white", mew=2.3, color=NAVY, lw=2.8, label="Measured error")
    ax.set_ylim(2.6e-8, 4e-4)
    ax.set_xlabel(r"Step size $h$", fontsize=21)
    ax.set_ylabel(r"Max. error $E(h)$", fontsize=21)
    ax.tick_params(labelsize=19)
    ax.xaxis.set_major_locator(FixedLocator([0.003125, 0.0125, 0.05, 0.1]))
    ax.set_xticklabels(["0.003125", "0.0125", "0.05", "0.1"])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_major_locator(FixedLocator([1e-7, 1e-6, 1e-5, 1e-4]))
    ax.yaxis.set_major_formatter(LogFormatterMathtext())
    ax.tick_params(axis="y", labelsize=26)
    ax.yaxis.set_minor_locator(NullLocator())
    ax.legend(loc="upper left", frameon=False, handlelength=1.5, fontsize=19, labelspacing=0.25)
    save(fig, folder, "convergence")


def fin_diagram(folder):
    fig, ax = plt.subplots(figsize=(FIGURE_WIDTH, 1.93), layout="none")
    ax.set_position([0, 0, 1, 1])
    ax.set(xlim=(-1.9, 11.9), ylim=(-1.1, 2.65))
    ax.axis("off")
    ax.add_patch(Rectangle((0, -0.62), 10, 2.9, facecolor=PALE, linewidth=0))
    ax.add_patch(Rectangle((0, 0.32), 10, 0.84, facecolor="#ECC4A9", edgecolor=ORANGE, linewidth=1.8))
    ax.vlines([0, 10], 0.24, 1.24, color=NAVY, lw=6)
    for position in (1.8, 5.0, 8.2):
        for start, end in ((1.17, 1.71), (0.31, -0.23)):
            ax.add_patch(FancyArrowPatch((position, start), (position, end), arrowstyle="-|>", color=TEAL, lw=1.7, mutation_scale=19))
    ax.text(5, 0.74, "Copper wall", color=DARK, va="center", ha="center", weight="bold")
    ax.text(5, 2.04, "Convection to coolant", color=TEAL, va="center", ha="center")
    ax.text(-0.23, 0.75, "$T_b$\n$ x=0$", fontsize=26, color=NAVY, va="center", ha="right")
    ax.text(10.23, 0.75, "$T_t$\n$ x=L$", fontsize=26, color=NAVY, va="center", ha="left")
    ax.text(5, -0.82, "Axial position along the wall", ha="center", va="center")
    save(fig, folder, "copper_wall")


def heat_plot(folder, study):
    fig, ax = chart(3.24)
    fig.subplots_adjust(left=0.14, right=0.967, top=0.92, bottom=0.29)
    dense = np.linspace(0, LENGTH_M, 301)
    ax.plot(dense * 1e6, exact_temperature(dense), color=NAVY, lw=3.6, label="Eq. (15) of [2]")
    ax.plot(study["x"][::4] * 1e6, study["numerical"][::4], "o", ms=10, mfc="white", mew=2.5,
            color=TEAL, label=r"FDM (every 4th node)")
    ax.set(xlabel=r"Position $x$ ($\mu$m)", ylabel="Temperature (K)", xticks=[0, 132, 264, 396, 528], yticks=[308, 310, 312])
    ax.yaxis.label.set_size(22.5)
    ax.legend(loc="upper right", frameon=False, handlelength=1.8)
    save(fig, folder, "wall_temperature")
