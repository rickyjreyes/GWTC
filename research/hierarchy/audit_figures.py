"""Render only computed quantities. No hierarchical tail is plotted."""

import sys
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

H = Path(__file__).resolve().parent
DARK = "#173047"
BLUE = "#155ba4"
ORANGE = "#ae4f15"
TEAL = "#09745b"
mpl.rcParams.update(
    {
        "font.size": 10,
        "text.color": DARK,
        "axes.labelcolor": DARK,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.spines.left": False,
        "axes.spines.bottom": False,
        "svg.fonttype": "none",
        "svg.hashsalt": "GWTC31",
        "font.family": "DejaVu Sans",
        "axes.axisbelow": True,
        "ytick.color": DARK,
        "xtick.color": DARK,
    }
)


def panel(title, desc):
    fig, ax = plt.subplots(figsize=(8.3, 4.9))
    fig.subplots_adjust(left=0.11, bottom=0.18, top=0.76, right=0.965)
    fig.text(0.055, 0.90, title, fontsize=15, fontweight="bold")
    fig.text(0.055, 0.835, desc, fontsize=10)
    ax.grid(axis="y", color="#dde4eb", linewidth=0.9)
    ax.tick_params(length=0, pad=6)
    return fig, ax


def save(fig, name):
    svg = H / (name + ".svg")
    fig.savefig(svg, metadata={"Date": None})
    svg.write_text(
        "".join(line.rstrip() + "\n" for line in svg.read_text().splitlines())
    )
    if "--preview" in sys.argv:
        fig.savefig(Path(sys.argv[-1]) / (name + ".png"), dpi=100)
    plt.close(fig)


def kde():
    df = pd.read_csv(H / "kde_null.csv")
    fig, ax = panel(
        "How often does the frozen KDE null exceed the score?",
        "One-sided tail probability at fixed sample size. The pooled comparison is retrospective.",
    )
    for n, label, color in [
        (67, "GWTC-6, 67 events", BLUE),
        (171, "GWTC-5 + 6, 171 events", ORANGE),
    ]:
        g = df[(df.N == n) & (df["T"].between(-9, 28))]
        ax.semilogy(g["T"], g.p, color=color, lw=2.5, label=label)
        r = g[g.observed].iloc[0]
        ax.scatter(r["T"], r.p, s=60, color=color, zorder=4, edgecolor="white")
        ax.annotate(
            f'  T = {r["T"]:.2f}, p = {r.p:.3g}',
            xy=(r["T"], r.p),
            xytext=(3, 7),
            textcoords="offset points",
            color=color,
            weight="bold",
        )
    ax.axhline(2.8665157188e-7, ls="--", color="#5b6777")
    ax.text(-7.9, 4.5e-7, "5σ threshold", color="#5b6777")
    ax.set(xlim=(-9, 28), ylim=(3e-8, 1.2), xlabel="Twice log likelihood ratio")
    ax.legend(frameon=False, loc="upper right")
    save(fig, "kde_tail")
    db = pd.read_csv(H / "five_sigma_grid.csv")
    fig, ax = panel(
        "Independent chance of reaching 5σ against the KDE",
        "Scenarios use one fixed sample size and require a positive score. Shading shows effect uncertainty.",
    )
    ax.fill_between(db.N, db.bb_low, db.bb_high, color=TEAL, alpha=0.09)
    for k, color, label in [
        ("empirical", BLUE, "Repeat GWTC-6 score distribution"),
        ("frozen", ORANGE, "Frozen exponential alternative"),
        ("bb_mean", TEAL, "Average over uncertain GWTC-6 effects"),
    ]:
        ax.plot(db.N, db[k], label=label, color=color, lw=2.3)
    ax.set(
        xlim=(0, 2000), ylim=(0, 1.01), xlabel="Additional independent eligible events"
    )
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    ax.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="none")
    save(fig, "kde_design")


def populations():
    s = pd.read_csv(H / "population.csv")
    df = s[s.selection == "PR31"]
    fig, ax = panel(
        "GWTC-6 likelihood gains across population models",
        "Each row uses the same 67 events. Horizontal lines span all single-event deletions.",
    )
    ax.grid(False)
    ax.grid(axis="x", color="#dde4eb")
    fig.subplots_adjust(left=0.20)
    ax.axvline(0, color=DARK, lw=1.1)
    for i, r in enumerate(df.itertuples()):
        y = 2 - i
        ax.hlines(y, r.loo6_min, r.loo6_max, color=BLUE, lw=3)
        ax.scatter(r.T6, y, color=BLUE, s=70, zorder=4, edgecolor="white")
        ax.text(r.T6, y + 0.18, f"{r.T6:.2f}", ha="center", color=BLUE, weight="bold")
    ax.axvline(
        5.5019229284, color=ORANGE, ls="--", lw=1.5, label="Original KDE gain (5.50)"
    )
    ax.set(
        yticks=[2, 1, 0],
        yticklabels=["PL + Peak", "Two peaks", "Spline"],
        ylim=(-0.48, 2.72),
        xlim=(-0.12, 6.44),
        xlabel="Twice log predictive ratio, uncalibrated",
    )
    ax.legend(frameon=True, framealpha=1.0, edgecolor="white", loc="upper right")
    save(fig, "population_gain")


if __name__ == "__main__":
    kde()
    if "--kde-only" not in sys.argv:
        populations()
