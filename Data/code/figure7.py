"""Render Figure 7 from released Fig7a_FigS8a.csv and Fig7b.csv, or raw results."""
import argparse
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from figstyle import INK, MID, MM, axmm, newfig, style


GRAY = "#5A5A5A"
BLUE = "#0E4256"
LINES = [
    ("contour", "exact contour rows", BLUE, "s"),
    ("best", "best straight direction", GRAY, "^"),
    ("now", "present rows", INK, "o"),
    ("random", "random orientation", MID, None),
]
BARS = [
    ("realised_random", "random orientation", MID),
    ("realised", "present rows", INK),
    ("realised_best", "best straight direction", GRAY),
    (None, "exactly on the contour", BLUE),
]


def from_results(results):
    """Use the same full set of hillslope fields for all comparisons in panel b."""
    slope = [
        dict(slope_from=group[0], slope_to=group[1], rows=label,
             correction_for_long_slopes=0, P=group[3][key][0],
             lower=group[3][key][1], upper=group[3][key][2])
        for group in results["slope"] for key, label, _, _ in LINES
    ]
    all_fields = results[(0, "all")]
    bars = []
    for key, label, _ in BARS:
        value, lo, hi = all_fields[key][:3] if key else (1., 1., 1.)
        bars.append(dict(rows=label, realized_contour_protection=value, lower=lo, upper=hi))
    return pd.DataFrame(slope).round(5), pd.DataFrame(bars).round(5)


def draw(slope, summary):
    """Plot the no-length-correction scenario in both panels."""
    style()
    mpl.rcParams.update({
        "font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7.5,
        "ytick.labelsize": 7.5, "legend.fontsize": 7.5,
        "axes.linewidth": .6, "xtick.major.width": .6, "ytick.major.width": .6
    })
    fig = newfig(190, 74)
    for x, name in ((1, "(a)"), (90, "(b)")):
        fig.text(x / 190, 1 - 5.2 / 74, name, fontsize=9, fontweight="bold",
                 va="bottom", ha="left")
    ax = axmm(fig, 14, 6, 76, 54)
    slope = slope.loc[slope.correction_for_long_slopes.eq(0)]
    handles = {}
    for key, label, color, marker in LINES:
        data = slope.loc[slope.rows.eq(label)].sort_values("slope_from")
        if len(data) != 7 or not data.slope_from.is_unique:
            raise ValueError("Missing or duplicate slope group for " + label)
        x = ((data.slope_from + data.slope_to) / 2).values
        y, lo, hi = data[["P", "lower", "upper"]].values.T
        if not np.all((lo <= y) & (y <= hi)):
            raise ValueError("Invalid interval for " + label)
        handles[key], = ax.plot(x, y, color=color, marker=marker, ms=4, zorder=3,
                                lw=1 if key == "random" else 1.3,
                                ls=(0, (3, 1.6)) if key == "random" else "-")
        ax.fill_between(x, lo, hi, color=color, alpha=.15, lw=0, zorder=1)
    ax.set(xlim=(3, 36), ylim=(.45, 1.02), yticks=[.5, .6, .7, .8, .9, 1],
           xticks=range(5, 36, 5), xlabel="Slope (%)", ylabel="Support-practice factor, $P$")
    ax.legend([handles[k] for k in ("now", "best", "contour", "random")],
              ["present rows", "best straight rows", "exact contour rows", "random orientation"],
              loc="lower right", handlelength=2.3, handletextpad=.55,
              borderaxespad=.6, labelspacing=.6)

    ax = axmm(fig, 128, 6, 56, 54)
    if set(summary.rows) != {label for _, label, _ in BARS} or not summary.rows.is_unique:
        raise ValueError("Panel b requires four full-sample comparisons")
    summary = summary.set_index("rows")
    y = np.arange(len(BARS))[::-1]
    for i, (key, label, color) in zip(y, BARS):
        v, lo, hi = summary.loc[label, ["realized_contour_protection", "lower", "upper"]].values * 100.
        if not lo <= v <= hi or (not key and (lo, v, hi) != (100., 100., 100.)):
            raise ValueError("Invalid interval or contour reference for " + label)
        ax.barh(i, v, color=color, height=.58, lw=0, zorder=2, alpha=.9)
        ax.text(hi + 2.5 if key else 97, i, f"{v:.0f}", va="center",
                ha="left" if key else "right", fontsize=7.5, color=INK if key else "white")
        if hi > lo:
            ax.errorbar([v], [i], xerr=[[v-lo], [hi-v]], fmt="none",
                        ecolor=INK, lw=.9, capsize=1.6, zorder=4)
    ax.set_yticks(y, [label.capitalize() for _, label, _ in BARS])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set(xlim=(0, 104), ylim=(-.6, len(BARS)-.4), xticks=[0, 25, 50, 75, 100],
           xlabel="Realized contour protection (%)")
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    tables = args.data / "figure_data"
    fig = draw(pd.read_csv(tables / "Fig7a_FigS8a.csv"), pd.read_csv(tables / "Fig7b.csv"))
    args.out.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out / "Figure_7.pdf", metadata={"CreationDate": None})
    fig.savefig(args.out / "Figure_7.png", dpi=500)
    plt.close(fig)


if __name__ == "__main__":
    main()

