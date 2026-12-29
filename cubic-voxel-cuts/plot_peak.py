"""Render enclosures only. The proofs use replay_peak.py and calibration.py."""

import argparse
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator

from calibration import Envelopes
from mix_trials import forms, value

BG = "#fbfaf6"
INK = "#153747"
MUTE = "#456170"
GRID = "#d4dddf"
BLUE = "#096884"
TEAL = "#10796c"
GOLD = "#b5580f"


def envelope(points, grid):
    # Display only. Each panel evaluates the rational trial formulas.
    out = np.full(grid.shape, np.nan)
    for left, right in pairwise(points):
        lo, hi = float(left[0]), float(right[0])
        idx = (lo <= grid) & (grid <= hi)
        t = (grid[idx] - lo) / (hi - lo)
        U, V, _ = forms(left, right)
        u = value(tuple(map(float, U)), t)
        v = value(tuple(map(float, V)), t)
        out[idx] = grid[idx] ** 2 / v - u / grid[idx]
    assert np.isfinite(out).all()
    return out


def render(path, zh=False):
    def tr(en, cn):
        return cn if zh else en

    if zh:
        matplotlib.rcParams["font.sans-serif"] = [
            "Noto Sans SC",
            "Microsoft YaHei",
            "DejaVu Sans",
        ]
    fig = plt.figure(figsize=(13.8, 7.65), facecolor=BG)
    left = fig.add_axes((0.068, 0.237, 0.399, 0.45), facecolor=BG)
    right = fig.add_axes((0.555, 0.237, 0.404, 0.45), facecolor=BG)

    def label(x, y, t, fs=11, ink=INK, weight="normal", **kw):
        fig.text(x, y, t, fontsize=fs, color=ink, weight=weight, **kw)

    label(
        0.055,
        0.93,
        tr(
            "ISO10    /    PERIODIC CONDUCTIVITY     •     PHASE INTERCHANGE",
            "ISO10    /    周期复合材料导电率    ·    交换两相位置",
        ),
        10.8,
        TEAL,
        "bold",
    )
    label(
        0.053,
        0.857,
        tr(
            "Calibration changes which contrast separates A and B better",
            "反差标定的不确定性会改变两种测量方案的优劣",
        ),
        22.4,
        INK,
        "bold",
    )
    label(
        0.055,
        0.805,
        tr(
            "The same two cells, with conductivity 1 in 564 voxels and 1/c in 436. Shaded bands enclose the continuum responses.",
            "同一对周期样品，564 格电导率为 1，436 格为 1/c。色带表示连续介质问题的上下界。",
        ),
        12,
        MUTE,
    )
    for x, title, subtitle in [
        (
            0.055,
            tr("Known contrast", "反差已知"),
            tr(
                "Readout gap  B − A   (× $10^{-3}$)",
                "两件样品的读数差  B − A   (× $10^{-3}$)",
            ),
        ),
        (
            0.54,
            tr("Uncertain contrast", "反差只知道范围"),
            tr(
                "Worst-case signed gap   (× $10^{-3}$)",
                "最坏情形的有符号读数差   (× $10^{-3}$)",
            ),
        ),
    ]:
        label(x, 0.744, title, 15, INK, "bold")
        label(x, 0.706, subtitle, 11, MUTE)
    for ax in (left, right):
        ax.spines[:].set_visible(False)
        ax.grid(axis="y", color=GRID, linewidth=0.8)
        ax.tick_params(length=0, labelsize=10.2, pad=7, colors=MUTE)
        ax.set_axisbelow(True)
    bounds = Envelopes()
    grid = np.geomspace(12, 8000, 801)
    lower = 1000 * envelope(sorted(dict(bounds.lower).items()), grid)
    upper = -1000 * envelope(sorted(dict(bounds.upper).items()), grid)
    # A collection of fixed witnesses can tighten either boundary.
    for sign, rows in ((-1, bounds.upper), (1, bounds.lower)):
        potential = np.array(
            [float(a) + float(b) / grid for _, (a, b, _, _) in rows]
        ).min(axis=0)
        flux = np.array(
            [1 / (float(d) + float(e) * grid) for _, (_, _, d, e) in rows]
        ).max(axis=0)
        fixed = 1000 * sign * (flux - potential)
        if sign == 1:
            lower = np.maximum(lower, fixed)
        else:
            upper = np.minimum(upper, fixed)
    assert np.all(lower <= upper)
    left.set(xscale="log", xlim=(12, 8000), ylim=(0, 5.95))
    left.set_yticks(range(6))
    left.xaxis.set_major_locator(FixedLocator([12, 30, 70, 200, 500, 2000, 8000]))
    left.xaxis.set_major_formatter(FuncFormatter(lambda x, i: f"{x:g}"))
    left.xaxis.set_minor_locator(NullLocator())
    left.axvspan(31.5, 180, color="#f6e7ce", alpha=0.83, zorder=0)
    left.fill_between(grid, lower, upper, color="#b3d5df")
    for y in (lower, upper):
        left.plot(grid, y, color=BLUE, lw=1.65)
    left.plot([31.5, 180], [5.46] * 2, color=GOLD, lw=1.3, marker="|", markersize=9)
    left.text(
        75,
        5.61,
        tr("All maxima", "全部最大点"),
        size=10.4,
        ha="center",
        color=GOLD,
        weight="bold",
    )
    left.text(
        70,
        3.13,
        tr("c = 70\n> 94% of peak", "c = 70\n超过峰值的 94%"),
        ha="center",
        color=INK,
        size=11.2,
        weight="bold",
        linespacing=1.36,
    )
    left.plot([70, 70], [3.91, 4.7], color=INK, lw=0.95)
    left.set_xlabel(
        tr("Phase contrast c  ·  logarithmic scale", "两相反差 c  ·  对数刻度"),
        size=11.3,
        color=MUTE,
        labelpad=9,
    )
    right.set(xlim=(0, 15), ylim=(-2, 5.95))
    right.set_xticks([0, 2.5, 5, 7.5, 10, 12.5, 15])
    right.xaxis.set_major_formatter(FuncFormatter(lambda x, i: f"{x:g}%"))
    right.set_yticks([-2, 0, 1, 2, 3, 4, 5])
    right.axhspan(-2, 0, color="#e8ebe8", zorder=0)
    right.axhline(0, color=MUTE, lw=1.0)
    right.axvline(10, color=MUTE, lw=0.9, ls=(0, (3, 3)))
    for c, color, pale in [(350, GOLD, "#f5cb9b"), (70, BLUE, "#a6d4e2")]:
        rates = [F(i, 1000) for i in range(151)]
        x = 100 * np.array(list(map(float, rates)))
        lo, hi = 1000 * np.array([bounds.clearance(c, r) for r in rates], float).T
        right.fill_between(x, lo, hi, color=pale, alpha=0.83)
        for y in (lo, hi):
            right.plot(x, y, color=color, lw=1.65)
    right.text(1.65, 4.95, "c = 70", size=11.4, weight="bold", color=BLUE)
    right.text(11.25, 3.52, "c = 350", size=11.4, weight="bold", color=GOLD)
    right.text(
        0.42,
        -1.27,
        tr("Overlapping readouts", "候选读数区间相交"),
        size=10.6,
        color=MUTE,
    )
    right.set_xlabel(
        tr("Relative contrast uncertainty  ±r", "反差的相对不确定度  ±r"),
        size=11.3,
        color=MUTE,
        labelpad=9,
    )
    label(
        0.055,
        0.094,
        tr(
            "At ±10% uncertainty, the worst-case gap exceeds 0.00220 at 350 and falls below 0.00122 at 70.",
            "反差允许偏差 ±10% 时，标称 350 的最坏间距大于 0.00220，标称 70 时则小于 0.00122。",
        ),
        12.6,
        INK,
        "bold",
    )
    label(
        0.055,
        0.047,
        tr(
            "The high-phase conductivity is known. A negative signed gap means that a single noiseless reading can match either sample.",
            "假设高相电导率已知。有符号读数差为负时，即使读数完全准确，也可能同时符合两件样品。",
        ),
        11,
        MUTE,
    )
    fig.savefig(path, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--zh", type=Path, help="Write a Chinese version to the specified PNG instead."
    )
    args = ap.parse_args()
    render(args.zh or Path(__file__).with_name("peak.png"), args.zh is not None)
