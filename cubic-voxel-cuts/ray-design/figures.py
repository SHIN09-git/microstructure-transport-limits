"""Draw three Chinese-language plates directly from the verified masks and bounds."""

from argparse import ArgumentParser
from fractions import Fraction as F
from math import log10, sqrt
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.font_manager as fm
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.collections import PolyCollection
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from atlas import chord, families, projection
from four_paths import ACTIVE, components, high
from quartet_ray import RAY as QR
from readout import COMPACT, SINGLE, SURFACE, fixed, surface
from tetra_ray import RAY as WR

INK = "#132c40"
MUTE = "#486175"
DULL = "#7b909d"
BLUE = "#176d86"
CORAL = "#c44724"
GOLD = "#d99122"
PURPLE = "#595898"
GREY = "#95aabc"
WHITE = "#ffffff"
PAPER = "#fbfcfa"
LINE = "#c8d4d9"
PALE = "#e6eef0"
REV = ["#15728c", "#c7522c"]
RANKS = [BLUE, "#638653", PURPLE, CORAL]
HERE = Path(__file__).resolve().parent


def fonts():
    available = {f.name for f in fm.fontManager.ttflist}
    names = [
        "Noto Sans SC",
        "Source Han Sans SC",
        "Microsoft YaHei",
        "Noto Sans CJK SC",
        "PingFang SC",
        "WenQuanYi Zen Hei",
    ]
    selected = next((n for n in names if n in available), None)
    if selected is None:
        raise RuntimeError("Install a Chinese font listed in figures.py")
    plt.rcParams.update(
        {
            "font.family": [selected, "DejaVu Sans"],
            "axes.unicode_minus": False,
            "mathtext.fontset": "dejavusans",
            "axes.edgecolor": LINE,
        }
    )


class Paper:
    def __init__(self, height, no, title, subtitle):
        self.w = 1440
        self.h = height
        self.fig = plt.figure(
            figsize=(self.w / 100, self.h / 100), dpi=150, facecolor=PAPER
        )
        self.label(46, 34, "微结构与输运    /    三维二相体素", 16, BLUE, True)
        self.label(1394, 34, f"图  {no:02d}     /     03", 16, MUTE, True, "right")
        self.rule(46, 56, 1394, 56, INK, 1)
        self.label(46, 97, title, 37, INK, True)
        self.label(46, 141, subtitle, 19, MUTE)

    def label(self, x, y, txt, size=18, color=INK, bold=False, align="left", **kw):
        return self.fig.text(
            x / self.w,
            1 - y / self.h,
            txt,
            ha=align,
            va="center",
            fontsize=size * 0.72,
            color=color,
            fontweight="bold" if bold else "normal",
            **kw,
        )

    def rule(self, x, y, u, v, c=LINE, lw=0.9, style="solid"):
        self.fig.add_artist(
            Line2D(
                [x / self.w, u / self.w],
                [1 - y / self.h, 1 - v / self.h],
                transform=self.fig.transFigure,
                color=c,
                linewidth=lw,
                linestyle=style,
            )
        )

    def box(self, x, y, w, h, c):
        self.fig.add_artist(
            Rectangle(
                (x / self.w, 1 - (y + h) / self.h),
                w / self.w,
                h / self.h,
                facecolor=c,
                edgecolor="none",
                transform=self.fig.transFigure,
                zorder=0,
            )
        )

    def axis(self, x, y, w, h):
        a = self.fig.add_axes(
            (x / self.w, 1 - (y + h) / self.h, w / self.w, h / self.h)
        )
        a.set_facecolor("none")
        return a

    def close(self, folder, name, foot):
        self.rule(46, self.h - 55, 1394, self.h - 55)
        self.label(46, self.h - 29, foot, 15, MUTE)
        self.fig.savefig(
            folder / name,
            dpi=150,
            metadata={"Software": "Microstructure transport study"},
        )
        plt.close(self.fig)


def shade(c, a):
    return (
        tuple(1 - (1 - x) * a for x in to_rgb(c))
        if a < 1
        else tuple(x / a for x in to_rgb(c))
    )


def voxels(ax, mask, color):
    """Orthographic visible faces. The viewing direction is in the positive octant."""

    def xy(p):
        x, y, z = p
        return np.array([0.866 * (x - y), 0.965 * z - 0.425 * (x + y)])

    planes = []
    styles = []
    for p in sorted(mask, key=lambda t: (sum(t), t)):
        for k in range(3):
            q = list(p)
            q[k] += 1
            if tuple(q) in mask:
                continue
            i, j = (k + 1) % 3, (k + 2) % 3
            a = np.array(q)
            b = np.eye(3, dtype=int)
            planes.append([xy(t) for t in (a, a + b[i], a + b[i] + b[j], a + b[j])])
            styles.append(shade(color(p), (1.20, 1.02, 0.69)[k]))
    ax.add_collection(
        PolyCollection(
            planes,
            facecolors=styles,
            edgecolors="#f8fbfc",
            linewidths=0.32,
            antialiaseds=True,
        )
    )
    ax.set(xlim=(-11, 11), ylim=(-10.6, 11.95), aspect="equal")
    ax.axis("off")


def map_grid(ax, mask, plane=0, color=BLUE, mark=None):
    a = np.zeros((12, 12), int)
    for p in mask:
        if p[0] == plane:
            a[p[2], p[1]] = 1
    ax.imshow(
        a,
        origin="lower",
        cmap=matplotlib.colors.ListedColormap(["#edf1f1", color]),
        vmin=0,
        vmax=1,
        interpolation="nearest",
    )
    ax.set_xticks(np.arange(-0.5, 12), minor=True)
    ax.set_yticks(np.arange(-0.5, 12), minor=True)
    ax.grid(which="minor", color=PAPER, lw=0.55)
    ax.set_xticks([0, 3, 11])
    ax.set_yticks([0, 4, 11])
    ax.tick_params(which="both", labelsize=9, length=0, pad=4, colors=MUTE)
    if mark:
        _, u, v = mark
        ax.add_patch(
            Rectangle(
                (u - 0.46, v - 0.46), 0.92, 0.92, fc="none", ec=INK, lw=2, zorder=4
            )
        )
        ax.scatter(
            [u],
            [v],
            marker="o",
            facecolors="#ffcd46",
            edgecolors=INK,
            s=32,
            zorder=5,
            linewidths=0.55,
        )


def graph_space(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=0, labelsize=11, labelcolor=MUTE, pad=6)
    ax.grid(which="major", axis="y", color=LINE, linewidth=0.55, zorder=0)
    ax.set_axisbelow(True)


def w73(folder):
    a, b = map(high, families()["W73"])
    assert len(a & b) == 720 and len(a - b) == len(b - a) == 144
    for d in [(0, 0, 1), (1, 1, 1)]:
        assert projection(a, d) == projection(b, d)
    assert SINGLE in a - b
    p = Paper(
        1010,
        1,
        "改变两相反差，哪件材料更导电也会变",
        "W73 两件样品的 13 幅投影、全部周期三点统计、256 种 2 × 2 × 2 小块频数和两相共面分量大小分布均相同。",
    )
    for i, (h, x, c) in enumerate(((a, 46, REV[0]), (b, 490, REV[1]))):
        p.label(x, 193, "W73  /  秩 " + str(3 * i), 23, c, True)
        p.label(x, 224, ("没有非零周期绕行", "沿 x、y、z 三轴贯通")[i], 17, MUTE)
        voxels(
            p.axis(x + 3, 235, 383, 373),
            h,
            lambda q, tone=c: GREY if q in a & b else tone,
        )
    p.rule(896, 179, 896, 654)
    p.label(934, 194, "只需辨认一个指定体素", 23, INK, True)
    p.label(934, 226, "切片 x = 0，横轴 y，纵轴 z。坐标从 0 开始。", 16, MUTE)
    for i, (h, x, c) in enumerate(((a, 958, REV[0]), (b, 1195, REV[1]))):
        map_grid(p.axis(x, 254, 183, 183), h, 0, c, SINGLE)
        p.label(
            x + 91.5,
            486,
            "(0, 3, 4)    " + ("高相" if i == 0 else "低相"),
            17,
            c,
            True,
            "center",
        )
    p.rule(935, 511, 1390, 511)
    p.label(934, 541, "同一条射线的高相弦长", 19, INK, True)
    p.label(934, 571, "从 (0, 1, 0) 到 (12, 5, 4)     ·     单位为体素边长", 15, MUTE)
    for i, mask in enumerate((a, b)):
        v = sum(t - s for s, t, q in chord(WR) if q in mask)
        assert v == (8, 1)[i]
        v = float(v) * sqrt(11) / 3
        y = 605 + 32 * i
        p.label(934, y, "秩 " + str(3 * i), 16, REV[i], True)
        p.box(996, y - 7, 310, 14, PALE)
        p.box(996, y - 7, 310 * v / 9, 14, REV[i])
        p.label(1384, y, f"{v:.4f}", 17, INK, True, "right")
    for x, c, s in [
        (50, GREY, "共同高相  720 格"),
        (293, REV[0], "仅秩 0 为高相  144 格"),
        (589, REV[1], "仅秩 3 为高相  144 格"),
    ]:
        p.box(x, 627, 15, 15, c)
        p.label(x + 24, 635, s, 16, MUTE)
    p.rule(46, 680, 1394, 680, INK)
    p.label(46, 716, "两个可严格判序的反差区间", 24, INK, True)
    p.label(
        1393,
        716,
        "高相电导率为 1，低相为 1/ρ。两件使用相同的 ρ。",
        16,
        MUTE,
        False,
        "right",
    )
    p.label(
        46,
        754,
        "两件的有效电导张量都是标量乘单位阵。中间区间至少有一个交点，曲线和根的位置尚未确定。",
        17,
        MUTE,
    )

    def xx(v):
        return 55 + (log10(v - 1) + 2) * 1330 / 10

    one, two = xx(1.2), xx(3600)
    p.box(55, 791, one - 55, 70, REV[0])
    p.box(one, 791, two - one, 70, "#e1e8ea")
    p.box(two, 791, 1385 - two, 70, REV[1])
    p.label((one + 55) / 2, 826, r"$K_0>K_3$", 24, WHITE, True, "center")
    p.label(
        (two + one) / 2,
        826,
        "至少一次  $K_0=K_3$    ·    交点数未定",
        21,
        MUTE,
        True,
        "center",
    )
    p.label((two + 1385) / 2, 826, r"$K_3-K_0>0.0003$", 23, WHITE, True, "center")
    for x, s in [(55, "1.01"), (one, "1.2"), (two, "3,600"), (1385, r"$10^8$")]:
        p.rule(x, 862, x, 872, MUTE)
        p.label(x, 891, s, 17, INK, True, "center")
    p.label(
        720,
        926,
        "两相反差 ρ     /     按 ρ − 1 的对数排布，两端结论分别延伸到 1 < ρ ≤ 1.2 和 ρ ≥ 3,600。",
        16,
        MUTE,
        False,
        "center",
    )
    p.close(
        folder,
        "w73.png",
        "周期连续介质的理论界。秩表示低相电导率趋零时的输运秩。上图只绘高相外露面，射线在有限样品中积分。",
    )


def readout(folder):
    a, b = map(high, families()["W73"])
    p = Paper(
        1135,
        2,
        "能消除输运歧义的 288 个位置",
        "给定 13 幅有限投影和完整周期三点表。对任意尚不能靠平移重合的两件样品，差异恰好落在这些位置。",
    )
    p.label(46, 188, "沿 x 轴逐层查看", 22, INK, True)
    p.label(257, 188, "每层 12 × 12 格。y 向右，z 向上。", 16, MUTE)
    for x, c, s in [
        (666, BLUE, "正差"),
        (763, CORAL, "负差"),
        (856, "#dce4e6", "相同"),
    ]:
        p.box(x, 180, 16, 16, c)
        p.label(x + 25, 188, s, 16, MUTE)
    p.label(966, 188, "○  四格方案     □  外表层五格方案", 17, INK, True)
    cmap = matplotlib.colors.ListedColormap(["#e5ebed", BLUE, CORAL])
    count = 0
    for i in range(12):
        x, y = 51 + 228 * (i % 6), 245 + 226 * (i // 6)
        field = np.zeros((12, 12), int)
        for j, k in np.ndindex(12, 12):
            q = (i, j, k)
            field[k, j] = 1 if q in a - b else 2 if q in b - a else 0
        n = int(np.count_nonzero(field))
        count += n
        ax = p.axis(x, y, 181, 181)
        ax.imshow(
            field, vmin=0, vmax=2, origin="lower", cmap=cmap, interpolation="nearest"
        )
        ax.set_xticks(np.arange(-0.5, 12), minor=True)
        ax.set_yticks(np.arange(-0.5, 12), minor=True)
        ax.grid(which="minor", color=PAPER, lw=0.6)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.tick_params(which="both", length=0)
        for group, marker in [(COMPACT, "o"), (SURFACE, "s")]:
            for u, j, k in group:
                if u == i:
                    ax.scatter(
                        [j],
                        [k],
                        marker=marker,
                        s=55,
                        edgecolors=INK,
                        facecolors="#ffcd46",
                        linewidths=1.28,
                        zorder=3,
                    )
        p.label(x, 224 + 226 * (i // 6), f"x = {i}", 17, INK, True)
        p.label(x + 181, 224 + 226 * (i // 6), f"{n} 格", 15, MUTE, False, "right")
    assert count == 288
    p.rule(46, 680, 1394, 680)
    p.label(46, 717, "只求周期性质", 21, INK, True)
    p.label(46, 753, "任选一个蓝格或橙格即可，例如 (0, 3, 4)。", 17, MUTE)
    p.label(46, 810, "还要恢复配准位置", 21, INK, True)
    p.label(46, 848, "无误差时，事先固定的四个圆点已足够。", 17, MUTE)
    p.label(46, 879, "若只能读表层，改用五个方点。", 17, MUTE)
    p.label(46, 936, "容许一处读错", 21, INK, True)
    p.label(46, 974, "预先固定时全盒最少读 11 格，表层需 15 格。", 17, MUTE)
    p.label(46, 1005, "先得到候选再选读数位置，最坏只需 5 格。", 17, MUTE)
    p.label(656, 717, "允许读错更多格时的最少读数", 21, INK, True)
    ax = p.axis(702, 773, 655, 215)
    graph_space(ax)
    e = np.arange(18)
    d = 2 * e + 1
    for t, y, c in [
        ("只读表层", [len(surface(int(j))) for j in e], CORAL),
        ("全盒固定", [len(fixed(int(j))) for j in e], BLUE),
        ("先看候选", (3 * d + 1) // 2, PURPLE),
    ]:
        ax.plot(e, y, marker="o", ms=4, lw=1.8, label=t, color=c)
    ax.set_yticks([0, 60, 120, 180])
    ax.set_xticks([0, 1, 3, 5, 7, 9, 11, 13, 15, 17])
    ax.set_xlim(-0.1, 17.25)
    ax.set_ylim(-5, 190)
    ax.legend(loc="upper left", frameon=False, fontsize=10)
    p.label(1033, 1044, "最多读错的格数（无漏读）", 16, MUTE, False, "center")
    p.close(
        folder,
        "probes.png",
        "标记符号表示整套恢复方案的测点，可落在两件 W73 恰好相同的位置。只允许额外读出的相标签出错，原始数据须精确。",
    )


def quartet(folder):
    masks = [high(a) for a in families()["R"]]
    p = Paper(
        970,
        3,
        "同一组投影和两点统计，四种贯通状态",
        "四件都含 448 个高相体素，体积分数为 7/27。颜色标出高相最大的共面分量，浅灰色为其余高相。",
    )
    for i, h in enumerate(masks):
        x = 46 + 344 * i
        groups = components(h)
        big = groups[0][0]
        label = "、".join("xyz"[k] for k in ACTIVE[i]) or "无"
        p.label(x, 197, "R" + str(i), 27, RANKS[i], True)
        p.label(x + 63, 198, "贯通轴    " + label, 18, INK, True)
        voxels(
            p.axis(x, 219, 310, 298),
            h,
            lambda v, m=big, c=RANKS[i]: c if v in m else "#c1ccd2",
        )
        p.label(
            x + 153,
            544,
            f"{len(groups)} 个分量     /     最大 {len(big)} 格",
            17,
            MUTE,
            False,
            "center",
        )
    p.rule(46, 579, 1394, 579, INK)
    p.label(46, 616, "一条直线将四个读数等距分开", 23, INK, True)
    p.label(1393, 616, r"$y=(9x+100)/28,\quad z=(9x+128)/28$", 20, MUTE, False, "right")
    p.label(46, 655, "沿线穿过高相的区段", 17, MUTE, True)
    p.label(880, 655, "高相总弦长（体素边长）", 17, MUTE, True)
    spacing = 2 * sqrt(946) / 21
    for j, i in enumerate((1, 3, 0, 2)):
        y = 702 + j * 51
        p.label(46, y, "R" + str(i), 20, RANKS[i], True)
        p.box(122, y - 10, 680, 20, PALE)
        length = F(0)
        for l, r, q in chord(QR):
            if q in masks[i]:
                length += r - l
                p.box(
                    122 + float(l) * 680 / 12,
                    y - 10,
                    float(r - l) * 680 / 12,
                    20,
                    RANKS[i],
                )
        assert length == F(8 * j, 3)
        p.box(880, y - 10, 384, 20, PALE)
        if j:
            p.box(880, y - 10, 128 * j, 20, RANKS[i])
        else:
            p.rule(880, y - 11, 880, y + 11, RANKS[i], 2)
        p.label(1391, y, f"{j * spacing:.4f}", 19, INK, True, "right")
    for k in range(5):
        x = 122 + k * 170
        p.rule(x, 678, x, 878, "#b3c2c6", 0.65, "dotted")
        p.label(x, 891, "x = 0" if not k else str(3 * k), 15, MUTE, False, "center")
    p.label(880, 891, r"最小间距  $D=2\sqrt{946}/21\ \approx\ 2.92925$", 17, MUTE)
    p.close(
        folder,
        "quartet.png",
        "贯通按高相共面路径在周期延拓中的绕数计算。弦长取有限样品中的长度之和。该直线的最优性只针对图中四个已知候选。",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("keep assertions enabled")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=HERE)
    folder = parser.parse_args().out
    folder.mkdir(exist_ok=True, parents=True)
    fonts()
    w73(folder)
    readout(folder)
    quartet(folder)
