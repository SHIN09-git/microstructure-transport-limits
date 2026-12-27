"""Plot only the outward-rounded bounds in enclosure10.TABLE, without interpolation."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.ticker import FuncFormatter, FixedLocator, NullLocator
from enclosure10 import TABLE

INK, BLUE, GOLD, WHITE, MUTE = "#193848", "#15647b", "#c67816", "#fbfaf6", "#506a78"
fig = plt.figure(figsize=(12, 6.6), facecolor=WHITE)
fig.text(.064, .913, "Same projections, different conductivity", weight="bold", size=24, color=INK)
fig.text(.064, .856, "Periodic cells A and B    /    436 of 1,000 voxels conduct at 1    /    remaining voxels at 1/c",
         size=13, color=BLUE)
left = fig.add_axes((.078,.245,.306,.43), facecolor=WHITE)
right = fig.add_axes((.515,.245,.426,.43), facecolor=WHITE)
for ax in [left,right]:
    ax.spines[:].set_visible(False)
    ax.grid(axis="y", color="#d2dcda", linewidth=1)
    ax.tick_params(length=0, labelsize=10.7, pad=8, colors=MUTE)
    ax.set_axisbelow(True)
fig.text(.064, .755, "At twofold contrast", size=15.5, color=INK, weight="bold")
fig.text(.455, .755, "Relative advantage of A", size=15.5, color=INK, weight="bold")
fig.text(.064, .708, "Effective conductivity", size=11.5, color=MUTE)
fig.text(.455, .708, r"100 × ($K_A / K_B$ − 1), in percent",
         size=11.5, color=MUTE)


def bar(ax, x, lo, hi, color, width=3):
    ax.plot([x,x],[lo,hi], lw=width, color=color, zorder=3)
    ax.plot([x,x],[lo,hi], marker="_", ms=13, mew=2.2, ls="none", color=color, zorder=4)


_, _, al, au, bl, bu, _ = TABLE[0]
assert al > bu
left.axhspan(bu/1e6, al/1e6, facecolor="#ddecdf", zorder=0)
for pos, low, up, label, color in [(1,al,au,"A",BLUE), (2,bl,bu,"B",GOLD)]:
    bar(left, pos, low/1e6, up/1e6, color, 4.5)
    for y in [low,up]:
        left.text(pos+.085, y/1e6, f"{y/1e6:.6f}", va="center", color=color, size=10.8)
left.set(xlim=(.56,2.7), ylim=(.68778,.68864))
left.set_xticks([1,2], ["Cell A","Cell B"], weight="bold")
left.set_yticks([.6878,.6880,.6882,.6884,.6886])
left.yaxis.set_major_formatter(FuncFormatter(lambda y,_: f"{y:.4f}"))
right.set(xscale="log", yscale="log", xlim=(1.5,1400), ylim=(.008,3000))
for c,m,al,au,bl,bu,ratio in TABLE:
    # Use the sharper certified ratio from the unrounded fields for the lower end.
    lo, hi = 100*(ratio/1e5-1), 100*(au/bl-1)
    assert 0 < lo < hi
    bar(right,c,lo,hi,BLUE)
right.xaxis.set_major_locator(FixedLocator([2,5,10,20,50,100,330,1000]))
right.yaxis.set_major_locator(FixedLocator([.01,.1,1,10,100,1000]))
for axis in [right.xaxis,right.yaxis]:
    axis.set_major_formatter(FuncFormatter(lambda x,_: f"{x:g}"))
    axis.set_minor_locator(NullLocator())
right.set_xlabel("Phase contrast c  ·  logarithmic axes", color=MUTE, size=11, labelpad=10)
fig.text(.064,.087,"Each bar encloses the continuum value. The interval length reflects the precision of the trial fields.",
         color=INK, size=11.8)
fig.text(.064,.042,"No sampling error or fitted curve. A separate bound holds at every contrast c > 1.",
         color=MUTE, size=11.5)
fig.savefig(Path(__file__).with_name("contrast.png"), dpi=148)
