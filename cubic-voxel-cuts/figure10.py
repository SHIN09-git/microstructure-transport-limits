"""Visualization of exact masks and the added chord (NumPy, Matplotlib)."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap, LinearSegmentedColormap
from matplotlib.patches import Rectangle
from check10 import material

DARK, GOLD, WHITE, BLUE, RED = "#193848", "#edb449", "#fbfaf6", "#15647b", "#b33236"
fig = plt.figure(figsize=(12, 6.6), facecolor=WHITE)
fig.text(.046, .922, "One extra ray distinguishes the two cells", size=23,
         weight="bold", color=DARK)
fig.text(.046, .862, "10 × 10 × 10 voxels   /   43.6% high phase in each cell   /   13 identical projections",
         size=13, color=BLUE)
masks = []
for points in material("iso10"):
    v = np.zeros((10, 10, 10), dtype=int)
    v[tuple(zip(*points))] = 1
    masks.append(v)
assert np.array_equal(masks[0].sum(2), masks[1].sum(2))
heat = LinearSegmentedColormap.from_list("depth", ["#e9f2ef", "#85c3be", "#226576", DARK])
for i, (title, footer) in enumerate([
        ("A    |    Slice at z = 4.5", "High-phase length     2√5"),
        ("B    |    Slice at z = 4.5", "High-phase length     0"),
        ("Shared z projection", "Numbers give high-phase voxel counts")]):
    x0 = .046+.311*i
    ax = fig.add_axes((x0, .245, .282, .282*12/6.6))
    fig.text(x0, .79, title, fontsize=14, weight="bold", color=DARK)
    values = (masks[i][:, :, 4] if i < 2 else masks[0].sum(2)).T
    ax.imshow(values, origin="lower", interpolation="nearest", extent=(0, 10, 0, 10),
              cmap=ListedColormap([DARK, GOLD]) if i < 2 else heat,
              vmin=0 if i < 2 else 2, vmax=1 if i < 2 else 7)
    ax.set_xticks(range(11), minor=True)
    ax.set_yticks(range(11), minor=True)
    ax.grid(which="minor", color=WHITE, linewidth=.6, alpha=.45)
    if i < 2:
        ax.plot([0, 10], [2.5, 7.5], color="white", lw=4.5, zorder=5)
        ax.plot([0, 10], [2.5, 7.5], color=RED, lw=2, zorder=6)
        for ix in range(10):
            row = (ix+5)//2
            if values[row, ix]:
                ax.plot(ix+.5, (ix+.5)/2+2.5, "o", ms=7, mec=RED,
                        mfc="white", mew=1.8, zorder=7)
        assert sum(values[(ix+5)//2, ix] for ix in range(10)) == (4 if i == 0 else 0)
    else:
        for (j, k), c in np.ndenumerate(values):
            ax.text(k+.5, j+.5, str(c), color=WHITE if c >=5 else DARK,
                    fontsize=10.5, ha="center", va="center")
    ax.set_xticks([0, 5, 10])
    ax.set_yticks([0, 5, 10])
    ax.tick_params(which="both", length=0, colors=BLUE, labelsize=9)
    ax.spines[:].set_visible(False)
    fig.text(x0, .162, footer, fontsize=11.9 if i < 2 else 10.9, color=DARK,
             weight="bold" if i < 2 else "normal")
for x0, color, label in [(.046, GOLD, "High phase"), (.201, DARK, "Low phase")]:
    fig.add_artist(Rectangle((x0, .063), .014, .025, transform=fig.transFigure, fc=color))
    fig.text(x0+.021, .064, label, fontsize=11.4, color=DARK)
fig.text(.36, .064, "Red ray     y = x/2 + 2.5", color=RED, fontsize=11.4)
fig.text(.668, .064, "Length unit     one voxel edge", color=BLUE, fontsize=11.4)
fig.savefig(Path(__file__).with_name("one-ray.png"), dpi=144, facecolor=WHITE)
