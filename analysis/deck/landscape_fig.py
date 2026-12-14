"""Slide 1 figure: the 10 km x 10 km landscape, occupied patches, release patches.

python3 landscape_fig.py LAND_DIR OUT.png
LAND_DIR holds loc_ind_file.txt, habitat.txt and release_flag.txt from one model run.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Rectangle, FancyArrowPatch, ConnectionPatch

land, out = sys.argv[1], sys.argv[2]
N = 101
xy = np.loadtxt(f"{land}/loc_ind_file.txt", dtype=int)[:, :2]
hab = np.loadtxt(f"{land}/habitat.txt", dtype=int)        # 0 empty, 1 low, 2 high
rel = np.loadtxt(f"{land}/release_flag.txt", dtype=int)

grid = np.zeros((N, N), dtype=int)
grid[xy[:, 1], xy[:, 0]] = hab
rx, ry = xy[rel == 1, 0], xy[rel == 1, 1]
rocc = hab[rel == 1] > 0

EMPTY, LOW, HIGH = "#EEF2F3", "#9FCB98", "#2E7D5B"
REL, INK, MUTED = "#E07B24", "#0B3C49", "#5B6F75"
cmap = ListedColormap([EMPTY, LOW, HIGH])
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11})

fig, axes = plt.subplots(1, 3, figsize=(12.3, 4.3), dpi=250)
fig.subplots_adjust(left=0.01, right=0.99, top=0.99, bottom=0.13, wspace=0.08)
ext = (-0.5, N - 0.5, -0.5, N - 0.5)


def frame(ax):
    ax.set_xlim(-0.5, N - 0.5)
    ax.set_ylim(-0.5, N - 0.5)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_color(INK)
        s.set_linewidth(1.2)


def scale_bar(ax):
    # 10 patches = 1 km
    y = -5.5
    ax.plot([0, 20], [y, y], color=INK, lw=2.5, clip_on=False, solid_capstyle="butt")
    ax.text(10, y - 2.2, "2 km", ha="center", va="top", color=INK, fontsize=10, clip_on=False)


# Panel 1: the empty grid, with a zoom onto one patch and its 8 neighbours.
ax = axes[0]
ax.imshow(np.zeros((N, N)), cmap=ListedColormap([EMPTY]), origin="lower", extent=ext)
for k in range(0, N + 1, 10):
    ax.axvline(k - 0.5, color="#C9D3D6", lw=0.6)
    ax.axhline(k - 0.5, color="#C9D3D6", lw=0.6)
frame(ax)
scale_bar(ax)
ax.add_patch(Rectangle((66.5, 66.5), 5, 5, fill=False, ec=REL, lw=1.6))
ins = ax.inset_axes([0.12, 0.12, 0.46, 0.46])
ins.set_xlim(-0.5, 4.5)
ins.set_ylim(-0.5, 4.5)
ins.set_aspect("equal")
ins.set_xticks([])
ins.set_yticks([])
for s in ins.spines.values():
    s.set_color(REL)
    s.set_linewidth(1.6)
for i in range(5):
    for j in range(5):
        nb = abs(i - 2) <= 1 and abs(j - 2) <= 1
        fc = INK if (i, j) == (2, 2) else ("#CFE3E8" if nb else "white")
        ins.add_patch(Rectangle((i - 0.5, j - 0.5), 1, 1, fc=fc, ec="#9AAAB0", lw=0.8))
for di in (-1, 0, 1):
    for dj in (-1, 0, 1):
        if di or dj:
            ins.add_patch(FancyArrowPatch((2 + 0.45 * di, 2 + 0.45 * dj), (2 + 0.95 * di, 2 + 0.95 * dj),
                                          arrowstyle="-|>", mutation_scale=10, color=INK, lw=1.4))
ax.add_artist(ConnectionPatch((66.5, 66.5), (1, 1), "data", "axes fraction",
                              axesA=ax, axesB=ins, color=REL, lw=1, ls=":"))

# Panel 2: occupied patches.
ax = axes[1]
ax.imshow(grid, cmap=cmap, origin="lower", extent=ext, interpolation="nearest", vmin=0, vmax=2)
frame(ax)
scale_bar(ax)

# Panel 3: occupied patches faded, release patches on top.
ax = axes[2]
ax.imshow(grid, cmap=cmap, origin="lower", extent=ext, interpolation="nearest", vmin=0, vmax=2,
          alpha=0.55)
ax.scatter(rx[~rocc], ry[~rocc], s=16, marker="o", facecolor="white", edgecolor=REL, lw=1.3)
ax.scatter(rx[rocc], ry[rocc], s=16, marker="o", facecolor=REL, edgecolor=REL, lw=1.3)
frame(ax)
scale_bar(ax)

fig.savefig(out, facecolor="white")
print("occupied", int((hab > 0).sum()), "high", int((hab == 2).sum()), "release", len(rx),
      "release occupied", int(rocc.sum()))
