"""Cross-section figures (shape + parameters) for the eight Word files."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figs")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Serif", "mathtext.fontset": "dejavuserif", "font.size": 12})

COL = {"wall": "#1f2a44", "base": "#1f2a44", "foot": "#2f6db5", "stiffener": "#c4572a"}


def dim(ax, p, q, label, off=(0, 0), side=1, txt_off=None, fs=13):
    """Dimension line between p and q, shifted by off, with extension lines."""
    p2 = (p[0] + off[0], p[1] + off[1]); q2 = (q[0] + off[0], q[1] + off[1])
    for a, b in ((p, p2), (q, q2)):
        if off != (0, 0):
            ax.plot([a[0], b[0]], [a[1], b[1]], color="#8a8f99", lw=0.7, zorder=1)
    ax.add_patch(FancyArrowPatch(p2, q2, arrowstyle="<|-|>", mutation_scale=11,
                                 color="#444b57", lw=0.9, zorder=2))
    mx, my = (p2[0] + q2[0]) / 2, (p2[1] + q2[1]) / 2
    if txt_off is None:
        txt_off = (0, 2.2 * side) if abs(q2[1] - p2[1]) < 1e-9 else (2.6 * side, 0)
    ax.text(mx + txt_off[0], my + txt_off[1], label, ha="center", va="center", fontsize=fs,
            bbox=dict(fc="white", ec="none", pad=0.6), zorder=3)


def walls_plot(ax, walls, lw=4.0):
    for (x0, y0, x1, y1, part) in walls:
        ax.plot([x0, x1], [y0, y1], color=COL.get(part, COL["wall"]), lw=lw,
                solid_capstyle="butt", zorder=4)


def axes_icon(ax, x, y, s):
    ax.add_patch(FancyArrowPatch((x, y), (x + s, y), arrowstyle="-|>", mutation_scale=10, color="k", lw=0.9))
    ax.add_patch(FancyArrowPatch((x, y), (x, y + s), arrowstyle="-|>", mutation_scale=10, color="k", lw=0.9))
    ax.text(x + s * 1.15, y, "X", va="center", fontsize=10)
    ax.text(x, y + s * 1.15, "Y", ha="center", fontsize=10)
    ax.plot([x], [y], "o", ms=5, mfc="white", mec="k", zorder=5)
    ax.plot([x], [y], ".", ms=2.5, color="k", zorder=6)
    ax.text(x - s * 0.25, y - s * 0.35, "Z (length L)", fontsize=9, ha="left", va="top")


def finish(ax, name, legend=None):
    ax.set_aspect("equal"); ax.axis("off")
    if legend:
        for k, (lab, c) in enumerate(legend):
            ax.plot([], [], color=c, lw=4, label=lab)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=1, frameon=False, fontsize=10)
    fig = ax.figure
    fig.savefig(os.path.join(OUT, name + ".png"), dpi=320, bbox_inches="tight")
    plt.close(fig)


def new(w=5.2, h=4.6):
    fig, ax = plt.subplots(figsize=(w, h))
    return ax


h, b = 50.0, 20.0
# C
ax = new(); W = [(b, h/2, 0, h/2, "wall"), (0, h/2, 0, -h/2, "wall"), (0, -h/2, b, -h/2, "wall")]
walls_plot(ax, W); dim(ax, (0, -h/2), (0, h/2), "$h$", off=(-6, 0), side=-1)
dim(ax, (0, h/2), (b, h/2), "$b$", off=(0, 5)); dim(ax, (0, -h/2), (b, -h/2), "$b$", off=(0, -5), side=-1)
ax.text(b * 0.55, 0, "$t$ (all walls)", fontsize=11, ha="center", color="#444b57")
axes_icon(ax, b * 0.55, -h * 0.25, 7); finish(ax, "C")
# T
ax = new(); W = [(-b/2, h/2, b/2, h/2, "wall"), (0, h/2, 0, -h/2, "wall")]
walls_plot(ax, W); dim(ax, (-b/2, h/2), (b/2, h/2), "$b$", off=(0, 5))
dim(ax, (0, -h/2), (0, h/2), "$h$", off=(-14, 0), side=-1)
ax.text(9, 0, "$t$ (all walls)", fontsize=11, ha="left", color="#444b57")
axes_icon(ax, 8, -h * 0.3, 7); finish(ax, "T")
# I
ax = new(); W = [(-b/2, h/2, b/2, h/2, "wall"), (0, h/2, 0, -h/2, "wall"), (-b/2, -h/2, b/2, -h/2, "wall")]
walls_plot(ax, W); dim(ax, (-b/2, h/2), (b/2, h/2), "$b$", off=(0, 5)); dim(ax, (-b/2, -h/2), (b/2, -h/2), "$b$", off=(0, -5), side=-1)
dim(ax, (-b/2, -h/2), (-b/2, h/2), "$h$", off=(-6, 0), side=-1)
ax.text(2.5, 6, "$t$ (all walls)", fontsize=11, ha="left", color="#444b57")
axes_icon(ax, 3, -h * 0.3, 7); finish(ax, "I")
# Z
ax = new(); W = [(0, h/2, b, h/2, "wall"), (0, h/2, 0, -h/2, "wall"), (0, -h/2, -b, -h/2, "wall")]
walls_plot(ax, W); dim(ax, (0, h/2), (b, h/2), "$b$", off=(0, 5)); dim(ax, (-b, -h/2), (0, -h/2), "$b$", off=(0, -5), side=-1)
dim(ax, (0, -h/2), (0, h/2), "$h$", off=(-8, 0), side=-1)
ax.text(2.5, 8, "$t$ (all walls)", fontsize=11, ha="left", color="#444b57")
axes_icon(ax, 4, -h * 0.25, 7); finish(ax, "Z")
# RHS
ax = new(); H, B = 50.0, 20.0
W = [(-B/2, H/2, B/2, H/2, "wall"), (B/2, H/2, B/2, -H/2, "wall"), (B/2, -H/2, -B/2, -H/2, "wall"), (-B/2, -H/2, -B/2, H/2, "wall")]
walls_plot(ax, W); dim(ax, (-B/2, H/2), (B/2, H/2), "$B$", off=(0, 5)); dim(ax, (-B/2, -H/2), (-B/2, H/2), "$H$", off=(-6, 0), side=-1)
ax.text(0, 6, "$t$ (all walls)", fontsize=11, ha="center", color="#444b57")
axes_icon(ax, -4, -H * 0.3, 7); finish(ax, "RHS")
# L
ax = new(); a, bb = 20.0, 50.0
W = [(a, 0, 0, 0, "wall"), (0, 0, 0, bb, "wall")]
walls_plot(ax, W); dim(ax, (0, 0), (a, 0), "$a$", off=(0, -6), side=-1); dim(ax, (0, 0), (0, bb), "$b$", off=(-6, 0), side=-1)
ax.text(4, bb * 0.55, "$t$ (both legs)", fontsize=11, ha="left", color="#444b57")
axes_icon(ax, 4, 9, 7); finish(ax, "L")
# hats
A, Hh, a1, a2 = 50.0, 100.0, 20.0, 30.0
LEG = [("base plate ($t_b$)", COL["base"]), ("foot = base + flange ($t_b+t_s$)", COL["foot"]), ("hat stiffener ($t_s$)", COL["stiffener"])]


def hat(cx):
    return [(cx - a2/2, 0, cx + a2/2, 0, "base"), (cx - a2/2, 0, cx - a1/2, Hh, "stiffener"),
            (cx - a1/2, Hh, cx + a1/2, Hh, "stiffener"), (cx + a1/2, Hh, cx + a2/2, 0, "stiffener")]


ax = new(5.6, 6.2)
W = hat(0) + [(-A/2, 0, -a2/2, 0, "foot"), (a2/2, 0, A/2, 0, "foot")]
walls_plot(ax, W)
dim(ax, (-a2/2, 0), (a2/2, 0), "$a_2$", off=(0, -5), side=-1, txt_off=(0, -3.0))
dim(ax, (-A/2, 0), (A/2, 0), "$a$", off=(0, -13), side=-1, txt_off=(0, -3.0))
dim(ax, (-a1/2, Hh), (a1/2, Hh), "$a_1$", off=(0, 6))
dim(ax, (A/2, 0), (A/2, Hh), "$b$", off=(6, 0))
axes_icon(ax, -4, 12, 8); finish(ax, "HAT", LEG)

ax = new(7.6, 6.2)
W = hat(-A/2) + hat(A/2) + [(-A, 0, -A/2 - a2/2, 0, "foot"), (-A/2 + a2/2, 0, A/2 - a2/2, 0, "foot"), (A/2 + a2/2, 0, A, 0, "foot")]
walls_plot(ax, W)
dim(ax, (A/2 - a2/2, 0), (A/2 + a2/2, 0), "$a_2$", off=(0, -5), side=-1, txt_off=(0, -3.0))
dim(ax, (-A, 0), (0, 0), "$a$", off=(0, -13), side=-1, txt_off=(0, -3.0))
dim(ax, (-A, 0), (A, 0), "$2a$", off=(0, -21), side=-1, txt_off=(0, -3.0))
dim(ax, (-A/2 - a1/2, Hh), (-A/2 + a1/2, Hh), "$a_1$", off=(0, 6))
dim(ax, (A, 0), (A, Hh), "$b$", off=(6, 0))
axes_icon(ax, -66, 40, 8); finish(ax, "DHAT", LEG)
print(sorted(os.listdir(OUT)))
