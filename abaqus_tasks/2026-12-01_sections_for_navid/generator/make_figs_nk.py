"""Cross-section sketches in the style of Navid's omega Word file:
black section lines, cyan extension lines, orange double arrows, orange labels."""
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figs_nk")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"mathtext.fontset": "cm", "font.family": "serif"})
BLACK, CYAN, ORANGE, LABEL = "#000000", "#4BACC6", "#F79646", "#E36C0A"
LW = 2.6


def ext(ax, p, q):
    ax.plot([p[0], q[0]], [p[1], q[1]], color=CYAN, lw=0.9, zorder=1)


def arrow(ax, p, q, label, lab_xy):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="<|-|>", mutation_scale=12, color=ORANGE, lw=1.3, zorder=3))
    ax.text(lab_xy[0], lab_xy[1], label, color=LABEL, fontsize=17, ha="center", va="center", zorder=4)


def hdim(ax, x0, x1, y_obj0, y_obj1, y, label, below=False):
    """Horizontal dimension at height y between x0 and x1 (extension lines from the object)."""
    ext(ax, (x0, y_obj0), (x0, y + (-2 if below else 2)))
    ext(ax, (x1, y_obj1), (x1, y + (-2 if below else 2)))
    arrow(ax, (x0, y), (x1, y), label, ((x0 + x1) / 2, y + (-3.2 if below else 3.2)))


def vdim(ax, y0, y1, x_obj0, x_obj1, x, label, left=True):
    ext(ax, (x_obj0, y0), (x + (-2 if left else 2), y0))
    ext(ax, (x_obj1, y1), (x + (-2 if left else 2), y1))
    arrow(ax, (x, y0), (x, y1), label, (x + (-3.6 if left else 3.6), (y0 + y1) / 2))


def lines(ax, pts_list, lw=LW):
    for pts in pts_list:
        xs, ys = zip(*pts)
        ax.plot(xs, ys, color=BLACK, lw=lw, solid_capstyle="butt", solid_joinstyle="miter", zorder=2)


def save(ax, name):
    ax.set_aspect("equal"); ax.axis("off")
    ax.figure.savefig(os.path.join(OUT, name + ".png"), dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(ax.figure)


def new(w=4.2, h=4.6):
    return plt.subplots(figsize=(w, h))[1]


h, b = 50.0, 20.0
ax = new(); lines(ax, [[(b, h/2), (0, h/2), (0, -h/2), (b, -h/2)]])
vdim(ax, -h/2, h/2, 0, 0, -8, r"$h$"); hdim(ax, 0, b, h/2, h/2, h/2 + 7, r"$b$"); hdim(ax, 0, b, -h/2, -h/2, -h/2 - 7, r"$b$", below=True)
save(ax, "C")
ax = new(); lines(ax, [[(-b/2, h/2), (b/2, h/2)], [(0, h/2), (0, -h/2)]])
hdim(ax, -b/2, b/2, h/2, h/2, h/2 + 7, r"$b$"); vdim(ax, -h/2, h/2, 0, -b/2, -b/2 - 8, r"$h$")
save(ax, "T")
ax = new(); lines(ax, [[(-b/2, h/2), (b/2, h/2)], [(0, h/2), (0, -h/2)], [(-b/2, -h/2), (b/2, -h/2)]])
hdim(ax, -b/2, b/2, h/2, h/2, h/2 + 7, r"$b$"); hdim(ax, -b/2, b/2, -h/2, -h/2, -h/2 - 7, r"$b$", below=True)
vdim(ax, -h/2, h/2, -b/2, -b/2, -b/2 - 8, r"$h$")
save(ax, "I")
ax = new(); lines(ax, [[(b, h/2), (0, h/2), (0, -h/2), (-b, -h/2)]])
hdim(ax, 0, b, h/2, h/2, h/2 + 7, r"$b$"); hdim(ax, -b, 0, -h/2, -h/2, -h/2 - 7, r"$b$", below=True)
vdim(ax, -h/2, h/2, 0, 0, b + 8, r"$h$", left=False)
save(ax, "Z")
ax = new(); B, H = 20.0, 50.0; lines(ax, [[(-B/2, H/2), (B/2, H/2), (B/2, -H/2), (-B/2, -H/2), (-B/2, H/2)]])
hdim(ax, -B/2, B/2, H/2, H/2, H/2 + 7, r"$B$"); vdim(ax, -H/2, H/2, -B/2, -B/2, -B/2 - 8, r"$H$")
save(ax, "RHS")
ax = new(); a, bb = 20.0, 50.0; lines(ax, [[(a, 0), (0, 0), (0, bb)]])
hdim(ax, 0, a, 0, 0, -7, r"$a$", below=True); vdim(ax, 0, bb, 0, 0, -8, r"$b$")
save(ax, "L")

# hats: base plate drawn as a thin outlined strip (as the skin in Navid's sketch),
# stiffener as black lines with its flanges just above the base plate
A, Hh, a1, a2, tp = 50.0, 100.0, 20.0, 30.0, 2.2


def hat_lines(cx):
    return [[(cx - A/2, tp), (cx - a2/2, tp), (cx - a1/2, Hh), (cx + a1/2, Hh), (cx + a2/2, tp), (cx + A/2, tp)]]


def base(ax, x0, x1):
    ax.add_patch(Rectangle((x0, -tp/2), x1 - x0, tp, fill=False, ec=BLACK, lw=1.4, zorder=2))


ax = new(4.4, 6.6); base(ax, -A/2, A/2); lines(ax, hat_lines(0))
hdim(ax, -a1/2, a1/2, Hh, Hh, Hh + 8, r"$a_1$")
hdim(ax, -a2/2, a2/2, -tp/2, -tp/2, -9, r"$a_2$", below=True)
hdim(ax, -A/2, A/2, -tp/2, -tp/2, -19, r"$a$", below=True)
vdim(ax, 0, Hh, A/2, a1/2, A/2 + 8, r"$b$", left=False)
save(ax, "HAT")

ax = new(7.2, 6.6); base(ax, -A, A); lines(ax, hat_lines(-A/2) + hat_lines(A/2))
hdim(ax, -A/2 - a1/2, -A/2 + a1/2, Hh, Hh, Hh + 8, r"$a_1$")
hdim(ax, A/2 - a2/2, A/2 + a2/2, -tp/2, -tp/2, -9, r"$a_2$", below=True)
hdim(ax, -A, 0, -tp/2, -tp/2, -19, r"$a$", below=True)
hdim(ax, -A, A, -tp/2, -tp/2, -29, r"$2a$", below=True)
vdim(ax, 0, Hh, A, A/2 + a1/2, A + 8, r"$b$", left=False)
save(ax, "DHAT")
print(sorted(os.listdir(OUT)))
