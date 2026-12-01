"""Professional section figures in the style of Navid's file and of the paper figure:
(a) oblique 3D view of the column (light fills, dark edges, length L, axial load),
(b) cross-section with dimensions (black walls, cyan extension lines, orange arrows/labels).
Hats are drawn schematically (not to scale), as Navid's omega sketch."""
import os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Polygon

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figs_pro")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"mathtext.fontset": "cm", "font.family": "serif"})
EDGE, CYAN, ORANGE, LABEL = "#1f2a44", "#4BACC6", "#F79646", "#E36C0A"
FILL = {"wall": "#cfdcee", "base": "#dbe5f2", "foot": "#b9cde9", "stiff": "#f4cfb6"}
SEC = {"wall": "#1f2a44", "base": "#1f2a44", "foot": "#2f6db5", "stiff": "#c4572a"}

ANG = math.radians(32); K = 0.55
C, S = math.cos(ANG) * K, math.sin(ANG) * K


def proj(x, y, z):
    return (x + z * C, y + z * S)


def depth(x, y, z):                       # larger = farther from the viewer
    return -C * x - S * y + z


# ------------------------------------------------------------------ 2D helpers
def ext(ax, p, q, lw=0.8):
    ax.plot([p[0], q[0]], [p[1], q[1]], color=CYAN, lw=lw, zorder=1)


def arrow(ax, p, q, label, lab_xy, fs=15):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="<|-|>", mutation_scale=10, color=ORANGE, lw=1.2, zorder=6))
    ax.text(lab_xy[0], lab_xy[1], label, color=LABEL, fontsize=fs, ha="center", va="center", zorder=7,
            bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.9))


def hdim(ax, x0, x1, ya, yb, y, label, below=False, g=1.6, t=3.0):
    sgn = -1 if below else 1
    ext(ax, (x0, ya), (x0, y + sgn * g)); ext(ax, (x1, yb), (x1, y + sgn * g))
    arrow(ax, (x0, y), (x1, y), label, ((x0 + x1) / 2, y + sgn * t))


def vdim(ax, y0, y1, xa, xb, x, label, left=True, g=1.6, t=3.4):
    sgn = -1 if left else 1
    ext(ax, (xa, y0), (x + sgn * g, y0)); ext(ax, (xb, y1), (x + sgn * g, y1))
    arrow(ax, (x, y0), (x, y1), label, (x + sgn * t, (y0 + y1) / 2))


# ------------------------------------------------------------------ geometry
def walls_of(key):
    """Walls (x0, y0, x1, y1, part) at the mid-lines, schematic proportions."""
    h, b = 50.0, 20.0
    if key == "C":   return [(b, h/2, 0, h/2, "wall"), (0, h/2, 0, -h/2, "wall"), (0, -h/2, b, -h/2, "wall")]
    if key == "T":   return [(-b/2, h/2, b/2, h/2, "wall"), (0, h/2, 0, -h/2, "wall")]
    if key == "I":   return [(-b/2, h/2, b/2, h/2, "wall"), (0, h/2, 0, -h/2, "wall"), (-b/2, -h/2, b/2, -h/2, "wall")]
    if key == "Z":   return [(b, h/2, 0, h/2, "wall"), (0, h/2, 0, -h/2, "wall"), (0, -h/2, -b, -h/2, "wall")]
    if key == "RHS":
        B, H = 20.0, 50.0
        return [(-B/2, H/2, B/2, H/2, "wall"), (B/2, H/2, B/2, -H/2, "wall"), (B/2, -H/2, -B/2, -H/2, "wall"), (-B/2, -H/2, -B/2, H/2, "wall")]
    if key == "L":   return [(20.0, 0, 0, 0, "wall"), (0, 0, 0, 50.0, "wall")]
    A, Hh, a1, a2 = HATDIM
    def hat(cx):
        return [(cx - a2/2, 0, cx - a1/2, Hh, "stiff"), (cx - a1/2, Hh, cx + a1/2, Hh, "stiff"), (cx + a1/2, Hh, cx + a2/2, 0, "stiff"),
                (cx - a2/2, 0, cx + a2/2, 0, "base")]
    if key == "HAT":
        return hat(0) + [(-A/2, 0, -a2/2, 0, "foot"), (a2/2, 0, A/2, 0, "foot")]
    return hat(-A/2) + hat(A/2) + [(-A, 0, -A/2 - a2/2, 0, "foot"), (-A/2 + a2/2, 0, A/2 - a2/2, 0, "foot"), (A/2 + a2/2, 0, A, 0, "foot")]


HATDIM = (64.0, 34.0, 22.0, 40.0)          # schematic: a, b, a1, a2 (not to scale)


# ------------------------------------------------------------------ (a) 3D view
def panel3d(ax, walls, L, key):
    faces = []
    for (x0, y0, x1, y1, part) in walls:
        quad = [(x0, y0, 0), (x1, y1, 0), (x1, y1, L), (x0, y0, L)]
        d = np.mean([depth(*p) for p in quad])
        faces.append((d, quad, part))
    faces.sort(key=lambda f: -f[0])                  # far first
    for d, quad, part in faces:
        pts = [proj(*p) for p in quad]
        (xa, ya, _), (xb, yb, _) = quad[0], quad[1]
        nx, ny = -(yb - ya), (xb - xa); nn = math.hypot(nx, ny) or 1.0
        lit = abs(nx / nn * (-0.45) + ny / nn * 0.89)          # light from the upper left
        base = np.array(matplotlib.colors.to_rgb(FILL[part]))
        fc = base * (0.80 + 0.20 * lit)
        ax.add_patch(Polygon(pts, closed=True, fc=fc, ec=EDGE, lw=0.9, zorder=2, joinstyle="round"))
    # front end outline (z = 0) in bold
    for (x0, y0, x1, y1, part) in walls:
        ax.plot([x0, x1], [y0, y1], color=EDGE, lw=2.0, zorder=5, solid_capstyle="round")
    xs = [w[0] for w in walls] + [w[2] for w in walls]; ys = [w[1] for w in walls] + [w[3] for w in walls]
    span = max(max(xs) - min(xs), max(ys) - min(ys))
    # length L along the lowest outer edge
    i = int(np.argmin([proj(x, y, 0)[1] - 0.2 * proj(x, y, 0)[0] for x, y in zip(xs, ys)]))
    xe, ye = xs[i], ys[i]
    off = 0.10 * span
    p0 = proj(xe + off * 0.6, ye - off, 0); p1 = proj(xe + off * 0.6, ye - off, L)
    ext(ax, proj(xe, ye, 0), p0); ext(ax, proj(xe, ye, L), p1)
    m = ((p0[0] + p1[0]) / 2 + 0.05 * span, (p0[1] + p1[1]) / 2 - 0.07 * span)
    arrow(ax, p0, p1, r"$L$", m)
    ax.text(0.0, 1.0, "(a)", transform=ax.transAxes, fontsize=11, va="top")


# ------------------------------------------------------------------ (b) section
def section_lines(ax, walls, lw=3.0):
    for (x0, y0, x1, y1, part) in walls:
        ax.plot([x0, x1], [y0, y1], color=SEC[part], lw=lw, solid_capstyle="round", zorder=4)


def panel2d(ax, key, walls):
    section_lines(ax, walls)
    h, b = 50.0, 20.0
    if key == "C":
        vdim(ax, -h/2, h/2, 0, 0, -7, r"$h$"); hdim(ax, 0, b, h/2, h/2, h/2 + 6, r"$b$"); hdim(ax, 0, b, -h/2, -h/2, -h/2 - 6, r"$b$", below=True)
    elif key == "T":
        hdim(ax, -b/2, b/2, h/2, h/2, h/2 + 6, r"$b$"); vdim(ax, -h/2, h/2, 0, -b/2, -b/2 - 6, r"$h$")
    elif key == "I":
        hdim(ax, -b/2, b/2, h/2, h/2, h/2 + 6, r"$b$"); hdim(ax, -b/2, b/2, -h/2, -h/2, -h/2 - 6, r"$b$", below=True)
        vdim(ax, -h/2, h/2, -b/2, -b/2, -b/2 - 7, r"$h$")
    elif key == "Z":
        hdim(ax, 0, b, h/2, h/2, h/2 + 6, r"$b$"); hdim(ax, -b, 0, -h/2, -h/2, -h/2 - 6, r"$b$", below=True)
        vdim(ax, -h/2, h/2, 0, 0, b + 7, r"$h$", left=False)
    elif key == "RHS":
        hdim(ax, -10, 10, 25, 25, 31, r"$B$"); vdim(ax, -25, 25, -10, -10, -17, r"$H$")
    elif key == "L":
        hdim(ax, 0, 20, 0, 0, -6, r"$a$", below=True); vdim(ax, 0, 50, 0, 0, -7, r"$b$")
    else:
        A, Hh, a1, a2 = HATDIM
        if key == "HAT":
            hdim(ax, -a1/2, a1/2, Hh, Hh, Hh + 6, r"$a_1$")
            hdim(ax, -a2/2, a2/2, 0, 0, -6, r"$a_2$", below=True)
            hdim(ax, -A/2, A/2, 0, 0, -14, r"$a$", below=True)
            vdim(ax, 0, Hh, A/2, a1/2, A/2 + 6, r"$b$", left=False)
        else:
            hdim(ax, -A/2 - a1/2, -A/2 + a1/2, Hh, Hh, Hh + 6, r"$a_1$")
            hdim(ax, A/2 - a2/2, A/2 + a2/2, 0, 0, -6, r"$a_2$", below=True)
            hdim(ax, -A, 0, 0, 0, -14, r"$a$", below=True)
            hdim(ax, -A, A, 0, 0, -22, r"$2a$", below=True)
            vdim(ax, 0, Hh, A, A/2 + a1/2, A + 6, r"$b$", left=False)
        # thickness call-outs
    ax.text(0.0, 1.0, "(b)", transform=ax.transAxes, fontsize=11, va="top")


def figure(key, w_in):
    walls = walls_of(key)
    xs = [w[0] for w in walls] + [w[2] for w in walls]; ys = [w[1] for w in walls] + [w[3] for w in walls]
    span = max(max(xs) - min(xs), max(ys) - min(ys))
    L = 2.4 * span
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(w_in, 3.6), gridspec_kw=dict(width_ratios=([1.25, 1.25] if key == "DHAT" else [1.5, 1.0]), wspace=0.08))
    panel3d(a1, walls, L, key); panel2d(a2, key, walls)
    for ax in (a1, a2):
        ax.set_aspect("equal"); ax.axis("off"); ax.autoscale_view()
    if key in ("HAT", "DHAT"):
        a2.text(1.0, -0.06, "proportions not to scale", transform=a2.transAxes, fontsize=9, ha="right", va="top", color="#555", style="italic")
    fig.savefig(os.path.join(OUT, key + ".png"), dpi=320, bbox_inches="tight", facecolor="white")
    plt.close(fig)


for key, w in (("C", 7.0), ("T", 7.0), ("I", 7.0), ("Z", 7.0), ("RHS", 7.0), ("L", 7.0), ("HAT", 7.4), ("DHAT", 8.6)):
    figure(key, w)
print(sorted(os.listdir(OUT)))
