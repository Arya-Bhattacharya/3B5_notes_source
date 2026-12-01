"""Shared diagram kit for the 3B5 notes.

RULE: compute curves from the physics wherever possible (real parabolas, exponentials,
Fermi functions...), never freehand. Positions in "energy units" so labelled gaps are
consistent. Every figure script lives in figs_src/NN_figs.py and calls save() which
writes ../figs/<name>.svg.

    from diag import *
    fig, ax = new(6.0, 2.6, xlim=(0, 10), ylim=(-1, 3))
    ax.plot(x, Ec, **BAND); level(ax, 0, 10, EF, 'E_F', color=RED, dashed=True)
    save(fig, '06_example')
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, "..", "figs")
os.makedirs(FIGS, exist_ok=True)

# palette (matches style.css)
INK = "#1f2937"; MUTED = "#6b7280"; GRID = "#c9ced6"
RED = "#c2410c"; BLUE = "#1d5fa8"; GREEN = "#15803d"; PURPLE = "#6d3fb0"; TEAL = "#0f6f6a"
RED_FILL = "#fbe3d8"; BLUE_FILL = "#dbe9f8"; GREEN_FILL = "#dcf1e3"; GREY_FILL = "#eceef1"

BAND = dict(color=INK, lw=1.6, solid_capstyle="round")
THIN = dict(color=INK, lw=1.0)

matplotlib.rcParams.update({
    "font.family": ["Arial", "DejaVu Sans"],
    "font.size": 9,
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial", "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold", "mathtext.sf": "Arial", "mathtext.cal": "Arial:italic",
    "svg.fonttype": "none",
    "axes.unicode_minus": True,
    "savefig.transparent": False,
    "savefig.facecolor": "white",
})


def new(w, h, xlim=None, ylim=None, axis=False):
    """New figure w x h inches (page text width is ~7 in). axis=False hides all spines."""
    fig, ax = plt.subplots(figsize=(w, h))
    fig.subplots_adjust(0.02, 0.04, 0.98, 0.96)
    if xlim: ax.set_xlim(*xlim)
    if ylim: ax.set_ylim(*ylim)
    if not axis: ax.axis("off")
    return fig, ax


def panels(w, h, n, sharex=True, hspace=0.25, ratios=None):
    """n vertically stacked axis-free panels sharing x (for rho / E / V plots)."""
    fig, axs = plt.subplots(n, 1, figsize=(w, h), sharex=sharex,
                            gridspec_kw=dict(hspace=hspace, height_ratios=ratios))
    fig.subplots_adjust(0.08, 0.04, 0.98, 0.97)
    for a in np.atleast_1d(axs): a.axis("off")
    return fig, axs


def save(fig, name):
    path = os.path.join(FIGS, name + ".svg")
    fig.savefig(path, format="svg", bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print("wrote", os.path.relpath(path, os.path.join(HERE, "..")))


# ---------- curve helpers ----------
def smoothstep(x, x0, x1, y0, y1):
    """C1-smooth transition from y0 (x<=x0) to y1 (x>=x1)."""
    t = np.clip((np.asarray(x, float) - x0) / (x1 - x0), 0, 1)
    return y0 + (y1 - y0) * (3 * t**2 - 2 * t**3)


def depletion_profile(x, xp, xn, V_total, Na, Nd):
    """Electrostatic potential V(x) for an abrupt p-n junction (metallurgical junction at x=0),
    depletion edges at -xp and xn, V(-inf)=0, V(+inf)=V_total. Exact two-parabola solution
    (requires Na*xp = Nd*xn). Band energy = -e V, i.e. E_C(x) = E_C(p side) - V(x) in eV."""
    x = np.asarray(x, float)
    V = np.zeros_like(x)
    Vp = V_total * Na * xp**2 / (Na * xp**2 + Nd * xn**2)   # drop on p side
    m1 = (x > -xp) & (x <= 0)
    V[m1] = Vp * ((x[m1] + xp) / xp) ** 2
    m2 = (x > 0) & (x < xn)
    V[m2] = V_total - (V_total - Vp) * ((xn - x[m2]) / xn) ** 2
    V[x >= xn] = V_total
    return V


def one_sided_bend(x, x0, W, phi, side="right"):
    """Parabolic band bending of total size phi from x0 over width W (Schottky / MOS / one-sided).
    side='right': depletion occupies [x0, x0+W]; returns bend (phi at x0, 0 beyond W)."""
    x = np.asarray(x, float)
    s = (x - x0) / W if side == "right" else (x0 - x) / W
    s = np.clip(s, 0, 1)
    return phi * (1 - s) ** 2


def fermi(E, EF, kT):
    return 1.0 / (1.0 + np.exp((E - EF) / kT))


# ---------- drawing helpers ----------
def level(ax, x0, x1, y, text=None, color=INK, dashed=False, lw=1.4, tx=None, ty=None, ha="left",
          va="center", fs=9):
    ax.plot([x0, x1], [y, y], color=color, lw=lw, ls=(0, (5, 3)) if dashed else "-")
    if text:
        ax.text(tx if tx is not None else x1 + 0.08 * (ax.get_xlim()[1] - ax.get_xlim()[0]) * 0.15,
                ty if ty is not None else y, tex(text), color=color, ha=ha, va=va, fontsize=fs)


def tex(s):
    """'E_C' -> '$E_C$' ; leave strings that already contain $ or spaces-with-words alone."""
    if s is None: return s
    if "$" in s: return s
    if any(c in s for c in "_^\\") and " " not in s: return f"${s}$"
    return s


def label(ax, x, y, text, color=INK, ha="center", va="center", fs=9, **kw):
    ax.text(x, y, tex(text), color=color, ha=ha, va=va, fontsize=fs, **kw)


def arrow(ax, x0, y0, x1, y1, color=INK, lw=1.2, both=False, ms=9, ls="-"):
    st = "<|-|>" if both else "-|>"
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=st, mutation_scale=ms,
                                 color=color, lw=lw, ls=ls, shrinkA=0, shrinkB=0))


def dim(ax, x, y0, y1, text=None, color=INK, side="right", fs=9, off=0.08):
    """Vertical double-headed dimension arrow at x from y0 to y1, label beside it."""
    arrow(ax, x, y0, x, y1, color=color, both=True, ms=7, lw=1.0)
    if text:
        dx = off * (ax.get_xlim()[1] - ax.get_xlim()[0]) * 0.25
        label(ax, x + (dx if side == "right" else -dx), (y0 + y1) / 2, text, color=color,
              ha="left" if side == "right" else "right", fs=fs)


def hdim(ax, x0, x1, y, text=None, color=INK, fs=9, above=True, off=None):
    arrow(ax, x0, y, x1, y, color=color, both=True, ms=7, lw=1.0)
    if text:
        dy = off if off is not None else 0.04 * (ax.get_ylim()[1] - ax.get_ylim()[0])
        label(ax, (x0 + x1) / 2, y + (dy if above else -dy), text, color=color,
              va="bottom" if above else "top", fs=fs)


def axes(ax, x0, y0, x1, y1, xlabel=None, ylabel=None, origin=None, fs=9):
    """Draw arrowed x and y axes. origin=(ox, oy) where they cross (default x0,y0)."""
    ox, oy = origin if origin else (x0, y0)
    arrow(ax, x0, oy, x1, oy, lw=1.0, ms=8)
    arrow(ax, ox, y0, ox, y1, lw=1.0, ms=8)
    if xlabel: label(ax, x1, oy, tex(xlabel), ha="left", va="center", fs=fs)
    if ylabel: label(ax, ox, y1, tex(ylabel), ha="center", va="bottom", fs=fs)


def shade(ax, x0, x1, y0, y1, color=BLUE_FILL, alpha=1.0, z=0):
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor=color, edgecolor="none", alpha=alpha, zorder=z))


def vline(ax, x, y0, y1, color=GRID, ls=(0, (3, 3)), lw=0.9):
    ax.plot([x, x], [y0, y1], color=color, ls=ls, lw=lw)


def dot(ax, x, y, filled=True, color=INK, s=22):
    ax.scatter([x], [y], s=s, facecolors=color if filled else "white", edgecolors=color, zorder=5, linewidths=1.1)
