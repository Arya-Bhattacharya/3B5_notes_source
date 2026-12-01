"""Figures for note 10 (The MOSFET). Run: py -3.13 10_figs.py

Physics every figure must satisfy (square-law, gradual-channel model of Lecture 14):
  Q'n(x) = -C'ox [VGS - VT - V(x)],  V(0)=0, V(L)=VDS.
  ID = k[(VGS-VT)VDS - VDS^2/2]  (VDS <= VGS-VT),  k = W mu C'ox / L ;  ID,sat = (k/2)(VGS-VT)^2.
  V(x) = Vov - sqrt(Vov^2 - 2 ID x/(k L))  -> channel charge ~ sqrt(Vov^2 - (2 Vov VDS - VDS^2) x/L):
  thickest at the source (always Vov), thinning to Vov-VDS at the drain, zero at the drain when VDS = Vov.
  Example 14.A numbers: VT = 0.54 V, k = 1.038e-3 A/V^2 (W/L=10, mu=600, C'ox=1.73e-7 F/cm^2).
  p-channel (L14): ID = k_p[(VSG+VT)VSD - VSD^2/2], VT<0 for enhancement, channel for VSG > -VT.
  Subthreshold: slope S = ln10 (kT/e)(1 + C'd/C'ox) mV/dec; ideal 59.5 mV/dec at 300 K.
"""
from diag import *
from matplotlib.patches import Polygon
import matplotlib.pyplot as plt

KT = 0.025852           # kT/e at 300 K (V)
VT0 = 0.54
K = 1.038e-3            # A/V^2
FILL_OX = "#fdf3c8"; METAL = "#aab3bf"


def style_axes(ax, xlabel, ylabel, fs=9):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK); ax.spines[s].set_linewidth(1.0)
    ax.tick_params(colors=INK, labelsize=8, width=0.8, length=3)
    ax.set_xlabel(xlabel, fontsize=fs, color=INK); ax.set_ylabel(ylabel, fontsize=fs, color=INK)


def id_n(vgs, vds, vt=VT0, k=K):
    vov = vgs - vt
    if vov <= 0: return 0.0
    if vds >= vov: return 0.5 * k * vov**2
    return k * (vov * vds - vds**2 / 2)


# ---------- 1. device cross-section with channel and pinch-off ----------
def xsec():
    fig, ax = new(6.6, 3.5, xlim=(-0.3, 12.3), ylim=(-3.2, 4.5))
    # depletion region (light blue) around S, D and under the channel
    dep = [(0.5, 0), (0.5, -1.3), (1.2, -1.65), (2.8, -1.65), (3.5, -2.05), (8.5, -2.05), (9.2, -1.65),
           (10.8, -1.65), (11.5, -1.3), (11.5, 0)]
    ax.add_patch(Polygon(dep, closed=True, facecolor=BLUE_FILL, edgecolor="none", zorder=1))
    shade(ax, -0.3, 12.3, -2.7, 0, GREY_FILL, z=0)
    ax.plot([-0.3, 12.3], [0, 0], color=INK, lw=1.0, zorder=3)
    ax.plot([-0.3, 12.3], [-2.7, -2.7], color=INK, lw=1.0, zorder=3)
    # n+ source/drain
    for x0, x1 in [(1.0, 3.0), (9.0, 11.0)]:
        shade(ax, x0, x1, -1.0, 0, GREEN_FILL, z=2)
        ax.plot([x0, x0, x1, x1], [0, -1.0, -1.0, 0], color=GREEN, lw=1.1, zorder=3)
    label(ax, 2.0, -0.5, r"n$^+$", color=GREEN, fs=10, zorder=4)
    label(ax, 10.0, -0.5, r"n$^+$", color=GREEN, fs=10)
    # oxide, gate, contacts
    shade(ax, 3.0, 9.0, 0, 0.45, FILL_OX, z=2); shade(ax, 3.0, 9.0, 0.45, 1.1, METAL, z=2)
    for x0, x1 in [(1.3, 2.7), (9.3, 10.7)]:
        shade(ax, x0, x1, 0, 0.55, METAL, z=2)
    label(ax, 6.0, 0.77, "gate", fs=8.5, zorder=4)
    label(ax, 3.45, 0.22, "oxide", fs=7.5, ha="left", color=MUTED)
    # channel: thickness ~ sqrt(1 - x/Lp) (charge ~ sqrt in saturation, from V(x) = Vov - sqrt(...))
    Lp = 5.5
    xs = np.linspace(0, Lp, 300)
    t = 0.45 * np.sqrt(1 - xs / Lp)
    X = np.concatenate([3.0 + xs, (3.0 + xs)[::-1]]); Y = np.concatenate([-t, np.zeros_like(t)])
    ax.add_patch(Polygon(np.c_[X, Y], closed=True, facecolor="#2f78c4", edgecolor=BLUE, lw=0.8, zorder=3))
    # pinch-off, Delta L
    ax.plot([3.0 + Lp], [0], "o", color=RED, ms=4, zorder=6)
    ax.annotate("pinch-off point\n(inversion charge = 0)", (3.0 + Lp, -0.02), (6.8, -2.95),
                fontsize=8, color=RED, ha="center", va="top", zorder=7,
                arrowprops=dict(arrowstyle="-", color=RED, lw=0.8, shrinkA=0, shrinkB=2))
    hdim(ax, 3.0 + Lp, 9.0, -0.62, None, color=RED)
    label(ax, 3.0 + Lp + 0.25, -0.98, r"$\Delta L$", color=RED, fs=8.5, ha="center")
    label(ax, 4.2, -0.95, "inversion layer\n(channel)", color=BLUE, fs=8, ha="center", va="top")
    arrow(ax, 4.2, -1.0, 4.0, -0.2, color=BLUE, lw=0.9, ms=7)
    label(ax, 0.1, -2.95, "p-type substrate (body, tied to source)", fs=8.5, ha="left", color=MUTED)
    label(ax, 11.55, -1.45, "depletion\nregion", fs=7.5, color=BLUE, ha="left", va="top")
    # L dimension and x axis labels
    hdim(ax, 3.0, 9.0, 1.55, None)
    label(ax, 4.5, 1.6, r"$L$", fs=9, va="bottom", zorder=5)
    # terminals
    ax.plot([2.0, 2.0], [0.55, 3.9], color=INK, lw=1.1)
    ax.plot([6.0, 6.0], [1.1, 2.4], color=INK, lw=1.1)
    ax.plot([10.0, 10.0], [0.55, 3.9], color=INK, lw=1.1)
    for xx, tt in [(2.0, "S"), (6.0, "G"), (10.0, "D")]:
        label(ax, xx, 4.2 if tt != "G" else 2.7, tt, fs=10, fontweight="bold")
    arrow(ax, 2.0, 2.2, 5.85, 2.2, color=RED, lw=1.1, ms=8)
    label(ax, 3.9, 2.45, r"$V_{GS}$", color=RED, fs=9)
    arrow(ax, 2.0, 3.4, 9.85, 3.4, color=RED, lw=1.1, ms=8)
    label(ax, 7.6, 3.65, r"$V_{DS}$", color=RED, fs=9)
    arrow(ax, 10.6, 3.4, 10.6, 0.8, color=BLUE, lw=1.3, ms=9)
    label(ax, 10.85, 2.4, r"$I_D$", color=BLUE, fs=9, ha="left")
    label(ax, 2.9, 0.95, r"$x=0$", fs=7.5, ha="right", color=MUTED)
    label(ax, 9.1, 0.95, r"$x=L$", fs=7.5, ha="left", color=MUTED)
    save(fig, "10_xsec")


# ---------- 2. channel profile and I-V as VDS rises ----------
def channel_panels():
    fig, axs = plt.subplots(2, 4, figsize=(7.0, 3.4), gridspec_kw=dict(hspace=0.12, height_ratios=[1.0, 1.15], wspace=0.12))
    fig.subplots_adjust(0.03, 0.04, 0.99, 0.93)
    cases = [(0.1, r"(a) small $V_{DS}$"), (0.5, r"(b) $V_{DS}<V_{DS}(sat)$"),
             (1.0, r"(c) $V_{DS}=V_{DS}(sat)$"), (1.5, r"(d) $V_{DS}>V_{DS}(sat)$")]
    vov = 1.0
    for j, (vds, title) in enumerate(cases):
        a = axs[0, j]; a.axis("off"); a.set_xlim(-0.12, 1.12); a.set_ylim(-0.75, 0.35)
        a.set_title(title, fontsize=8, color=INK, pad=3)
        shade(a, 0, 1, 0, 0.12, METAL); shade(a, 0, 1, -0.06, 0, FILL_OX)
        shade(a, 0, 1, -0.75, -0.06, "#eef3fb")
        label(a, -0.07, -0.03, "S", fs=8, fontweight="bold"); label(a, 1.07, -0.03, "D", fs=8, fontweight="bold")
        xs = np.linspace(0, 1, 200)
        if vds <= vov:
            Q = np.sqrt(np.maximum(vov**2 - (2 * vov * vds - vds**2) * xs, 0)) / vov
            xend = 1.0
        else:
            xend = 0.82
            Q = np.sqrt(np.maximum(1 - xs / xend, 0)); Q[xs > xend] = 0
        th = 0.5 * Q
        a.fill_between(xs, -0.06 - th, -0.06, color="#2f78c4", lw=0)
        if vds > vov:
            shade(a, xend, 1.0, -0.40, -0.06, "#e6efc9")
            a.plot([xend], [-0.06], "o", color=RED, ms=3.5)
            hdim(a, xend, 1.0, -0.5, r"$\Delta L$", color=RED, fs=8, above=False)
        if abs(vds - vov) < 1e-9:
            a.plot([1.0], [-0.06], "o", color=RED, ms=3.5)
            label(a, 0.6, -0.62, "charge = 0 at drain", color=RED, fs=7.5)
        b = axs[1, j]
        for s in ("top", "right"): b.spines[s].set_visible(False)
        b.set_xlim(0, 2.0); b.set_ylim(0, 0.62)
        b.set_xticks([1.0]); b.set_xticklabels([r"$V_{DS}(sat)$"], fontsize=7.5)
        b.set_yticks([]); b.tick_params(length=2)
        v = np.linspace(0, 2.0, 200)
        full = np.where(v <= 1, v - v**2 / 2, 0.5)
        b.plot(v, full, color=GRID, lw=1.2, ls=(0, (4, 3)))
        vv = np.linspace(0, vds, 100)
        cur = np.where(vv <= 1, vv - vv**2 / 2, 0.5)
        b.plot(vv, cur, color=BLUE, lw=1.8)
        b.plot([vds], [cur[-1]], "o", color=BLUE, ms=4)
        if j == 0: b.set_ylabel(r"$I_D$", fontsize=8.5)
        if j == 3: label(b, 1.55, 0.55, "saturation", fs=7.5, color=BLUE)
        b.set_xlabel(r"$V_{DS}$", fontsize=8, labelpad=6)
    save(fig, "10_channel")


# ---------- 3. output characteristics n and p ----------
def output_chars():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 3.1))
    fig.subplots_adjust(0.075, 0.15, 0.985, 0.93, wspace=0.26)
    # (a) n-channel, Example 14.A (VT = 0.54 V)
    style_axes(a, r"$V_{DS}$ (V)", r"$I_D$ (mA)")
    vgs_list = [1.0, 1.5, 2.0, 2.5, 3.0]
    cols = [BLUE] * 5
    for vgs in vgs_list:
        vov = vgs - VT0
        v = np.linspace(0, vov, 120)
        a.plot(v, 1e3 * (K * (vov * v - v**2 / 2)), color=BLUE, lw=1.6)
        a.plot([vov, 3.4], [1e3 * 0.5 * K * vov**2] * 2, color=BLUE, lw=1.6)
        a.plot([vov], [1e3 * 0.5 * K * vov**2], "o", color=INK, ms=3.5, zorder=5)
        a.text(3.43, 1e3 * 0.5 * K * vov**2, rf"$V_{{GS}}={vgs:g}$ V", fontsize=7.5, va="center", color=INK)
    vg = np.linspace(0, 2.46, 100)
    a.plot(vg, 1e3 * 0.5 * K * vg**2, color=RED, lw=1.1, ls=(0, (4, 3)))
    vov = 2.5 - VT0
    v = np.linspace(vov, 1.35 * vov, 40)
    a.plot(v, 1e3 * K * (vov * v - v**2 / 2), color=GRID, lw=1.3, ls=":")
    a.annotate(r"$V_{DS}=V_{GS}-V_T$", (1.46, 0.5e3 * K * 1.46**2), (0.1, 2.75), color=RED, fontsize=8, ha="left", arrowprops=dict(arrowstyle="-", color=RED, lw=0.7))
    a.text(0.1, 3.85, "non-saturation: linear (resistor) at small $V_{DS}$", fontsize=7.5, color=MUTED, ha="left", va="top")
    a.text(3.3, 2.6, "saturation", fontsize=7.5, color=MUTED, ha="right", va="center")
    a.set_xlim(0, 4.55); a.set_ylim(0, 4.0)
    a.set_xticks([0, 1, 2, 3])
    a.set_title(r"(a) n-channel, $V_T=+0.54$ V (Example 14.A)", fontsize=8.5, color=INK)
    # (b) p-channel enhancement, L14 convention: ID, VSD, VSG positive, VT = -0.54 V
    style_axes(b, r"$V_{SD}$ (V)", r"$I_D$ (mA), leaving the drain")
    VTp = -0.54
    for vsg in [1.0, 1.5, 2.0, 2.5, 3.0]:
        vov = vsg + VTp
        v = np.linspace(0, vov, 120)
        b.plot(v, 1e3 * 0.4 * K * (vov * v - v**2 / 2), color=GREEN, lw=1.6)
        b.plot([vov, 3.4], [1e3 * 0.2 * K * vov**2] * 2, color=GREEN, lw=1.6)
        b.plot([vov], [1e3 * 0.2 * K * vov**2], "o", color=INK, ms=3.5, zorder=5)
        b.text(3.43, 1e3 * 0.2 * K * vov**2, rf"$V_{{SG}}={vsg:g}$ V", fontsize=7.5, va="center", color=INK)
    vg = np.linspace(0, 2.46 + 0.3, 100)
    b.plot(vg, 1e3 * 0.2 * K * vg**2, color=RED, lw=1.1, ls=(0, (4, 3)))
    b.annotate(r"$V_{SD}=V_{SG}+V_T$", (1.46, 0.2 * 1e3 * K * 1.46**2), (0.1, 1.15), color=RED, fontsize=8, ha="left",
               arrowprops=dict(arrowstyle="-", color=RED, lw=0.7))
    b.set_xlim(0, 4.55); b.set_ylim(0, 1.5); b.set_xticks([0, 1, 2, 3])
    b.set_title(r"(b) p-channel enhancement, $V_T=-0.54$ V ($\bar\mu_p=\bar\mu_n/2.5$)", fontsize=8.5, color=INK)
    save(fig, "10_output")


# ---------- 4. transfer characteristics ----------
def transfer():
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.9))
    fig.subplots_adjust(0.085, 0.16, 0.985, 0.92, wspace=0.28)
    # (a) small VDS = 0.1 V: linear region ID = k VDS (VGS - VT - VDS/2); extrapolation meets axis at VT + VDS/2
    style_axes(a, r"$V_{GS}$ (V)", r"$I_D$ ($\mu$A)")
    vds = 0.1
    vg = np.linspace(VT0, 2.2, 300)
    I = np.array([id_n(g, vds) for g in vg]) * 1e6
    a.plot([0, VT0], [0, 0], color=BLUE, lw=1.7)
    a.plot(vg, I, color=BLUE, lw=1.7)
    ext = np.linspace(VT0 + vds / 2, 2.2, 10)
    a.plot(np.linspace(0.35, 2.2, 10), K * vds * (np.linspace(0.35, 2.2, 10) - VT0 - vds / 2) * 1e6, color=GRID, lw=1.2, ls=(0, (4, 3)))
    a.plot([VT0, VT0 + vds / 2], [0, 0], "o", color=RED, ms=0)
    a.plot([VT0 + vds / 2], [0], "o", color=RED, ms=4, zorder=5)
    a.plot([VT0], [0], "o", color=INK, ms=4, zorder=5)
    a.annotate(r"$V_T+V_{DS}/2$", (VT0 + vds / 2, 0), (1.3, 12), fontsize=8, color=RED, ha="center",
               arrowprops=dict(arrowstyle="-", color=RED, lw=0.8))
    a.annotate(r"$V_T$", (VT0, 0), (0.2, 40), fontsize=8, color=INK, ha="center",
               arrowprops=dict(arrowstyle="-", color=INK, lw=0.8))
    a.text(1.75, 38, r"slope $=\dfrac{W\bar\mu_nC'_{ox}}{L}V_{DS}$", fontsize=8, color=BLUE, ha="left")
    a.text(1.05, 175, "straight line for $V_{GS}-V_T\\geq V_{DS}$;\nbetween $V_T$ and $V_T+V_{DS}$ it is\nin saturation (tiny current)", fontsize=7, color=MUTED, ha="left", va="center")
    a.set_xlim(0, 2.3); a.set_ylim(-10, 220)
    a.set_title(r"(a) small $V_{DS}=0.1$ V (non-saturation)", fontsize=8.5, color=INK)
    # (b) sqrt(ID,sat) vs VGS, enhancement and depletion
    style_axes(b, r"$V_{GS}$ (V)", "√$I_D$(sat)  (arb.)")
    g = np.linspace(-1.9, 2.5, 300)
    for vt, col, lab in [(0.54, BLUE, "enhancement\n$V_T>0$"), (-0.9, GREEN, "depletion\n$V_T<0$")]:
        y = np.sqrt(0.5 * K) * np.maximum(g - vt, 0) * 1e2
        b.plot(g, y, color=col, lw=1.7)
        b.plot([vt], [0], "o", color=col, ms=4)
        b.text(vt, -0.45, rf"$V_T$", fontsize=8, color=col, ha="center", va="top")
    b.plot([0, 0], [0, 4.0], color=GRID, lw=0.9, ls=(0, (3, 3)))
    b.text(2.5, 0.25, "enhancement ($V_T>0$):\noff at $V_{GS}=0$", fontsize=8, color=BLUE, ha="right", va="bottom")
    b.text(-1.85, 4.8, "depletion ($V_T<0$):\nconducts at $V_{GS}=0$", fontsize=8, color=GREEN, ha="left", va="top")
    b.set_xlim(-1.9, 2.55); b.set_ylim(-1.2, 5.0)
    b.set_yticks([])
    b.set_title("(b) saturation: √$I_D$ is linear in $V_{GS}$", fontsize=8.5, color=INK)
    save(fig, "10_transfer")


# ---------- 5. four types ----------
def four_types():
    fig, axs = plt.subplots(1, 4, figsize=(7.0, 2.2), sharey=True)
    fig.subplots_adjust(0.03, 0.2, 0.99, 0.84, wspace=0.12)
    specs = [("n-channel\nenhancement", +1, +1.0, "VT>0"), ("n-channel\ndepletion", +1, -1.0, "VT<0"),
             ("p-channel\nenhancement", -1, -1.0, "VT<0"), ("p-channel\ndepletion", -1, +1.0, "VT>0")]
    g = np.linspace(-3, 3, 400)
    for a, (name, ch, vt, _) in zip(axs, specs):
        # |ID| in saturation: n: (VGS-VT)^2 for VGS>VT ; p: (VT-VGS)^2 for VGS<VT   [(VSG+VT)^2 with VSG=-VGS]
        y = np.where(g > vt, (g - vt) ** 2, 0) if ch > 0 else np.where(g < vt, (vt - g) ** 2, 0)
        for s in ("top", "right"): a.spines[s].set_visible(False)
        a.spines["left"].set_position("zero")
        a.set_xlim(-3, 3); a.set_ylim(-0.6, 8.5)
        a.plot(g, y, color=BLUE if ch > 0 else GREEN, lw=1.8)
        a.plot([vt], [0], "o", color=RED, ms=4, zorder=5)
        a.text(vt, -0.45, r"$V_T$", color=RED, fontsize=8, ha="center", va="top")
        a.set_xticks([]); a.set_yticks([])
        a.set_title(name, fontsize=8.5, color=INK)
        a.set_xlabel(r"$V_{GS}$", fontsize=8, labelpad=2, loc="right")
        y0 = float(np.interp(0, g, y))
        a.plot([0], [y0], "o", mfc="white" if y0 == 0 else INK, mec=INK, ms=4, zorder=6)
        right = (ch > 0) == (y0 == 0)   # "off": on the flat side; "on": away from the rising branch
        a.text(0.15 if right else -0.15, y0 + 0.9, "on at 0" if y0 > 0 else "off at 0", fontsize=7.5, color=INK,
               ha="left" if right else "right")
    axs[0].set_ylabel(r"$I_D$ (positive)", fontsize=8.5)
    save(fig, "10_four_types")


# ---------- 6. subthreshold ----------
def subthreshold():
    fig, ax = plt.subplots(figsize=(4.8, 3.2))
    fig.subplots_adjust(0.13, 0.15, 0.97, 0.93)
    style_axes(ax, r"$V_{GS}$ (V)", r"$I_D$ (A, log scale)")
    vt = 0.54
    g = np.linspace(0, 1.3, 600)

    n1, n2 = 1.0, 1.4
    def Ic(vg, n):
        Ut = KT
        return (K / 2) * (2 * n * Ut) ** 2 * np.log1p(np.exp((vg - vt) / (2 * n * Ut))) ** 2 / 1.0
    ax.semilogy(g, Ic(g, n1), color=RED, lw=1.5, ls=(0, (4, 3)))
    ax.semilogy(g, Ic(g, n2), color=BLUE, lw=1.8)
    ax.set_ylim(1e-12, 1e-3); ax.set_xlim(0, 1.3)
    ax.axvline(vt, color=GRID, lw=0.9, ls=(0, (3, 3)))
    ax.text(vt + 0.01, 1.5e-12, r"$V_T$", fontsize=8.5, color=INK)
    # swing measurement between two decades on the n=1.4 curve
    S2 = n2 * KT * np.log(10) * 1e3
    S1 = n1 * KT * np.log(10) * 1e3
    v1 = 0.20; v2 = v1 + S2 / 1e3
    y1 = Ic(v1, n2); y2 = Ic(v2, n2)
    ax.plot([v1, v2, v2], [y1, y1, y2], color=INK, lw=0.9)
    ax.text(0.15, 10 ** -8.7, f"S = {S2:.0f}"+chr(10)+"mV/dec", fontsize=8, ha="right", va="center", color=BLUE)
    ax.text(0.04, 6e-5, "above threshold:\nsquare law\n$I_D=(k/2)(V_{GS}-V_T)^2$", fontsize=7.5, color=MUTED, ha="left", va="center")
    ax.text(0.04, 10 ** -7.0, "sub-threshold:\nexponential in $V_{GS}$\n(via $\\Phi_s$)", fontsize=7.5, color=MUTED, ha="left", va="center")
    ax.text(0.60, 1.2e-10, rf"limit $n=1$: {S1:.1f} mV/dec" + "\n(perfect gate control)", fontsize=7.5, color=RED, ha="left", va="center")
    ax.text(0.78, 2.5e-9, rf"real: $n=1+C'_d/C'_{{ox}}=1.4$", fontsize=7.5, color=BLUE, ha="left", va="center")
    ax.set_title("Transfer characteristic on a log axis (schematic, smooth interpolation)", fontsize=8, color=INK)
    save(fig, "10_subthreshold")


# ---------- 7. flash threshold shift ----------
def flash():
    fig, ax = plt.subplots(figsize=(3.7, 2.9))
    fig.subplots_adjust(0.14, 0.16, 0.97, 0.9)
    style_axes(ax, r"$V_{CG}$ (control-gate voltage, V)", r"$I_D$ (log scale)")
    g = np.linspace(0, 6, 500)
    n = 1.3

    def Ic(vg, vt):
        return (K / 2) * (2 * n * KT) ** 2 * np.log1p(np.exp((vg - vt) / (2 * n * KT))) ** 2
    vt0, vt1 = 1.0, 3.5
    ax.semilogy(g, Ic(g, vt0), color=GREEN, lw=1.8)
    ax.semilogy(g, Ic(g, vt1), color=RED, lw=1.8)
    ax.set_ylim(1e-12, 1e-3); ax.set_xlim(0, 6)
    vr = 2.25
    ax.axvline(vr, color=INK, lw=1.0, ls=(0, (3, 3)))
    ax.text(vr + 0.06, 3e-12, r"$V_{read}$", fontsize=8.5, color=INK)
    ax.text(0.08, 8e-4, "erased: '1'\n(no charge)", fontsize=8, color=GREEN, ha="left", va="top")
    ax.text(4.1, 2e-8, "programmed\n($-Q_{FG}$): '0'", fontsize=8, color=RED, ha="left")
    yy = 1e-6
    from numpy import interp
    v_a = float(interp(np.log10(yy), np.log10(Ic(g, vt0)), g)); v_b = float(interp(np.log10(yy), np.log10(Ic(g, vt1)), g))
    ax.annotate("", (v_b, yy), (v_a, yy), arrowprops=dict(arrowstyle="<|-|>", color=INK, lw=1.0, mutation_scale=8, shrinkA=0, shrinkB=0))
    ax.text((v_a + v_b) / 2 + 0.2, yy * 2.2, r"$\Delta V_T=-Q_{FG}/C_{CG}$", fontsize=8, ha="center", color=INK,
            bbox=dict(fc="white", ec="none", pad=0.6))
    ax.set_title("Floating-gate (flash) cell", fontsize=8.5, color=INK, pad=8)
    save(fig, "10_flash")


# ---------- 8. CMOS inverter transfer curve (square law, matched devices) ----------
def cmos():
    VDD = 1.0; VTn = 0.25; VTp = 0.25; kn = kp = 1.0

    def In(vin, vo):
        vov = vin - VTn
        if vov <= 0: return 0.0
        return 0.5 * kn * vov**2 if vo >= vov else kn * (vov * vo - vo**2 / 2)

    def Ip(vin, vo):
        vov = (VDD - vin) - VTp; vsd = VDD - vo
        if vov <= 0: return 0.0
        return 0.5 * kp * vov**2 if vsd >= vov else kp * (vov * vsd - vsd**2 / 2)
    vin = np.linspace(0, VDD, 801)
    vout = []; cur = []
    for vi in vin:
        lo, hi = 0.0, VDD
        for _ in range(60):
            mid = (lo + hi) / 2
            if In(vi, mid) - Ip(vi, mid) > 0: hi = mid
            else: lo = mid
        vout.append((lo + hi) / 2); cur.append(In(vi, (lo + hi) / 2))
    vout = np.array(vout); cur = np.array(cur)
    fig, ax = plt.subplots(figsize=(3.7, 3.0))
    fig.subplots_adjust(0.15, 0.15, 0.97, 0.9)
    style_axes(ax, r"$V_{in}/V_{DD}$", r"$V_{out}/V_{DD}$")
    ax.plot(vin / VDD, vout / VDD, color=BLUE, lw=1.9)
    ax2 = ax.twinx()
    ax2.plot(vin / VDD, cur / cur.max(), color=RED, lw=1.2, ls=(0, (4, 3)))
    ax2.set_ylim(0, 3.2); ax2.set_yticks([])
    for s in ("top",): ax2.spines[s].set_visible(False)
    ax2.spines["right"].set_visible(False)
    ax.set_xlim(0, 1); ax.set_ylim(-0.02, 1.08)
    ax.text(0.03, 0.88, "n off, p on:\noutput high ('1')", fontsize=7.5, color=INK, ha="left", va="top")
    ax.text(0.97, 0.22, "n on, p off:\noutput low ('0')", fontsize=7.5, color=INK, ha="right", va="top")
    ax.text(0.62, 0.62, "supply current\nflows only here\n(dashed)", fontsize=7.5, color=RED, ha="left", va="center")
    ax.set_title(r"CMOS inverter ($V_{Tn}=-V_{Tp}=0.25V_{DD}$)", fontsize=8.5, color=INK)
    save(fig, "10_cmos")


if __name__ == "__main__":
    xsec(); channel_panels(); output_chars(); transfer(); four_types(); subthreshold(); flash(); cmos()
