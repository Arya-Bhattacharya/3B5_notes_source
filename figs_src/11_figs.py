"""Figures for note 11 (JFET, MESFET, HEMT, heterojunctions). Run: py -3.13 11_figs.py

Notation = Lecture 15: half-height a, depletion depth x_d(x), open half-height h = a - x_d, V_P = e N_d a^2 / 2 eps_s > 0,
V_T = V_bi - V_P, x_d(x) = a * sqrt((V_bi - V_GS + V(x)) / V_P).
"""
from diag import *
from matplotlib.patches import Polygon

def substrate(ax, x, y, w, h):
    ax.add_patch(Rectangle((x, y), w, h, facecolor="#d9dde3", edgecolor="none", lw=0.0))
    ax.add_patch(Rectangle((x, y), w, h, facecolor="none", edgecolor=INK, lw=0.9))


# ---- JFET of Lecture 15 Example 15.A / 15.B ----
Vbi, VP = 0.814, 4.353
VT = Vbi - VP                      # -3.54 V
G0VP = 3.138                       # mA  (G0 = 7.21e-4 S, G0*VP = 3.138 mA)


def u(V, VGS):
    return (Vbi - VGS + V) / VP


def F(V, VGS):
    """x(V)/L is proportional to F(V) (integrate I_D dx = G0 [1 - sqrt(u)] dV)."""
    return V - (2.0 / 3.0) * VP * (u(V, VGS) ** 1.5 - u(0, VGS) ** 1.5)


def ID_nonsat(VDS, VGS):          # (15.8) in mA
    return G0VP * F(VDS, VGS) / VP


def ID_sat(VGS):                   # (15.9) in mA
    s = (Vbi - VGS) / VP
    return G0VP * (1 / 3 - s + (2 / 3) * s ** 1.5)


def VDSsat(VGS):
    return VGS - VT


def profile(VDS, VGS, n=200):
    """channel potential V(x) and depletion depth xd(x)/a for 0<=x<=L (x in units of L)."""
    V = np.linspace(0, VDS, 600)
    xs = F(V, VGS) / F(VDS, VGS)
    xg = np.linspace(0, 1, n)
    Vx = np.interp(xg, xs, V)
    xd = np.sqrt(u(Vx, VGS))
    return xg, Vx, np.minimum(xd, 1.0)


# ---------- 1. JFET pinch-off sequence (L15 Fig. 3) ----------
def jfet_pinchoff():
    VGS = 0.0
    cases = [(0.25, "(a) small $V_{DS}$", "uniform channel"),
             (1.8, r"(b) $V_{DS}<V_{DS}$(sat)", "narrower at\nthe drain end"),
             (VDSsat(VGS), r"(c) $V_{DS}=V_{DS}$(sat)", "pinch-off at\nthe drain end"),
             (5.5, r"(d) $V_{DS}>V_{DS}$(sat)", "pinch-off point P\nmoves towards S")]
    fig, ax = new(7.0, 3.55, xlim=(-0.9, 4 * 6.1 - 0.9), ylim=(-6.9, 3.4))
    Lw = 4.2          # channel length in drawing units
    a = 1.0
    for k, (VDS, title, sub) in enumerate(cases):
        x0 = k * 6.1
        # gates (p+) top and bottom, contacts S and D
        ax.add_patch(Rectangle((x0, a), Lw, 0.75, facecolor=GREY_FILL, edgecolor=INK, lw=0.9))
        ax.add_patch(Rectangle((x0, -a - 0.75), Lw, 0.75, facecolor=GREY_FILL, edgecolor=INK, lw=0.9))
        label(ax, x0 + Lw / 2, a + 0.37, r"p$^+$ gate", fs=7.5)
        label(ax, x0 + Lw / 2, -a - 0.37, r"p$^+$ gate", fs=7.5)
        ax.add_patch(Rectangle((x0 - 0.25, -a), 0.25, 2 * a, facecolor=INK, edgecolor=INK))
        ax.add_patch(Rectangle((x0 + Lw, -a), 0.25, 2 * a, facecolor=INK, edgecolor=INK))
        label(ax, x0 - 0.45, 0, "S", fs=9, fontweight="bold")
        label(ax, x0 + Lw + 0.45, 0, "D", fs=9, fontweight="bold")
        # channel body (n) white, depletion blue
        ax.add_patch(Rectangle((x0, -a), Lw, 2 * a, facecolor="white", edgecolor="none"))
        if VDS <= VDSsat(VGS) + 1e-9:
            xg, Vx, xd = profile(VDS, VGS)
            X = x0 + xg * Lw
            ax.fill_between(X, a - xd * a, a, color=BLUE_FILL, lw=0)
            ax.fill_between(X, -a, -a + xd * a, color=BLUE_FILL, lw=0)
            ax.plot(X, a - xd * a, color=BLUE, lw=1.0, ls=(0, (4, 2)))
            ax.plot(X, -a + xd * a, color=BLUE, lw=1.0, ls=(0, (4, 2)))
        else:
            dL = 0.17
            xg, Vx, xd = profile(VDSsat(VGS), VGS)
            Xp = x0 + xg * (1 - dL) * Lw
            xd_tail = np.linspace(1, 1, 2)
            ax.fill_between(Xp, a - xd * a, a, color=BLUE_FILL, lw=0)
            ax.fill_between(Xp, -a, -a + xd * a, color=BLUE_FILL, lw=0)
            ax.add_patch(Rectangle((x0 + (1 - dL) * Lw, -a), dL * Lw, 2 * a, facecolor=BLUE_FILL, edgecolor="none"))
            ax.plot(Xp, a - xd * a, color=BLUE, lw=1.0, ls=(0, (4, 2)))
            ax.plot(Xp, -a + xd * a, color=BLUE, lw=1.0, ls=(0, (4, 2)))
            ax.plot([x0 + (1 - dL) * Lw], [0], "o", color=RED, ms=3.5, zorder=6)
            label(ax, x0 + (1 - dL) * Lw - 0.05, 0.42, "P", fs=8, color=RED)
            hdim(ax, x0 + (1 - dL) * Lw, x0 + Lw, -1.22)
            label(ax, x0 + (1 - dL / 2) * Lw, -1.55, r"$\Delta L$", fs=8)
        ax.add_patch(Rectangle((x0, -a), Lw, 2 * a, facecolor="none", edgecolor=INK, lw=0.9))
        # neutral channel label
        if k < 3:
            label(ax, x0 + 0.62, 0, "n", fs=9, color=MUTED)
        label(ax, x0 + Lw / 2 + 0.2, 2.55, title, fs=8.5)
        label(ax, x0 + Lw / 2 + 0.2, 3.2 + 0.25, "", fs=8)
        label(ax, x0 + Lw / 2 + 0.2, -2.05, sub, fs=7.5, color=MUTED, va="top")
        # I-V mini plot (V_GS = 0)
        ox, oy = x0 + 0.2, -6.55
        sx, sy = 3.9 / 7.0, 3.0 / (ID_sat(VGS) * 1.12)
        Vp = np.linspace(0, VDSsat(VGS), 80)
        Vq = np.linspace(VDSsat(VGS), 7.0, 20)
        arrow(ax, ox, oy, ox + 4.3, oy, lw=0.9, ms=6)
        arrow(ax, ox, oy, ox, oy + 3.0, lw=0.9, ms=6)
        label(ax, ox + 4.45, oy, r"$V_{DS}$", ha="left", fs=8)
        label(ax, ox, oy + 3.2, r"$I_D$", fs=8)
        ax.plot(ox + sx * Vp, oy + sy * ID_nonsat(Vp, VGS), color=INK, lw=1.4)
        ax.plot(ox + sx * Vq, oy + sy * ID_sat(VGS) * np.ones_like(Vq), color=INK, lw=1.4)
        ax.plot([ox + sx * VDS], [oy + sy * (ID_nonsat(VDS, VGS) if VDS <= VDSsat(VGS) else ID_sat(VGS))], "o",
                color=BLUE, ms=4.5, zorder=6)
        vline(ax, ox + sx * VDSsat(VGS), oy, oy + sy * ID_sat(VGS), color=GRID)
        if k >= 2:
            label(ax, ox + sx * VDSsat(VGS), oy - 0.3, r"$V_{DS}$(sat)", fs=7)
    save(fig, "11_jfet_pinchoff")


# ---------- 2. JFET output and transfer characteristics (L15 Fig. 5) ----------
def jfet_chars():
    import matplotlib.pyplot as plt
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.9), gridspec_kw=dict(wspace=0.32))
    for a in (a1, a2):
        a.spines[["top", "right"]].set_visible(False)
        a.tick_params(labelsize=8)
        for s in a.spines.values(): s.set_color(INK)
    cols = [INK, BLUE, GREEN, PURPLE]
    for VGS, c in zip([0, -1, -2, -3], cols):
        vs = VDSsat(VGS)
        V = np.linspace(0, vs, 120)
        a1.plot(V, ID_nonsat(V, VGS), color=c, lw=1.5)
        Vq = np.linspace(vs, 9, 20)
        a1.plot(Vq, ID_sat(VGS) * np.ones_like(Vq), color=c, lw=1.5)
        a1.text(9.1, ID_sat(VGS) + (0.025 if VGS == -3 else 0), rf"$V_{{GS}}={VGS}$ V", fontsize=7.5, va="center", color=c)
    # dotted continuation of (15.8) beyond pinch-off at V_GS=0 (does not apply)
    Vc = np.linspace(VDSsat(0), 5.0, 40)
    uu = u(Vc, 0.0)
    a1.plot(Vc, ID_nonsat(Vc, 0.0), color=INK, lw=0.9, ls=":")
    # boundary V_DS(sat)
    Vg = np.linspace(0, VT + 0.0, 2)
    vg = np.linspace(VT, 0, 100)
    a1.plot(VDSsat(vg), ID_sat(vg), color=BLUE, lw=1.0, ls=(0, (4, 3)))
    a1.text(1.0, 0.62 * G0VP * 0.6, "", fontsize=8)
    a1.text(3.55, 0.45, r"$V_{DS}$(sat)", fontsize=7.5, color=BLUE, rotation=0, ha="left")
    a1.set_xlim(0, 12.8); a1.set_ylim(0, 0.75)
    a1.set_xlabel(r"$V_{DS}$ (V)", fontsize=9); a1.set_ylabel(r"$I_D$ (mA)", fontsize=9)
    a1.set_title("(a) output characteristics", fontsize=8.5, color=INK)
    a1.annotate("", xy=(0.15, 0.30), xytext=(0.15, 0.30))
    a1.text(7.2, ID_sat(0) + 0.045, r"$I_{DSS}$", fontsize=8, color=INK, ha="center")
    # transfer
    vg = np.linspace(VT, 0.45, 200)
    a2.plot(vg, ID_sat(vg), color=INK, lw=1.6, label=r"(15.9)")
    vsq = np.linspace(VT, 0.45, 100)
    IDSS = ID_sat(0.0)
    a2.plot(vsq, IDSS * (1 - vsq / VT) ** 2, color=RED, lw=1.1, ls=(0, (4, 3)), label=r"square law (15.10)")
    a2.axvspan(0.45 - 0.0, 0.62, color=RED_FILL)
    a2.set_xlim(-4.2, 0.62); a2.set_ylim(0, 1.0)
    a2.axvline(0.45, color=RED, lw=0.8, ls=":")
    a2.text(0.48, 0.55, "gate\nconducts", fontsize=7, color=RED, rotation=90, ha="center", va="center")
    a2.plot([VT], [0], "o", color=INK, ms=4)
    a2.text(VT + 0.05, 0.04, r"$V_T$", fontsize=8.5, ha="left")
    a2.plot([0], [IDSS], "o", color=INK, ms=4)
    a2.text(-0.12, IDSS + 0.05, r"$I_{DSS}$", fontsize=8.5, ha="right")
    gm = (G0VP / VP) * (1 - np.sqrt(Vbi / VP))      # 0.409 mA/V
    a2.plot([-1.0, 0.35], [IDSS - gm * 1.0, IDSS + gm * 0.35], color=GREEN, lw=0.9)
    a2.text(-1.0, 0.33, r"tangent at $V_{GS}=0$: slope $g_m$", fontsize=7.5, color=GREEN, ha="center")
    a2.set_xlabel(r"$V_{GS}$ (V)", fontsize=9); a2.set_ylabel(r"$I_D$(sat) (mA)", fontsize=9)
    a2.set_title("(b) transfer characteristic", fontsize=8.5, color=INK)
    a2.legend(frameon=False, fontsize=7.5, loc="upper left")
    save(fig, "11_jfet_chars")


# ---------- 3. MESFET cross-section and depletion/enhancement ----------
def mesfet_fig():
    """(a) pinch-off cross-section; (b),(c) layer thickness a compared with the zero-bias depletion width x_d0."""
    Vbi_m, VP_m = 0.818, 2.21            # Example 15.C(a): a = 0.40 um
    VT_m = Vbi_m - VP_m                  # -1.39 V
    VGS = 0.0                            # picture is the same for any V_GS > V_T (shown for V_GS = 0)
    VDSs = VGS - VT_m                    # 1.39 V
    Lw = 4.4
    xd0 = np.sqrt(Vbi_m / VP_m)          # x_d0/a = 0.61 for a = 0.40 um
    fig, ax = new(7.0, 3.5, xlim=(-1.0, 17.6), ylim=(-4.05, 2.35))

    def prof(VDS):
        V = np.linspace(0, VDS, 600)
        uu = lambda v: (Vbi_m - VGS + v) / VP_m
        FF = V - (2 / 3) * VP_m * (uu(V) ** 1.5 - uu(0) ** 1.5)
        xs = FF / FF[-1]
        xg = np.linspace(0, 1, 200)
        Vx = np.interp(xg, xs, V)
        return xg, np.minimum(np.sqrt(uu(Vx)), 1.0)

    # ---- (a)
    a = 2.0; x0 = 0.5; yt = 0.0
    substrate(ax, x0 - 0.9, yt - a - 0.85, Lw + 1.8, 0.85)
    label(ax, x0 + Lw / 2, yt - a - 0.43, "semi-insulating substrate", fs=7.5, bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.add_patch(Rectangle((x0 - 0.9, yt - a), Lw + 1.8, a, facecolor="white", edgecolor=INK, lw=0.9))
    ax.add_patch(Rectangle((x0 - 0.9, yt - a), 0.9, a, facecolor="#c9d6e4", edgecolor=INK, lw=0.9))
    ax.add_patch(Rectangle((x0 + Lw, yt - a), 0.9, a, facecolor="#c9d6e4", edgecolor=INK, lw=0.9))
    xg, xd = prof(VDSs)
    X = x0 + xg * Lw
    ax.fill_between(X, yt - a * xd, yt, color=BLUE_FILL, lw=0)
    ax.plot(X, yt - a * xd, color=BLUE, lw=1.1, ls=(0, (4, 2)))
    ax.add_patch(Rectangle((x0, yt), Lw, 0.45, facecolor="#d9c9a3", edgecolor=INK, lw=0.9))
    label(ax, x0 + Lw / 2, yt + 0.22, "gate (Schottky)", fs=7.5)
    label(ax, x0 - 0.45, yt + 0.4, "S", fs=9, fontweight="bold"); label(ax, x0 + Lw + 0.45, yt + 0.4, "D", fs=9, fontweight="bold")
    label(ax, x0 - 0.45, yt - a / 2, r"n$^+$", fs=7.5); label(ax, x0 + Lw + 0.45, yt - a / 2, r"n$^+$", fs=7.5)
    dim(ax, x0 + Lw + 1.1, yt - a, yt, "a", side="right", fs=8.5)
    label(ax, x0 + Lw * 0.52, yt - a * 0.30, r"depletion region, depth $x_d(x)$", fs=7.8, color=BLUE)
    xh = 0.12
    i = int(xh * 199)
    dim(ax, x0 + xh * Lw, yt - a, yt - a * xd[i], "", side="right")
    label(ax, x0 + xh * Lw + 0.15, yt - a * (1 + xd[i]) / 2, r"$h$", fs=8, ha="left", color=GREEN)
    arrow(ax, x0 + Lw * 0.28, yt - a * 0.92, x0 + Lw * 0.70, yt - a * 0.95, color=GREEN, lw=1.1)
    label(ax, x0 + Lw * 0.56, yt - a * 0.745, "electrons, S $\\rightarrow$ D", fs=7.3, color=GREEN, bbox=dict(fc="white", ec="none", pad=0.5))
    label(ax, x0 + Lw / 2 + 0.2, 1.55, r"(a) $V_{DS}=V_{DS}$(sat)", fs=8.2)
    label(ax, x0 + Lw / 2 + 0.2, 1.15, r"$x_d=a$ at the drain end: pinch-off", fs=7.5, color=BLUE)
    # ---- (b), (c)
    w = 6.4; hh = 1.45                                   # drawn thickness for a = 0.40 um
    for (xo, yo, a_rel, tt) in [(9.6, 0.3, 1.0, r"(b) $a>x_{d0}$: channel open at $V_{GS}=0$"),
                                (9.6, -2.75, 0.5, r"(c) $a<x_{d0}$: layer fully depleted at $V_{GS}=0$")]:
        hl = hh * a_rel
        xdd = hh * xd0
        substrate(ax, xo, yo - hl - 0.5, w, 0.5)
        ax.add_patch(Rectangle((xo, yo - hl), w, hl, facecolor="white", edgecolor=INK, lw=0.8))
        ax.add_patch(Rectangle((xo + 0.6, yo - min(xdd, hl)), w - 1.2, min(xdd, hl), facecolor=BLUE_FILL, edgecolor="none"))
        if xdd < hl:
            ax.plot([xo + 0.6, xo + w - 0.6], [yo - xdd, yo - xdd], color=BLUE, lw=1.0, ls=(0, (4, 2)))
            label(ax, xo + w - 0.7, yo - xdd + 0.02, r"$x_{d0}$", fs=7.5, color=BLUE, ha="right", va="top")
        else:
            label(ax, xo + w / 2, yo - hl / 2, r"$x_{d0}>a$: all of the layer is depleted", fs=7.5, color=BLUE)
        ax.add_patch(Rectangle((xo + 0.6, yo), w - 1.2, 0.34, facecolor="#d9c9a3", edgecolor=INK, lw=0.8))
        label(ax, xo + w / 2, yo + 0.17, "gate", fs=7)
        label(ax, xo + w / 2, yo + 0.7, tt, fs=7.8)
        dim(ax, xo + w + 0.25, yo - hl, yo, "a", side="right", fs=8)
    save(fig, "11_mesfet")


# ---------- 4. Heterojunction: before and after contact; modulation-doped AlGaAs/GaAs ----------
def hetero():
    chi1, Eg1, EcF1 = 3.75, 1.80, 0.03       # N+ AlGaAs: E_C - E_F = 0.03 eV
    chi2, Eg2, EcF2 = 4.07, 1.42, 0.71       # undoped GaAs: E_F near mid-gap
    dEc = chi2 - chi1                         # 0.32
    dEv = (Eg1 - Eg2) - dEc                   # 0.06
    fig, (aL, aR) = plt_pair(7.0, 3.3)
    # ---- (a) before contact. True energies below E_vac; drawn with an axis break between E_vac and the bands
    ax = aL
    ax.set_xlim(-0.3, 9.9); ax.set_ylim(-4.0, 0.85)

    def Y(E):                      # E in eV below E_vac (negative); axis break: 3.4 eV drawn as 1.0 eV
        return (E + 3.4) - 1.0 if E < -3.4 else E * (1.0 / 3.4)

    for (x0, x1, chi, Eg, EcF, name, col) in [(0.2, 3.7, chi1, Eg1, EcF1, "N$^+$ AlGaAs", RED_FILL),
                                               (6.0, 9.5, chi2, Eg2, EcF2, "undoped GaAs", GREEN_FILL)]:
        Ec = -chi; Ev = Ec - Eg; EF = Ec - EcF
        ax.fill_between([x0, x1], Y(Ev), Y(Ec), color=col, alpha=0.6, lw=0)
        ax.plot([x0, x1], [Y(Ec)] * 2, **BAND); ax.plot([x0, x1], [Y(Ev)] * 2, **BAND)
        ax.plot([x0, x1], [Y(EF)] * 2, color=RED, lw=1.3, ls=(0, (5, 3)))
        label(ax, (x0 + x1) / 2, Y(Ev) - 0.28, name, fs=8.5)
        ax.plot([x0, x1], [0.0, 0.0], color=MUTED, lw=1.0, ls=(0, (1, 2)))
    label(ax, 4.85, 0.3, r"$E_{vac}$ (common)", fs=8, color=MUTED)
    for x, chi, nm in [(2.9, chi1, 1), (8.7, chi2, 2)]:
        Ec = -chi
        arrow(ax, x, 0.0, x, Y(Ec), both=True, ms=6, lw=0.9)
        label(ax, x - 0.12, Y(Ec) / 2 - 0.35, r"$\chi_%d$" % nm, fs=8.5, ha="right")
        ax.plot([x - 0.18, x + 0.18], [Y(Ec) / 2 + 0.3 + 0.0, Y(Ec) / 2 + 0.3 + 0.12], color=INK, lw=0.8)
    for E in (-chi1, -chi1 - Eg1, -chi2, -chi2 - Eg2):
        ax.plot([3.7, 6.0], [Y(E)] * 2, color=GRID, lw=0.8, ls=(0, (3, 3)))
    arrow(ax, 4.85, Y(-chi1), 4.85, Y(-chi2), both=True, ms=5, lw=0.9)
    label(ax, 4.98, (Y(-chi1) + Y(-chi2)) / 2, r"$\Delta E_C$", fs=8, ha="left")
    arrow(ax, 4.85, Y(-chi2 - Eg2), 4.85, Y(-chi1 - Eg1), both=True, ms=5, lw=0.9)
    label(ax, 4.98, Y(-chi1 - Eg1) - 0.2, r"$\Delta E_V$", fs=8, ha="left", va="top")
    label(ax, 0.25, Y(-chi1 - EcF1) + 0.17, r"$E_F$", fs=8, color=RED, ha="left")
    label(ax, 9.58, Y(-chi2 - EcF2), r"$E_F$", fs=8, color=RED, ha="left")
    label(ax, 4.9, -3.82, r"$\Delta E_C=e(\chi_2-\chi_1)=0.32$ eV,   $\Delta E_V=\Delta E_{g}-\Delta E_C=0.06$ eV", fs=7.3)
    label(ax, -0.2, 0.78, "(a) before contact (axis break between $E_{vac}$ and the bands)", fs=8, ha="left")
    # ---- (b) in contact (energies relative to E_F = 0)
    ax = aR
    ax.set_xlim(-6.6, 8.9); ax.set_ylim(-2.75, 2.3)
    d, w = 2.2, 4.8                  # schematic widths
    Ec0 = -0.05                      # E_C(GaAs) just below E_F at the interface (well depth neglected in the text: ~0)
    b1 = Ec0 + dEc - EcF1            # bending on the AlGaAs side (0.24 eV)
    b2 = EcF2 - Ec0                  # bending on the GaAs side (0.76 eV)
    xa = np.linspace(-6.0, 0, 400)
    s = np.clip((xa + d) / d, 0, 1)
    Ec1 = EcF1 + b1 * s ** 2
    xb = np.linspace(0, 7.6, 400)
    t = np.clip(xb / w, 0, 1)
    Ec2 = Ec0 + b2 * (1 - (1 - t) ** 2)
    ax.fill_between(xa, Ec1 - Eg1, Ec1, where=(xa >= -d), color=RED_FILL, alpha=0.7, lw=0)
    ax.plot(xa, Ec1, **BAND); ax.plot(xa, Ec1 - Eg1, **BAND)
    ax.plot(xb, Ec2, **BAND); ax.plot(xb, Ec2 - Eg2, **BAND)
    ax.plot([0, 0], [Ec0, Ec0 + dEc], color=INK, lw=1.6)
    ax.plot([0, 0], [Ec0 - Eg2, Ec0 + dEc - Eg1], color=INK, lw=1.6)
    ax.plot([-6.0, 7.6], [0, 0], color=RED, lw=1.3, ls=(0, (5, 3)))
    label(ax, 7.9, 0.0, r"$E_F$", color=RED, ha="left", fs=8.5)
    # E_vac = E_C + chi is continuous (drawn with an axis break: offset 1.1 above E_C1, 1.1 + dEc above E_C2)
    off = 1.15
    ax.plot(xa, Ec1 + off, color=MUTED, lw=1.0, ls=(0, (2, 2)))
    ax.plot(xb, Ec2 + off + dEc, color=MUTED, lw=1.0, ls=(0, (2, 2)))
    label(ax, -6.0, 1.58, r"$E_{vac}$: continuous (axis break)", color=MUTED, fs=7.5, ha="left")
    # ionised donors
    for xx in np.linspace(-d + 0.3, -0.3, 4):
        label(ax, xx, -0.85 + 0.0, "+", fs=10, color=RED)
    label(ax, -d / 2 - 0.15, -1.25, "ionised\ndonors", fs=7.5, color=RED, va="top")
    # 2-DEG sliver (E_C below E_F)
    xs_ = np.linspace(0, 0.20, 30)
    Es = Ec0 + b2 * (1 - (1 - xs_ / w) ** 2)
    ax.fill_between(xs_, Es, 0, where=Es < 0, color=BLUE, alpha=0.9, lw=0)
    ax.annotate("2-DEG", xy=(0.1, -0.03), xytext=(2.3, -1.45), fontsize=8.5, color=BLUE,
                arrowprops=dict(arrowstyle="-|>", color=BLUE, lw=0.9))
    label(ax, 3.3, -1.95, r"$n_s$ ~ $10^{12}$ cm$^{-2}$, thickness $\approx10$ nm", fs=7.3, color=BLUE)
    label(ax, -0.3, 0.55, r"$\Delta E_C$", fs=8, ha="right")
    label(ax, -0.3, -1.95, r"$\Delta E_V$", fs=8, ha="right")
    ax.plot([5.5, 8.1], [EcF2, EcF2], color=GRID, lw=0.8, ls=(0, (3, 3)))
    arrow(ax, 7.3, 0, 7.3, EcF2, both=True, ms=5, lw=0.9)
    label(ax, 7.1, 0.36, r"$E_C-E_F$", fs=7.3, ha="right")
    label(ax, -5.9, 0.27, r"$E_C-E_F\approx0.03$ eV", fs=7.3, ha="left", color=MUTED)
    label(ax, -4.0, Ec1[0] - Eg1 - 0.2, "N$^+$ AlGaAs", fs=8.5)
    label(ax, 4.7, Ec2[-1] - Eg2 - 0.3, "undoped GaAs", fs=8.5)
    label(ax, -6.5, 2.2, "(b) in contact, equilibrium ($E_F$ flat)", fs=8, ha="left")
    save(fig, "11_hetero")


def plt_pair(w, h):
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(w, h), gridspec_kw=dict(width_ratios=[1, 1.2], wspace=0.04))
    fig.subplots_adjust(0.01, 0.03, 0.99, 0.97)
    for a in axs: a.axis("off")
    return fig, axs


# ---------- 5. HEMT threshold band diagram under the gate (L15 Fig. 10a) ----------
def hemt_threshold():
    phiB, VPh, dEc = 0.85, 1.19, 0.32
    VTh = phiB - dEc - VPh          # -0.66 V
    d = 1.0
    fig, ax = new(5.4, 3.1, xlim=(-1.9, 3.4), ylim=(-0.55, 2.2))
    y = np.linspace(0, d, 300)
    Ec1 = dEc + VPh * (1 - y / d) ** 2          # zero field at the heterojunction (no charge in the GaAs at threshold)
    ax.plot(y, Ec1, **BAND)
    ax.plot([d, 3.0], [0, 0], **BAND)
    ax.plot([d, d], [0, dEc], **BAND)
    ax.plot([0, 0], [-0.3, 2.0], color=INK, lw=0.8)
    EFg = -VTh        # 0.66: E_F of the gate lies e|V_T| above E_F of the semiconductor
    ax.plot([-1.3, 0], [EFg, EFg], color=RED, lw=1.3, ls=(0, (5, 3)))
    ax.plot([d, 3.0], [0, 0], color=RED, lw=1.3, ls=(0, (5, 3)))
    label(ax, -1.35, EFg, r"$E_F$ (gate)", color=RED, ha="right", fs=8.5)
    label(ax, 3.08, 0, r"$E_F$ (GaAs)", color=RED, ha="left", fs=8.5)
    dim(ax, -0.7, 0, EFg, r"$e|V_T|$", side="left", fs=8.5)
    dim(ax, -0.2, EFg, EFg + phiB, r"$e\phi_B$", side="left", fs=8.5)
    ax.plot([-0.35, d], [phiB + EFg] * 2, color=GRID, lw=0.8, ls=(0, (3, 3)))
    ax.plot([0, d + 0.45], [dEc] * 2, color=GRID, lw=0.8, ls=(0, (3, 3)))
    dim(ax, 0.55, dEc, EFg + phiB, r"$eV_P$", side="right", fs=8.5)
    dim(ax, d + 0.3, 0, dEc, r"$\Delta E_C$", side="right", fs=8.5)
    label(ax, 0.0, 2.1, "gate", fs=8.5, fontweight="bold")
    hdim(ax, 0, d, -0.18, "", fs=8)
    label(ax, 0.5, -0.38, r"depleted n-AlGaAs, thickness $d$", fs=8, color=BLUE)
    label(ax, 2.2, 0.75, "undoped\nGaAs", fs=8.5)
    label(ax, 2.2, 0.28, r"$E_C$(GaAs) $=E_F$", fs=7.5, color=MUTED)
    label(ax, 1.05, 1.95, r"$V_T=\phi_B-\Delta E_C/e-V_P$", fs=8.5, ha="left")
    label(ax, 1.05, 1.68, r"$=0.85-0.32-1.19=-0.66$ V", fs=8.5, ha="left")
    save(fig, "11_hemt_threshold")


# ---------- 6. HEMT layer cross-section (L15 Fig. 9) ----------
def hemt_xsec():
    fig, ax = new(6.2, 2.9, xlim=(-1.8, 10.2), ylim=(-4.4, 1.5))
    x0, x1 = 0.3, 8.9
    ax.add_patch(Rectangle((x0, -0.9), x1 - x0, 0.9, facecolor=RED_FILL, edgecolor=INK, lw=0.9))
    label(ax, 6.2, -0.45, r"n-AlGaAs: $N_d$, thickness $d$, fully depleted", fs=7.8,
          bbox=dict(facecolor=RED_FILL, edgecolor="none", pad=0.8))
    ax.add_patch(Rectangle((x0, -1.25), x1 - x0, 0.35, facecolor="#f3e8e0", edgecolor=INK, lw=0.9))
    label(ax, 6.2, -1.075, "undoped AlGaAs spacer", fs=7.3, bbox=dict(facecolor="#f3e8e0", edgecolor="none", pad=0.6))
    ax.add_patch(Rectangle((x0, -3.2), x1 - x0, 1.95, facecolor=GREEN_FILL, edgecolor=INK, lw=0.9))
    label(ax, 6.0, -2.75, "undoped GaAs (channel layer)", fs=8.2, bbox=dict(facecolor=GREEN_FILL, edgecolor="none", pad=0.8))
    substrate(ax, x0, -4.1, x1 - x0, 0.9)
    label(ax, 4.6, -3.65, "semi-insulating GaAs", fs=7.5, bbox=dict(facecolor="white", edgecolor="none", pad=1.2))
    for xs_ in (x0, x1 - 1.3):
        ax.add_patch(Rectangle((xs_, -2.3), 1.3, 2.3 + 0.35, facecolor="#c9d6e4", edgecolor=INK, lw=0.9))
    ax.add_patch(Rectangle((x0, 0.0), 1.3, 0.35, facecolor=INK, edgecolor=INK))
    ax.add_patch(Rectangle((x1 - 1.3, 0.0), 1.3, 0.35, facecolor=INK, edgecolor=INK))
    label(ax, x0 + 0.65, 0.8, "S", fs=9, fontweight="bold"); label(ax, x1 - 0.65, 0.8, "D", fs=9, fontweight="bold")
    label(ax, x0 + 0.65, -1.3, r"n$^+$", fs=7.5); label(ax, x1 - 0.65, -1.3, r"n$^+$", fs=7.5)
    ax.add_patch(Rectangle((3.2, 0.0), 2.4, 0.35, facecolor="#d9c9a3", edgecolor=INK, lw=0.9))
    label(ax, 4.4, 0.8, "G (Schottky)", fs=8.5, fontweight="bold")
    ax.plot([x0 + 1.3, x1 - 1.3], [-1.55, -1.55], color=BLUE, lw=2.2)
    for xx in np.linspace(x0 + 1.5, x1 - 1.5, 14):
        ax.plot([xx], [-1.55], "o", color=BLUE, ms=2.6)
    arrow(ax, 2.6, -1.9, 6.6, -1.9, color=BLUE, lw=1.2)
    label(ax, 4.6, -2.12, "2-DEG: electrons move S $\\rightarrow$ D, gate sets $n_s$", fs=7.8, color=BLUE, va="top")
    dim(ax, 9.25, -0.9, 0, "$d$", side="right", fs=8.5)
    arrow(ax, -0.9, 0.0, -0.9, -1.5, color=INK, lw=0.9, ms=7)
    label(ax, -0.9, 0.25, "$y$", fs=9)
    save(fig, "11_hemt_xsec")


if __name__ == "__main__":
    jfet_pinchoff(); jfet_chars(); mesfet_fig(); hetero(); hemt_threshold(); hemt_xsec()
