"""Figures for note 12 (BJT and HBT). Run: py -3.13 12_figs.py

Lecture 16 conventions: npn transistor, x increases emitter -> collector, neutral base 0 < x < W_B.
Active mode: V_BE > 0 (EB forward) and V_CB > 0 (BC REVERSE).
Physics checklist for the band diagrams (E_C(x) = electron energy, E_F drawn in every neutral region):
  * E_F(base) = E_F(emitter) - eV_BE ;  E_F(collector) = E_F(base) - eV_CB   (side biased positive goes DOWN)
  * EB step in E_C  = e(V_bi,E - V_BE)  (smaller than at equilibrium);  BC step = e(V_bi,C + V_CB)  (LARGER than at equilibrium)
  * depletion region extends mainly into the lighter side: emitter depletion mostly in the base, BC depletion mostly in the collector
  * each depletion region: two parabolas with equal slope at the metallurgical junction; potential drop on each side
    proportional to its depletion width w_l/(w_l+w_r) (same rule as figs/06)
"""
from diag import *

KT = 0.0259
Eg = 1.12
EcF_E, EFV_B, EcF_C = 0.09, 0.21, 0.32           # E_C-E_F (emitter), E_F-E_V (base), E_C-E_F (collector), in eV
VBI_E = Eg - EcF_E - EFV_B                        # 0.82 eV  (lecture: 0.81)
VBI_C = Eg - EFV_B - EcF_C                        # 0.59 eV  (lecture: 0.58)


def junction(x, xj, wl, wr, EL, ER):
    """E(x) across an abrupt junction at xj: left level EL, right level ER, depletion widths wl, wr."""
    dE = ER - EL
    dl = dE * wl / (wl + wr)
    out = np.where(x < xj - wl, EL, np.where(x > xj + wr, ER, np.nan))
    m1 = (x >= xj - wl) & (x <= xj)
    out[m1] = EL + dl * ((x[m1] - (xj - wl)) / wl) ** 2
    m2 = (x > xj) & (x <= xj + wr)
    out[m2] = ER - (dE - dl) * ((xj + wr - x[m2]) / wr) ** 2
    return out


def npn_bands(VBE, VCB, xj=4.0, xl=-3.2, xr=8.2, scale=1.0, split=6.0):
    """Return dict with x, Ec, Ev, levels and depletion edges for the npn transistor (energies in eV, E_F(emitter)=0)."""
    EcE = EcF_E
    EcB = -VBE + (Eg - EFV_B)
    EcC = -VBE - VCB + EcF_C
    dEB = max(VBI_E - VBE, 0.05)
    dBC = max(VBI_C + VCB, 0.05)
    wEB = 1.15 * scale * np.sqrt(dEB / VBI_E)
    wBC = 2.1 * scale * np.sqrt(dBC / VBI_C)
    e1, e2 = wEB / (1 + split), wEB * split / (1 + split)           # emitter side (heavy) : base side (light)
    c1, c2 = wBC / (1 + split), wBC * split / (1 + split)           # base side : collector side (light)
    x = np.linspace(xl, xr, 1400)
    # build E_C: emitter -> EB junction at 0 -> base -> BC junction at xj -> collector
    Ec = np.empty_like(x)
    left = x < xj / 2
    Ec[left] = junction(x[left], 0.0, e1, e2, EcE, EcB)
    Ec[~left] = junction(x[~left], xj, c1, c2, EcB, EcC)
    return dict(x=x, Ec=Ec, Ev=Ec - Eg, EcE=EcE, EcB=EcB, EcC=EcC, EFE=0.0, EFB=-VBE, EFC=-VBE - VCB,
                e1=e1, e2=e2, c1=c1, c2=c2, xj=xj, xl=xl, xr=xr)


def draw_bands(ax, b, labels=True, fs=8):
    x, xj = b["x"], b["xj"]
    # depletion shading
    for (a, c) in [(-b["e1"], b["e2"]), (xj - b["c1"], xj + b["c2"])]:
        yl = ax.get_ylim(); shade(ax, a, c, yl[0], yl[1], BLUE_FILL)
    ax.plot(x, b["Ec"], **BAND); ax.plot(x, b["Ev"], **BAND)


# ---------- 1. npn band diagram: equilibrium and active mode (L16 Figs. 2b and 3b) ----------
def npn_bands_fig():
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 1, figsize=(6.8, 5.6), gridspec_kw=dict(hspace=0.04))
    fig.subplots_adjust(0.01, 0.01, 0.99, 0.985)
    for ax, (VBE, VCB, title) in zip(axs, [(0.0, 0.0, "(a) equilibrium"),
                                          (0.5, 1.0, r"(b) active mode: $V_{BE}=0.5$ V (EB forward), $V_{CB}=1.0$ V (BC reverse)")]):
        ax.axis("off")
        ax.set_xlim(-4.3, 12.6); ax.set_ylim(-2.75, 2.2)
        b = npn_bands(VBE, VCB, xj=5.4, xl=-3.4, xr=11.0, scale=1.0)
        x, xj = b["x"], b["xj"]
        draw_bands(ax, b)
        mid_base = (b["e2"] + xj - b["c1"]) / 2
        if VBE == 0 and VCB == 0:
            ax.plot([b["xl"], b["xr"]], [0, 0], color=RED, lw=1.3, ls=(0, (5, 3)))
            label(ax, b["xr"] + 0.12, 0.0, r"$E_F$", color=RED, ha="left", fs=8.5)
        else:
            for (a, c, y) in [(b["xl"], -b["e1"], b["EFE"]), (b["e2"], xj - b["c1"], b["EFB"]), (xj + b["c2"], b["xr"], b["EFC"])]:
                ax.plot([a, c], [y, y], color=RED, lw=1.3, ls=(0, (5, 3)))
            label(ax, b["xl"] - 0.1, b["EFE"], r"$E_F$ (emitter)", color=RED, ha="right", fs=7.5)
            label(ax, b["e2"] + 0.1, b["EFB"] + 0.1, r"$E_F$ (base)", color=RED, fs=7.5, va="bottom", ha="left")
            label(ax, b["xr"] + 0.12, b["EFC"], r"$E_F$ (collector)", color=RED, ha="left", fs=7.5)
            ax.plot([-b["e1"], xj - b["c1"] - 0.2], [0, 0], color=GRID, lw=0.8, ls=(0, (2, 3)))
            xa = mid_base + 0.9
            arrow(ax, xa, 0, xa, b["EFB"], both=True, ms=6, lw=1.0)
            label(ax, xa + 0.12, b["EFB"] / 2, r"$eV_{BE}$", ha="left", fs=8)
            ax.plot([xj + 0.1, b["xr"] - 0.6], [b["EFB"]] * 2, color=GRID, lw=0.8, ls=(0, (2, 3)))
            xb2 = b["xr"] - 0.6
            arrow(ax, xb2, b["EFB"], xb2, b["EFC"], both=True, ms=6, lw=1.0)
            label(ax, xb2 + 0.12, (b["EFB"] + b["EFC"]) / 2, r"$eV_{CB}$", ha="left", fs=8)
        # junction steps in E_C
        ax.plot([-b["e1"] - 0.2, b["e2"] + 1.4], [b["EcE"]] * 2, color=GRID, lw=0.8, ls=(0, (2, 3)))
        xs1 = b["e2"] + 1.1
        arrow(ax, xs1, b["EcE"], xs1, b["EcB"], both=True, ms=6, lw=1.0)
        label(ax, xs1 + 0.12, (b["EcE"] + b["EcB"]) / 2 - 0.05, r"$eV_{bi,E}$" if VBE == 0 else r"$e(V_{bi,E}-V_{BE})$", ha="left", fs=7.5)
        ax.plot([xj - b["c1"] - 0.5, xj + b["c2"] + 0.9], [b["EcC"]] * 2, color=GRID, lw=0.8, ls=(0, (2, 3)))
        xs2 = xj + b["c2"] + 0.7
        arrow(ax, xs2, b["EcC"], xs2, b["EcB"], both=True, ms=6, lw=1.0)
        label(ax, xs2 + 0.12, (b["EcB"] + b["EcC"]) / 2 + 0.0, r"$eV_{bi,C}$" if VBE == 0 else r"$e(V_{bi,C}+V_{CB})$", ha="left", fs=7.5)
        ax.plot([xj - b["c1"], xs2 + 0.1], [b["EcB"]] * 2, color=GRID, lw=0.8, ls=(0, (2, 3)))
        # names
        label(ax, -1.8, 1.55, r"emitter (n$^+$)", fs=8)
        label(ax, mid_base, 1.55, "base (p)", fs=8)
        label(ax, xj + b["c2"] + 1.8, 1.55, "collector (n)", fs=8)
        label(ax, -4.25, 2.02, title, fs=8.3, ha="left", fontweight="bold")
        label(ax, b["xl"] - 0.1, b["EcE"] + 0.2, r"$E_C$", ha="right", fs=8)
        label(ax, b["xl"] - 0.1, b["EcE"] - Eg + 0.0, r"$E_V$", ha="right", fs=8)
        if VBE:
            Eoff = b["Ec"] + 0.13
            msk = (x > -2.4) & (x < xj + b["c2"] + 0.1)
            ax.plot(x[msk], Eoff[msk], color=BLUE, lw=1.4)
            arrow(ax, x[msk][-8], Eoff[msk][-8], x[msk][-1], Eoff[msk][-1], color=BLUE, lw=1.4, ms=8)
            for xx in (-2.2, -1.6): ax.plot([xx], [b["EcE"] + 0.13], "o", color=BLUE, ms=3.2)
            label(ax, -0.3, b["EcE"] + 0.55, "1 injection", fs=7.5, color=BLUE, ha="right")
            label(ax, mid_base, b["EcB"] + 0.42, "2 diffusion", fs=7.5, color=BLUE)
            label(ax, xj + 0.55, b["EcB"] + 0.62, "3 collection", fs=7.5, color=BLUE, ha="left")
            # hole back-injection into the emitter (I_Ep), drawn along E_V
            mh = (x > -2.6) & (x < mid_base)
            ax.plot(x[mh], b["Ev"][mh] - 0.13, color=PURPLE, lw=1.3)
            arrow(ax, x[mh][8], b["Ev"][mh][8] - 0.13, x[mh][0], b["Ev"][mh][0] - 0.13, color=PURPLE, lw=1.3, ms=8)
            label(ax, -1.3, b["EcE"] - Eg - 0.42, r"$I_{Ep}$: holes into the emitter", fs=7.5, color=PURPLE, ha="center")
            hdim(ax, b["e2"], xj - b["c1"], -2.55, r"neutral base, width $W_B$", fs=8, above=False, off=0.0)
    save(fig, "12_npn_bands")


def plt_pair(w, h):
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(w, h), gridspec_kw=dict(wspace=0.03))
    fig.subplots_adjust(0.01, 0.03, 0.99, 0.97)
    for a in axs: a.axis("off")
    return fig, axs


# ---------- 2. HBT band diagram (npn, N-AlGaAs emitter / p+ GaAs base / n GaAs collector), active mode ----------
def hbt_bands():
    Eg1, Eg2 = 1.80, 1.42                    # AlGaAs (30 % Al), GaAs
    dEg = Eg1 - Eg2                          # 0.38
    dEc, dEv = 2 * dEg / 3, dEg / 3          # 0.25, 0.13  (measured split, 2/3 : 1/3)
    EcF_E, EFV_B, EcF_C = 0.06, 0.05, 0.10
    VBE, VCB = 1.0, 1.0
    EcE = EcF_E
    EcB = -VBE + (Eg2 - EFV_B)
    EcC = -VBE - VCB + EcF_C
    b12 = EcB - EcE + dEc                    # total bending at the EB junction (E_C1(0)-E_C^E) + (E_C^B-E_C2(0))
    split = 6.0                              # emitter (lighter) takes most of the bending
    e1, e2 = 1.7, 0.3
    b1 = b12 * split / (1 + split); b2 = b12 - b1
    xj, c1, c2 = 3.4, 0.15, 1.7
    x = np.linspace(-3.2, 6.6, 1600)
    Ec = np.empty_like(x)
    for i, xx in enumerate(x):
        if xx < -e1: Ec[i] = EcE
        elif xx <= 0: Ec[i] = EcE + b1 * ((xx + e1) / e1) ** 2
        elif xx <= e2: Ec[i] = (EcE + b1 - dEc) + (EcB - b2 - (EcE + b1 - dEc)) * 0 + 0   # placeholder, overwritten below
        else: Ec[i] = EcB
    # base side of EB junction: from E_C2(0) = E_C^E + b1 - dEc  up/down to E_C^B with zero slope at x = e2
    for i, xx in enumerate(x):
        if 0 < xx <= e2:
            Ec[i] = EcB - b2 * ((e2 - xx) / e2) ** 2
    # BC junction
    m = x > xj - c1
    Ec[m] = junction(x[m], xj, c1, c2, EcB, EcC)
    Ev = np.where(x <= 0, Ec - Eg1, Ec - Eg2)
    fig, ax = new(6.8, 3.7, xlim=(-4.8, 8.6), ylim=(-3.55, 2.2))
    shade(ax, -e1, e2, -3.5, 2.1, BLUE_FILL); shade(ax, xj - c1, xj + c2, -3.5, 2.1, BLUE_FILL)
    ax.plot(x[x <= 0], Ec[x <= 0], **BAND); ax.plot(x[x > 0], Ec[x > 0], **BAND)
    ax.plot(x[x <= 0], Ev[x <= 0], **BAND); ax.plot(x[x > 0], Ev[x > 0], **BAND)
    ax.plot([0, 0], [Ec[x <= 0][-1], Ec[x > 0][0]], **BAND)
    ax.plot([0, 0], [Ev[x <= 0][-1], Ev[x > 0][0]], **BAND)
    EFE, EFB, EFC = 0.0, -VBE, -VBE - VCB
    for (a, c, y) in [(-3.2, -e1, EFE), (e2, xj - c1, EFB), (xj + c2, 6.6, EFC)]:
        ax.plot([a, c], [y, y], color=RED, lw=1.3, ls=(0, (5, 3)))
    label(ax, -3.3, EFE - 0.12, r"$E_F$", color=RED, ha="right", fs=8.5)
    label(ax, 1.1, EFB + 0.17, r"$E_F$", color=RED, fs=8.5)
    label(ax, 6.75, EFC, r"$E_F$", color=RED, ha="left", fs=8.5)
    ax.plot([-e1, xj], [0, 0], color=GRID, lw=0.8, ls=(0, (2, 3)))
    arrow(ax, 2.3, 0, 2.3, EFB, both=True, ms=6, lw=1.0)
    label(ax, 2.42, EFB / 2, r"$eV_{BE}$", ha="left", fs=8)
    ax.plot([e2, 6.0], [EFB, EFB], color=GRID, lw=0.8, ls=(0, (2, 3)))
    arrow(ax, 6.0, EFB, 6.0, EFC, both=True, ms=6, lw=1.0)
    label(ax, 6.12, (EFB + EFC) / 2, r"$eV_{CB}$", ha="left", fs=8)
    # band-edge offsets at the EB heterojunction
    E1 = Ec[x <= 0][-1]; E2 = Ec[x > 0][0]
    arrow(ax, 0.55, E2, 0.55, E1, both=True, ms=5, lw=0.9)
    label(ax, 0.68, (E1 + E2) / 2 + 0.3, r"$\Delta E_C\approx\frac{2}{3}\Delta E_g$", ha="left", fs=7.5)
    V1 = Ev[x <= 0][-1]; V2 = Ev[x > 0][0]
    arrow(ax, 0.55, V1, 0.55, V2, both=True, ms=5, lw=0.9)
    label(ax, 0.68, (V1 + V2) / 2 - 0.3, r"$\Delta E_V\approx\frac{1}{3}\Delta E_g$", ha="left", fs=7.5)
    # carriers
    xs = x[(x > -3.0) & (x < xj + c2 + 0.1)]
    ys = np.interp(xs, x, Ec) + 0.13
    ax.plot(xs, ys, color=BLUE, lw=1.4)
    arrow(ax, xs[-6], ys[-6], xs[-1], ys[-1], color=BLUE, lw=1.4, ms=8)
    for xx in (-2.8, -2.2): ax.plot([xx], [np.interp(xx, x, Ec) + 0.13], "o", color=BLUE, ms=3.2)
    label(ax, -1.9, EcE + 0.5, "electrons injected,\nbarrier unchanged", fs=7.5, color=BLUE)
    # holes blocked: path along E_V from the base towards the emitter, stopped at the step
    xh = x[(x > 0.05) & (x < 1.9)]
    yh = np.interp(xh, x, Ev) - 0.13
    ax.plot(xh, yh, color=PURPLE, lw=1.3)
    arrow(ax, xh[-5], yh[-5], xh[0], yh[0], color=PURPLE, lw=1.3, ms=8)
    xl2 = x[(x > -1.2) & (x <= 0)]
    ax.plot(xl2, np.interp(xl2, x, Ev) - 0.13, color=PURPLE, lw=1.3, ls=(0, (2, 2)))
    ax.plot([-0.5], [np.interp(-0.5, x, Ev) - 0.13], marker="x", color=PURPLE, ms=7, mew=1.8)
    label(ax, -1.2, np.interp(-1.2, x, Ev) - 0.72, "holes blocked: barrier\nhigher by $\\Delta E_g$", fs=7.5, color=PURPLE, ha="center")
    label(ax, -1.9, 1.5, "emitter N-AlGaAs (wide gap)", fs=8)
    label(ax, 2.2, 1.5, "base p$^+$-GaAs", fs=8)
    label(ax, 5.6, 1.5, "collector n-GaAs", fs=8)
    label(ax, -3.3, EcE + 0.2, r"$E_C$", ha="right", fs=8)
    label(ax, -3.3, EcE - Eg1, r"$E_V$", ha="right", fs=8)
    hdim(ax, e2, xj - c1, -3.38, r"neutral base", fs=8, above=False, off=0.0)
    save(fig, "12_hbt_bands")


# ---------- 3. Minority-carrier densities in E, B, C (L16 Fig. 4), active mode ----------
def profiles():
    fig, ax = new(6.8, 2.9, xlim=(-6.3, 10.2), ylim=(-0.75, 2.05))
    xe, x0, xW, xc = -0.5, 0.0, 4.0, 4.5       # emitter edge, base edges, collector edge (depletion shaded)
    shade(ax, xe, x0 + 0.0, -0.2, 1.75, BLUE_FILL); shade(ax, xW, xc, -0.2, 1.75, BLUE_FILL)
    ax.plot([-6.0, 10.0], [0, 0], color=GRID, lw=0.9)
    # emitter: holes, excess decays as exp((x - xe)/L_E) towards -x
    LE = 1.5
    x = np.linspace(-6.0, xe, 200)
    p0E = 0.07
    ax.plot(x, p0E + (1.0 - p0E) * np.exp((x - xe) / LE), color=PURPLE, lw=1.8)
    ax.plot([-6.0, xe], [p0E, p0E], color=PURPLE, lw=0.9, ls=(0, (3, 3)))
    label(ax, -6.1, p0E + 0.0, r"$p_{0,E}$", fs=8, color=PURPLE, ha="right")
    label(ax, -3.6, 1.07, r"$p_E(x)$: excess decays over $L_E$", fs=8, color=PURPLE)
    label(ax, -3.4, 1.38, "emitter (n$^+$)", fs=8.5)
    # base: electrons, straight line n_B(0) -> ~0
    ax.plot([x0, xW], [1.35, 0.0], color=BLUE, lw=1.8)
    ax.plot([xe + 0.0, x0], [1.35, 1.35], color=BLUE, lw=1.0, alpha=0)
    ax.plot([x0, xW], [0.06, 0.06], color=BLUE, lw=0.9, ls=(0, (3, 3)))
    label(ax, 2.2, 1.42, "base (p)", fs=8.5)
    label(ax, 0.1, 1.55 + 0.2, r"$n_B(0)=n_{0,B}e^{eV_{BE}/k_BT}$", fs=8, color=BLUE, ha="left")
    label(ax, 1.7, 1.0, r"$n_B(x)\approx n_B(0)\,(1-x/W_B)$", fs=8, color=BLUE, ha="left")
    label(ax, 1.4, 0.12, r"$n_{0,B}$", fs=7.5, color=BLUE, ha="center", va="bottom")
    hdim(ax, x0, xW, -0.45, "$W_B$ much less than $L_B$", fs=8.3, above=True, off=0.04)
    label(ax, 0.0, -0.62 - 0.0, "0", fs=8); label(ax, xW, -0.62, r"$W_B$", fs=8)
    # collector: holes, below p_0,C near the reverse-biased junction
    LC = 1.8
    x = np.linspace(xc, 10.0, 200)
    p0C = 0.35
    ax.plot(x, p0C * (1 - np.exp(-(x - xc) / LC)), color=PURPLE, lw=1.8)
    ax.plot([xc, 10.0], [p0C, p0C], color=PURPLE, lw=0.9, ls=(0, (3, 3)))
    label(ax, 10.1, p0C, r"$p_{0,C}$", fs=8, color=PURPLE, ha="left")
    label(ax, 7.4, 0.77, r"$p_C(x)<p_{0,C}$" "\n" r"near the BC junction", fs=8, color=PURPLE)
    label(ax, 7.4, 1.38, "collector (n)", fs=8.5)
    label(ax, -0.25, -0.3, "", fs=7)
    label(ax, xe / 2 - 0.0, 1.88, "EB", fs=7.5, color=BLUE)
    label(ax, (xW + xc) / 2, 1.88, "BC", fs=7.5, color=BLUE)
    save(fig, "12_profiles")


# ---------- 4. Four modes of operation: bands and n_B(x) (L16 Fig. 5) ----------
def modes():
    import matplotlib.pyplot as plt
    modes = [("active", 0.5, 1.0, "F", "R"), ("saturation", 0.5, -0.45, "F", "F"),
             ("cut-off", -0.5, 1.0, "R", "R"), ("inverse active", -0.5, -0.45, "R", "F")]
    fig = plt.figure(figsize=(7.0, 3.9))
    gs = fig.add_gridspec(2, 4, height_ratios=[1.35, 1], wspace=0.06, hspace=0.12, left=0.01, right=0.99, top=0.95, bottom=0.04)
    for k, (name, VBE, VCB, fe, fc) in enumerate(modes):
        ax = fig.add_subplot(gs[0, k]); ax.axis("off")
        b = npn_bands(VBE, VCB, xj=3.0, xl=-1.9, xr=5.6, scale=0.55)
        ax.set_xlim(-2.0, 5.9); ax.set_ylim(-2.55, 2.5)
        draw_bands(ax, b)
        x, xj = b["x"], b["xj"]
        for (a, c, y) in [(b["xl"], -b["e1"], b["EFE"]), (b["e2"], xj - b["c1"], b["EFB"]), (xj + b["c2"], b["xr"], b["EFC"])]:
            ax.plot([a, c], [y, y], color=RED, lw=1.1, ls=(0, (5, 3)))
        label(ax, 1.5, 2.36, name, fs=8.5, fontweight="bold")
        label(ax, -0.0, b["EcB"] + 0.35 if fe == "R" else b["EcB"] + 0.35, "", fs=7)
        # F / R markers
        label(ax, 0.0, -2.4, fe, fs=8.5, color=GREEN if fe == "F" else RED, fontweight="bold")
        label(ax, xj, -2.4, fc, fs=8.5, color=GREEN if fc == "F" else RED, fontweight="bold")
        label(ax, -1.2, 2.05, "E", fs=8, color=MUTED); label(ax, (b["e2"] + xj - b["c1"]) / 2, 2.05, "B", fs=8, color=MUTED)
        label(ax, xj + 2.1, 2.05, "C", fs=8, color=MUTED)
        # injection arrows
        ytop = b["EcB"] + 0.32
        if fe == "F":
            arrow(ax, -0.9, b["EcE"] + 0.3, 0.9, ytop, color=BLUE, lw=1.3, ms=8)
        if fc == "F":
            arrow(ax, xj + 1.2, b["EcC"] + 0.3, xj - 0.9, ytop, color=BLUE, lw=1.3, ms=8)
        if name == "active":
            arrow(ax, 1.0, b["EcB"] + 0.28, xj + b["c2"] * 0.9, b["EcC"] + 0.25, color=BLUE, lw=1.3, ms=8)
        if name == "inverse active":
            arrow(ax, 1.9, b["EcB"] + 0.3, -0.9, b["EcE"] + 0.28, color=BLUE, lw=1.3, ms=8)
        # profile
        bx = fig.add_subplot(gs[1, k]); bx.axis("off")
        bx.set_xlim(-0.5, 4.2); bx.set_ylim(-0.25, 1.35)
        arrow(bx, -0.2, 0, 4.0, 0, lw=0.9, ms=6)
        arrow(bx, 0.0, -0.1, 0.0, 1.25, lw=0.9, ms=6)
        vE = np.exp(VBE / KT); vC = np.exp(-VCB / KT)
        mx = max(vE, vC)
        nE = vE / mx if mx > 1e4 else 0.0
        nC = vC / mx if mx > 1e4 else 0.0
        bx.plot([0.0, 3.6], [nE, nC], color=BLUE, lw=1.8)
        bx.plot([0.0, 3.6], [0.05, 0.05], color=MUTED, lw=0.8, ls=(0, (3, 3)))
        label(bx, 3.9, 1.25, r"$n_B$", fs=8, ha="left")
        label(bx, 0.0, -0.2, "0", fs=7.5); label(bx, 3.6, -0.2, r"$W_B$", fs=7.5)
        if nE == 0 and nC == 0:
            label(bx, 1.8, 0.28, r"$\approx0$ at both edges", fs=7.5, color=BLUE)
        label(bx, 3.95, 0.12, r"$n_{0,B}$", fs=7, color=MUTED, ha="left", va="bottom")
    save(fig, "12_modes")


# ---------- 5. Common-emitter output characteristics (L16 Fig. 6), Ebers-Moll + Early effect ----------
def ce_chars():
    import matplotlib.pyplot as plt
    IS, bF, bR, VA = 8.4e-14, 133.0, 5.0, 80.0     # beta_0 = 133 (extrapolated to V_CE = 0): beta = 143 at V_CB = 5 V

    def IC(VBE, VCE):
        VBC = VBE - VCE
        i = IS * (np.exp(VBE / KT) - np.exp(VBC / KT)) - (IS / bR) * (np.exp(VBC / KT) - 1)
        return i * (1 + max(VCE, 0) / VA)

    def IBf(VBE, VCE):
        VBC = VBE - VCE
        return (IS / bF) * (np.exp(VBE / KT) - 1) + (IS / bR) * (np.exp(VBC / KT) - 1)

    def solve(IB, VCE):
        lo, hi = 0.2, 0.9
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if IBf(mid, VCE) > IB: hi = mid
            else: lo = mid
        return 0.5 * (lo + hi)

    IBs = [5e-6, 10e-6, 15e-6, 20e-6, 25e-6]
    cols = [INK, BLUE, GREEN, PURPLE, RED]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.9), gridspec_kw=dict(wspace=0.28, width_ratios=[1, 1.35]))
    for a in (a1, a2):
        a.spines[["top", "right"]].set_visible(False); a.tick_params(labelsize=8)
    for IB, c in zip(IBs, cols):
        V1 = np.linspace(0.02, 1.2, 120)
        a1.plot(V1, [IC(solve(IB, v), v) * 1e3 for v in V1], color=c, lw=1.5)
        V2 = np.linspace(0.02, 10, 200)
        a2.plot(V2, [IC(solve(IB, v), v) * 1e3 for v in V2], color=c, lw=1.5)
        a2.text(10.15, IC(solve(IB, 10), 10) * 1e3, f"$I_B={IB*1e6:.0f}\\ \\mu$A", fontsize=7.5, va="center", color=c)
    VBEtyp = solve(15e-6, 2.0)
    a1.axvline(VBEtyp, color=MUTED, lw=1.0, ls=(0, (4, 3)))
    a1.axvspan(0, VBEtyp, color=RED_FILL, alpha=0.6, lw=0)
    a1.text(VBEtyp / 2, 3.45, "saturation", fontsize=8, ha="center", color=RED)
    a1.text(VBEtyp + 0.03, 3.45, "active", fontsize=8, ha="left", color=GREEN)
    a1.text(VBEtyp + 0.02, 0.15, r"$V_{CE}=V_{BE}$", fontsize=7.5, color=MUTED)
    a1.set_xlim(0, 1.2); a1.set_ylim(0, 3.75)
    a1.set_xlabel(r"$V_{CE}$ (V)", fontsize=9); a1.set_ylabel(r"$I_C$ (mA)", fontsize=9)
    a1.set_title("(a) saturation knee (expanded)", fontsize=8.5)
    a2.set_xlim(0, 12.8); a2.set_ylim(0, 3.75)
    a2.set_xlabel(r"$V_{CE}$ (V)", fontsize=9); a2.set_ylabel(r"$I_C$ (mA)", fontsize=9)
    a2.set_title(r"(b) $I_C\approx\beta\,I_B$, slightly rising (Early effect)", fontsize=8.5)
    a2.text(0.3, 0.12, "cut-off: $I_B=0$", fontsize=7.5, color=MUTED)
    a2.axvspan(0, 0.6, color=RED_FILL, alpha=0.6, lw=0)
    save(fig, "12_ce_chars")


# ---------- 6. Early effect: base-width modulation and extrapolation to -V_A (L16 Fig. 7) ----------
def early():
    import matplotlib.pyplot as plt
    fig = plt.figure(figsize=(7.0, 2.8))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.15], wspace=0.12, left=0.01, right=0.99, top=0.95, bottom=0.04)
    ax = fig.add_subplot(gs[0]); ax.axis("off")
    ax.set_xlim(-0.5, 7.2); ax.set_ylim(-0.9, 3.3)
    # n_B profiles for two V_CB: same n_B(0), narrower base at larger V_CB -> steeper
    x0 = 0.0; W1, W2 = 4.8, 4.35
    shade(ax, -0.45, 0.0, -0.1, 2.4, BLUE_FILL)
    shade(ax, W2, 6.6, -0.1, 2.4, BLUE_FILL, alpha=1.0)
    shade(ax, W1, W2, -0.1, 2.4, "#bcd5ee")
    ax.plot([-0.5, 6.8], [0, 0], color=GRID, lw=0.9)
    ax.plot([x0, W1], [2.0, 0.0], color=BLUE, lw=1.6, ls=(0, (4, 2)))
    ax.plot([x0, W2], [2.0, 0.0], color=RED, lw=1.8)
    label(ax, 2.0, 2.65, r"$n_B(0)$ fixed by $V_{BE}$", fs=8, color=INK)
    for yy, tt in [(2.2, r"larger $V_{CB}$:"), (1.95, r"$W_B$ smaller,"), (1.7, "gradient steeper,"), (1.45, r"so $I_C$ larger")]:
        label(ax, 2.1, yy, tt, fs=7.6, color=RED, ha="left")
    label(ax, 0.0, -0.32, "0", fs=8); label(ax, W2, -0.32, r"$W_B$", fs=8, color=RED); label(ax, W1 + 0.35, -0.32, r"$W_B$ (smaller $V_{CB}$)", fs=7.2, color=BLUE, ha="left")
    label(ax, 6.2, 1.6, "BC depletion\nregion", fs=7.5, color=BLUE)
    label(ax, 3.0, 2.95, "(a) base-width modulation", fs=8.5)
    # (b)
    bx = fig.add_subplot(gs[1])
    bx.spines[["top", "right"]].set_visible(False); bx.tick_params(labelsize=8)
    bx.spines["bottom"].set_position(("data", 0)); bx.spines["left"].set_position(("data", 0))
    IBs = [10e-6, 20e-6, 30e-6]
    beta0, VA = 133.0, 80.0
    for IB, c in zip(IBs, [BLUE, GREEN, PURPLE]):
        v = np.linspace(-VA, 10, 50)
        bx.plot(v, beta0 * IB * (1 + v / VA) * 1e3, color=c, lw=1.0, ls=(0, (4, 3)))
        v2 = np.linspace(0.8, 10, 40)
        bx.plot(v2, beta0 * IB * (1 + v2 / VA) * 1e3, color=c, lw=1.6)
        bx.text(10.5, beta0 * IB * (1 + 10 / VA) * 1e3, f"{IB*1e6:.0f} $\\mu$A", fontsize=7.5, color=c, va="center")
    bx.plot([-VA], [0], "o", color=RED, ms=4)
    bx.text(-VA, -0.55, r"$-V_A$", fontsize=9, color=RED, ha="center", va="top")
    bx.set_xlim(-92, 18); bx.set_ylim(-0.1, 4.7)
    bx.set_xlabel(r"$V_{CE}$ (V)", fontsize=9, loc="right")
    bx.text(-2.0, 4.68, r"$I_C$ (mA)", fontsize=9, ha="right", va="top")
    bx.spines["bottom"].set_position(("data", 0))
    bx.text(-84, 4.1, r"(b) $I_C\approx\beta_0I_B\,(1+V_{CE}/V_A)$", fontsize=8.5)
    bx.set_yticks([1, 2, 3, 4])
    save(fig, "12_early")


if __name__ == "__main__":
    npn_bands_fig(); hbt_bands(); profiles(); modes(); ce_chars(); early()
