"""Figures for note 07 (p-n junction under bias). Run: py -3.13 07_figs.py

Physics checklist (written before drawing); p side on the LEFT (x<0), n side on the RIGHT, N_a = 2 N_d.
 bias_bands : V_a > 0 (p side positive) lowers p-side electron energies by eV_a, so E_F(p) lies BELOW E_F(n) by eV_a;
              barrier e(V_bi - V_a). Reverse: E_F(p) ABOVE E_F(n) by eV_R; barrier e(V_bi + V_R). W ~ sqrt(V_bi - V_a).
              Quasi-Fermi levels: E_Fn is flat on the n side AND across the depletion region (no generation/recombination
              there); on the p side E_Fn(x) = E_F(p) + kT ln[n(x)/n_p0] with n(x)=n_p0[1+(e^{eVa/kT}-1)e^{-s}], s=(-x_p-x)/L_n.
              Likewise E_Fp flat on p side and across W; on the n side E_Fp = E_F(n) - kT ln[p(x)/p_n0].
              Forward bias: both merge back only after ~ eV_a/kT diffusion lengths (kT per L slope), so over 3 L the
              levels hardly droop; reverse bias: they merge within ~2-3 L.
 minority   : forward: edge = equilibrium x e^{eVa/kT}, decays to equilibrium over L; p_n0 = 2 n_p0 (N_a=2N_d).
              reverse: edge -> ~0, recovers over ~L.
 currents   : J = const; J_p, J_n constant across the depletion region; J_p(x) = J_p0 e^{-(x-xn)/Lp} on n side;
              J_n(x) = J_n0 e^{(x+xp)/Ln} on p side; majority current makes up the rest. J_p0 : J_n0 = p_n0 : n_p0 = 2 : 1.
 iv         : J = Js (e^{V/kT}-1); forward ln J slope e/kT (60 mV/decade); recombination slope e/2kT; series R;
              reverse: Js, then generation ~ sqrt(Vbi+VR), then avalanche M = 1/(1-(VR/Vbr)^m).
 hetero     : wide-gap p side (simplest model: all offset in E_C, E_V continuous) -> electron barrier higher by dE_g,
              hole barrier unchanged; E_F(p) below E_F(n) by eV_a (forward).
 solar      : I = Is(e^{V/kT}-1) - I_L (lit curve = dark curve moved down by I_L), V_oc = kT ln(I_L/Is + 1);
              power delivered in the 4th quadrant (V>0, I<0); maximum-power rectangle V_mp x |I_mp|.
 light      : direct gap: vertical transitions; indirect: CB minimum at k0 != 0, needs a phonon. Emission spectrum
              ~ (E-Eg)^{1/2} exp(-(E-Eg)/kT): peak at Eg + kT/2, FWHM ~ 1.8 kT.
"""
from diag import *

kT = 0.0259


# ---------- 1. band diagrams under bias, with quasi-Fermi levels ----------
def bias_bands():
    Eg = 1.12; Vbi = 0.77; ECn = 0.20; EFn0 = 0.0
    W0 = 0.55
    Na, Nd = 2.0, 1.0
    cases = [("(a) equilibrium", 0.0), (r"(b) forward, $V_a>0$", 0.40), (r"(c) reverse, $V_a=-V_R$", -0.50)]
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 3.35))
    fig.subplots_adjust(0.005, 0.02, 0.995, 0.93, wspace=0.02)
    xl = (-3.5, 5.3)
    for ax, (title, Va) in zip(axs, cases):
        ax.axis("off"); ax.set_xlim(*xl); ax.set_ylim(-1.45, 1.85)
        Vt = Vbi - Va
        W = W0 * np.sqrt(Vt / Vbi); xp = W / 3; xn = 2 * W / 3
        x = np.linspace(-3.4, 3.4, 900)
        V = depletion_profile(x, xp, xn, Vt, Na, Nd)
        Ec = ECn + Vt - V; Ev = Ec - Eg
        shade(ax, -xp, xn, -1.3, 1.7, BLUE_FILL)
        ax.plot(x, Ec, **BAND); ax.plot(x, Ev, **BAND)
        EFp0 = EFn0 - Va                       # p-side majority Fermi level
        # quasi-Fermi levels
        if Va == 0:
            ax.plot([-3.4, 3.4], [0, 0], color=RED, lw=1.3, ls=(0, (5, 3)))
            label(ax, 3.55, 0.0, "E_F", color=RED, ha="left", fs=8.5)
        else:
            F = np.exp(Va / kT) if Va > 0 else None
            # electrons: flat from n side across W, then p side
            xs = x[x <= -xp]
            s = (-xp - xs)
            if Va > 0:
                ratio = 1 + (np.exp(Va / kT) - 1) * np.exp(-s)
            else:
                ratio = 1 - (1 - np.exp(Va / kT)) * np.exp(-s)
            EFn_p = EFp0 + kT * np.log(ratio)
            ax.plot(np.r_[xs, [-xp, xn, 3.4]], np.r_[EFn_p, [EFn0, EFn0, EFn0]], color=BLUE, lw=1.4)
            xs2 = x[x >= xn]; s2 = (xs2 - xn)
            if Va > 0:
                ratio2 = 1 + (np.exp(Va / kT) - 1) * np.exp(-s2)
            else:
                ratio2 = 1 - (1 - np.exp(Va / kT)) * np.exp(-s2)
            EFp_n = EFn0 - kT * np.log(ratio2)
            ax.plot(np.r_[[-3.4, -xp, xn], xs2], np.r_[[EFp0, EFp0, EFp0], EFp_n], color=RED, lw=1.4)
            label(ax, 3.55, EFn0 + 0.0, "E_{Fn}", color=BLUE, ha="left", fs=8.5)
            label(ax, -3.5, EFp0 + 0.11, "E_{Fp}", color=RED, ha="left", fs=8.5, va="bottom")
            if Va > 0:
                # the hole level on the n side and the electron level on the p side merge only far away
                label(ax, 3.55, EFn0 - 0.22, "", fs=7)
        # band-edge labels on the n side
        label(ax, 3.55, Ec[-1], "E_C", ha="left", fs=8.5); label(ax, 3.55, Ev[-1], "E_V", ha="left", fs=8.5)
        label(ax, -2.9, Ec[0] + 0.17, "p", fs=11, fontweight="bold"); label(ax, 2.0, Ev[-1] - 0.22, "n", fontweight="bold", fs=11)
        # barrier dimension
        ax.plot([xn, 3.4], [Ec[0], Ec[0]], color=GRID, lw=0.9, ls=(0, (3, 3)))
        txt = {0.0: r"$eV_{bi}$", 0.40: r"$e(V_{bi}-V_a)$", -0.50: r"$e(V_{bi}+V_R)$"}[Va]
        dim(ax, 2.2, Ec[-1], Ec[0], None)
        label(ax, 2.35, (Ec[0] + Ec[-1]) / 2 if Va < 0 else Ec[0] + 0.13, txt, fs=8.5, ha="left", color=INK, va="center" if Va < 0 else "bottom")
        label(ax, 0.9, 1.78, title, fs=9, va="bottom")
        label(ax, (xn - xp) / 2, -1.38, "W", color=BLUE, fs=8.5)
        # carrier motion
        if Va > 0:
            arrow(ax, 3.0, Ec[-1] + 0.45, 0.9, Ec[-1] + 0.45, color=BLUE, lw=1.3)
            label(ax, 1.25, Ec[-1] + 0.72, r"$e^-$ injected", color=BLUE, fs=8)
            arrow(ax, -3.0, Ev[0] - 0.12, -0.9, Ev[0] - 0.12, color=RED, lw=1.3)
            label(ax, -1.95, Ev[0] - 0.3, r"$h^+$ injected", color=RED, fs=8)
        if Va < 0:
            arrow(ax, -1.2, Ec[0] - 0.16, -0.25, Ec[0] - 0.16, color=BLUE, lw=1.3)
            label(ax, -2.0, Ec[0] - 0.42, "minority $e^-$"+chr(10)+"swept across", color=BLUE, fs=7.8, ha="center")
        if Va == 0:
            arrow(ax, 2.0, Ec[-1] + 0.45, 0.9, Ec[-1] + 0.45, color=MUTED, lw=1.0, ls=(0, (3, 2)))
            arrow(ax, -0.9, Ec[0] - 0.2, -0.1, Ec[0] - 0.2, color=MUTED, lw=1.0)
            label(ax, 1.45, Ec[-1] + 0.66, "equal &"+chr(10)+"opposite", color=MUTED, fs=7.5)
    save(fig, "07_bias_bands")


# ---------- 2. minority carrier densities (linear scale) ----------
def minority():
    xp, xn = 0.17, 0.33
    n0, p0 = 1.0, 2.0          # n_p0, p_n0 (N_a = 2 N_d)
    Ff = 5.0                    # e^{eVa/kT} drawn as 5 (illustrative: real ratio is far larger)
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9))
    fig.subplots_adjust(0.01, 0.02, 0.99, 0.93, wspace=0.04)
    xl, yl = (-3.3, 3.5), (-0.55, 14.3)
    for ax, fwd in zip(axs, (True, False)):
        ax.axis("off"); ax.set_xlim(*xl); ax.set_ylim(*yl)
        xs = np.linspace(-3.1, -xp, 300); xs2 = np.linspace(xn, 3.1, 300)
        shade(ax, -xp, xn, 0, 12.2, BLUE_FILL)
        ax.plot([-3.2, 3.3], [0, 0], color=INK, lw=1.0)
        if fwd:
            n = n0 * (1 + (Ff - 1) * np.exp(-(-xp - xs))); p = p0 * (1 + (Ff - 1) * np.exp(-(xs2 - xn)))
            label(ax, 0.0, 13.7, r"forward bias", fs=9.5)
        else:
            n = n0 * (1 - np.exp(-(-xp - xs))); p = p0 * (1 - np.exp(-(xs2 - xn)))
            label(ax, 0.0, 13.7, r"reverse bias", fs=9.5)
        ax.plot(xs, n, color=BLUE, lw=1.8); ax.plot(xs2, p, color=RED, lw=1.8)
        ax.plot([-3.1, -xp], [n0, n0], color=BLUE, lw=0.9, ls=(0, (4, 3)))
        ax.plot([xn, 3.1], [p0, p0], color=RED, lw=0.9, ls=(0, (4, 3)))
        label(ax, -3.15, n0 + 0.55, r"$n_{p0}$", color=BLUE, fs=8.5, ha="left")
        label(ax, 3.15, p0 + (-0.9 if fwd else 0.55), r"$p_{n0}$", color=RED, fs=8.5, ha="right")
        if fwd:
            ax.fill_between(xs, n0, n, color=BLUE, alpha=0.18); ax.fill_between(xs2, p0, p, color=RED, alpha=0.15)
            label(ax, -xp - 0.05, n[-1] + 0.65, r"$n_{p0}e^{eV_a/kT}$", color=BLUE, fs=8.5, ha="right")
            label(ax, xn + 0.05, p[0] + 0.65, r"$p_{n0}e^{eV_a/kT}$", color=RED, fs=8.5, ha="left")
            label(ax, -1.85, 8.6, r"excess $\Delta n_p$" "\n" r"decays over $L_n$", color=BLUE, fs=8.5)
            label(ax, 1.9, 8.6, r"excess $\Delta p_n$" "\n" r"decays over $L_p$", color=RED, fs=8.5)
        else:
            label(ax, -xp - 0.1, 2.0, r"$\approx0$ at the edge", color=BLUE, fs=8.5, ha="right")
            label(ax, xn + 0.15, 4.2, r"$\approx0$ at" "\n" r"the edge", color=RED, fs=8.5, ha="left")
            label(ax, -1.7, 6.0, "deficit: generation\nexceeds recombination", color=MUTED, fs=8.5)
            label(ax, 1.9, 8.2, "carriers reaching\nthe edge are swept\nacross", color=MUTED, fs=8.5)
        label(ax, -1.9, -0.4, "p side", color=INK, fs=8.5); label(ax, 2.0, -0.4, "n side", color=INK, fs=8.5)
        label(ax, (xn - xp) / 2, 12.55, "W", color=BLUE, fs=8)
    save(fig, "07_minority")


# ---------- 3. current components, forward bias ----------
def currents():
    xp, xn = 0.17, 0.33
    Jp0, Jn0 = 2 / 3, 1 / 3
    x = np.linspace(-3.3, 3.3, 1200)
    Jp = np.where(x >= xn, Jp0 * np.exp(-(x - xn)), np.nan)
    Jn = np.where(x <= -xp, Jn0 * np.exp(x + xp), np.nan)
    Jn_full = np.where(x >= xn, 1 - Jp, np.where(x <= -xp, Jn, Jn0))
    Jp_full = np.where(x <= -xp, 1 - Jn_full, np.where(x >= xn, Jp, Jp0))
    fig, ax = new(6.2, 2.9, xlim=(-3.9, 4.2), ylim=(-0.2, 1.3))
    shade(ax, -xp, xn, 0, 1.12, BLUE_FILL)
    ax.plot([-3.4, 3.4], [0, 0], color=INK, lw=1.0)
    ax.plot([-3.4, 3.4], [1, 1], color=INK, lw=2.0)
    label(ax, 2.2, 1.1, r"$J=J_n+J_p$ (constant)", ha="center", fs=9)
    ax.plot(x, Jp_full, color=RED, lw=1.7); ax.plot(x, Jn_full, color=BLUE, lw=1.7)
    label(ax, 3.45, Jp_full[-1], r"$J_p$", color=RED, ha="left", fs=9.5)
    label(ax, 3.45, Jn_full[-1], r"$J_n$", color=BLUE, ha="left", fs=9.5)
    label(ax, -3.5, Jp_full[0], r"$J_p$", color=RED, ha="right", fs=9.5)
    label(ax, -3.5, Jn_full[0], r"$J_n$", color=BLUE, ha="right", fs=9.5)
    NL = chr(10)
    label(ax, -2.5, 0.64, "majority $J_p$" + NL + "(drift)", color=RED, fs=8.3)
    label(ax, 2.5, 0.64, "majority $J_n$" + NL + "(drift)", color=BLUE, fs=8.3)
    label(ax, -2.5, 0.38, "minority $J_n$" + NL + "decays over $L_n$", color=BLUE, fs=8.3)
    label(ax, 2.5, 0.38, "minority $J_p$" + NL + "decays over $L_p$", color=RED, fs=8.3)
    label(ax, (xn - xp) / 2, 1.2, "W", color=BLUE, fs=8.5)
    label(ax, -2.3, -0.12, "p side", fs=8.5); label(ax, 2.5, -0.12, "n side", fs=8.5)
    save(fig, "07_currents")


# ---------- 4. current-voltage characteristics ----------
def iv():
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(width_ratios=[1, 1.1, 1.05]))
    fig.subplots_adjust(0.01, 0.03, 0.99, 0.95, wspace=0.07)
    for a in axs: a.axis("off")
    # (a) linear ideal
    ax = axs[0]; ax.set_xlim(-0.2, 0.2); ax.set_ylim(-14, 52)
    V = np.linspace(-0.16, 0.1, 300); J = np.exp(V / kT) - 1
    ax.plot(V, J, color=BLUE, lw=1.8)
    arrow(ax, -0.17, 0, 0.14, 0, lw=1.0, ms=8); arrow(ax, 0, -9, 0, 49, lw=1.0, ms=8)
    label(ax, 0.145, -2.5, r"$V_a$", fs=9); label(ax, 0.01, 50.5, r"$J/J_s$", ha="left", fs=9)
    ax.plot([-0.17, 0], [-1, -1], color=GRID, lw=0.9, ls=(0, (3, 3)))
    label(ax, -0.165, -4.6, r"$-J_s$", fs=8.5, ha="left")
    label(ax, 0.085, 22, "exponential", fs=8.5, color=BLUE)
    label(ax, -0.075, 4.5, "saturates", fs=8.5, color=BLUE)
    label(ax, 0.0, -12.5, "(a) ideal diode, linear", fs=8.5)
    # (b) forward log plot
    ax = axs[1]; ax.set_xlim(-0.1, 1.0); ax.set_ylim(-1.6, 12.6)
    Rs = 5e-11; Jr0 = 1e3
    Vj = np.linspace(0.03, 0.64, 600)
    Jd = np.exp(Vj / kT) - 1; Jr = Jr0 * (np.exp(Vj / (2 * kT)) - 1)
    Jt = Jd + Jr; Vt = Vj + Jt * Rs
    L10 = lambda y: np.log10(np.maximum(y, 1e-3))
    m = L10(Jt) <= 12.2
    ax.plot(Vt[m], L10(Jt[m]), color=INK, lw=1.8)
    V1 = np.linspace(0, 0.75, 100); ax.plot(V1, L10(np.exp(V1 / kT) - 1 + 1e-12), color=BLUE, lw=1.2, ls=(0, (4, 3)))
    V2 = np.linspace(0.1, 0.75, 100); ax.plot(V2, L10(Jr0 * np.exp(V2 / (2 * kT))), color=RED, lw=1.2, ls=(0, (4, 3)))
    arrow(ax, -0.06, -1.2, 0.9, -1.2, lw=1.0, ms=8); arrow(ax, 0, -1.4, 0, 12.4, lw=1.0, ms=8)
    label(ax, 0.92, -1.2, r"$V_a$", ha="left", fs=9); label(ax, 0.03, 12.2, r"$\log_{10}(J/J_s)$", ha="left", fs=9)
    label(ax, 0.40, 3.2, r"recombination" "\n" r"$\eta\to2$", color=RED, fs=8.3, ha="left")
    label(ax, 0.12, 9.6, r"ideal $\eta=1$:" "\n" r"60 mV/decade", color=BLUE, fs=8.3, ha="left")
    label(ax, 0.84, 7.6, "series\nresistance", color=INK, fs=8.3)
    ax.plot([0], [0], "o", color=BLUE, ms=3); label(ax, -0.015, 0.0, r"$J_s$", fs=8.5, ha="right")
    label(ax, 0.45, -1.5, "(b) forward, log scale", fs=8.5, va="top")
    # (c) reverse
    ax = axs[2]; ax.set_xlim(-0.6, 11.6); ax.set_ylim(-1.0, 5.2)
    Vbr = 10.0; Vb = 0.7; m_ = 4
    VR = np.linspace(0, 9.93, 400)
    Jg = 500 * np.sqrt((Vb + VR) / Vb)
    M = 1 / (1 - (VR / Vbr) ** m_)
    ax.plot(VR, np.log10((1 + Jg) * M), color=INK, lw=1.8)
    ax.plot([0, 10.4], [0, 0], color=BLUE, lw=1.2, ls=(0, (4, 3)))
    ax.plot(VR, np.log10(Jg + 1), color=GREEN, lw=1.0, ls=(0, (4, 3)))
    ax.plot([Vbr, Vbr], [-0.5, 5.0], color=GRID, lw=0.9, ls=(0, (3, 3))); label(ax, Vbr, -0.75, r"$V_{br}$", fs=8.5)
    arrow(ax, -0.3, -0.5, 11.0, -0.5, lw=1.0, ms=8); label(ax, 11.1, -0.5, r"$V_R$", ha="left", fs=9)
    label(ax, 6.0, 0.33, r"$J_s$ (ideal, flat)", color=BLUE, fs=8.3)
    label(ax, 3.4, 1.65, r"generation in $W$" + chr(10) + r"grows as $(V_{bi}+V_R)^{1/2}$", color=GREEN, fs=8.3, ha="center")
    label(ax, 0.0, 4.55, r"avalanche: $M=1/[1-(V_R/V_{br})^m]$", color=INK, fs=8.3, ha="left")
    label(ax, 5.4, -1.0, "(c) reverse, log $|J|$", fs=8.5, va="top")
    save(fig, "07_iv")


# ---------- 5. heterojunction under forward bias ----------
def hetero():
    Egn = 1.1; Egp = 1.5; dEg = Egp - Egn
    Va = 0.30
    ECn = 0.15; EFn = 0.0
    EFp = EFn - Va
    EVp = EFp - 0.15; EVn = ECn - Egn
    Vt = EVp - EVn
    Na, Nd = 1.0, 1.0
    W = 0.9; xp = xn = W / 2
    x = np.linspace(-3.4, 3.4, 900)
    V = depletion_profile(x, xp, xn, Vt, Na, Nd)
    Ev = EVp - V
    Eg = np.where(x < 0, Egp, Egn)
    Ec = Ev + Eg
    fig, ax = new(6.6, 3.1, xlim=(-3.6, 7.6), ylim=(-1.5, 1.75))
    shade(ax, -xp, xn, -1.35, 1.6, BLUE_FILL)
    ax.plot(x[x < 0], Ec[x < 0], **BAND); ax.plot(x[x >= 0], Ec[x >= 0], **BAND); ax.plot(x, Ev, **BAND)
    ax.plot([-3.4, 3.4], [EFn if False else EFp, EFp], color=RED, lw=1.2)  # placeholder overwritten below
    ax.lines[-1].remove()
    ax.plot([-3.4, xn], [EFp, EFp], color=RED, lw=1.4); ax.plot([-xp, 3.4], [EFn, EFn], color=BLUE, lw=1.4)
    label(ax, 3.55, EFn, "E_{Fn}", color=BLUE, ha="left", fs=9); label(ax, -3.5, EFp + 0.07, "E_{Fp}", color=RED, ha="left", fs=9, va="bottom")
    label(ax, 3.55, Ec[-1], "E_C", ha="left", fs=9); label(ax, 3.55, Ev[-1], "E_V", ha="left", fs=9)
    label(ax, -2.4, Ec[0] + 0.15, r"p  (wide gap)", fs=9.5, fontweight="bold"); label(ax, 2.4, Ev[-1] - 0.3, r"n  (narrow gap)", fs=9.5, fontweight="bold")
    # step at x=0
    ax.plot([0, 0], [Ev[450] + Egn, Ev[450] + Egp], color=RED, lw=0.0)
    dim(ax, 0.0, Ec[450 - 1] if False else Ev[450] + Egn, Ev[450] + Egp, None, color=PURPLE)
    label(ax, 0.12, Ev[450] + 0.5 * (Egn + Egp) + 0.05, r"$\Delta E_g=\Delta E_C$", color=PURPLE, ha="left", fs=8.5)
    # barriers
    ax.plot([xn, 4.3], [Ec[0], Ec[0]], color=GRID, lw=0.9, ls=(0, (3, 3)))
    dim(ax, 4.2, Ec[-1], Ec[0], None)
    label(ax, 4.4, 0.5 * (Ec[0] + Ec[-1]), "electron barrier" + chr(10) + r"$e(V_{bi}-V_a)+\Delta E_g$", fs=8, ha="left", color=BLUE)
    ax.plot([xn, 4.3], [Ev[0], Ev[0]], color=GRID, lw=0.9, ls=(0, (3, 3)))
    dim(ax, 4.2, Ev[-1], Ev[0], None)
    label(ax, 4.4, 0.5 * (Ev[0] + Ev[-1]), "hole barrier" + chr(10) + r"$e(V_{bi}-V_a)$ (unchanged)", fs=8, ha="left", color=RED)
    arrow(ax, -3.0, Ev[0] - 0.1, -1.0, Ev[0] - 0.1, color=RED, lw=1.4)
    label(ax, -2.0, Ev[0] - 0.27, r"holes injected into n", color=RED, fs=8.3)
    arrow(ax, 3.0, Ec[-1] + 0.35, 1.7, Ec[-1] + 0.35, color=BLUE, lw=1.0, ls=(0, (3, 2)))
    label(ax, 2.3, Ec[-1] + 0.52, r"$e^-$ injection suppressed", color=BLUE, fs=8)
    save(fig, "07_hetero")


# ---------- 6. solar cell / photodiode I-V ----------
def solar():
    IL = 1.0; Is = 1e-9
    Voc = kT * np.log(IL / Is + 1)
    V = np.linspace(-0.3, 0.60, 900)
    Id = Is * (np.exp(V / kT) - 1)
    Il = Id - IL
    P = -V * Il
    k = np.argmax(np.where((V > 0) & (V < Voc), P, -1))
    Vmp, Imp = V[k], Il[k]
    FF = Vmp * (-Imp) / (Voc * IL)
    print(f"solar: Voc={Voc:.3f} V, Vmp={Vmp:.3f} V, Imp={Imp:.3f}, FF={FF:.3f}")
    fig, ax = new(5.2, 3.4, xlim=(-0.48, 0.83), ylim=(-1.75, 1.45))
    # max-power rectangle (4th quadrant)
    ax.add_patch(Rectangle((0, Imp), Vmp, -Imp, facecolor=GREEN_FILL, edgecolor=GREEN, lw=1.0, zorder=1))
    arrow(ax, -0.32, 0, 0.72, 0, lw=1.0, ms=8); arrow(ax, 0, -1.6, 0, 1.3, lw=1.0, ms=8)
    label(ax, 0.74, 0, r"$V$", ha="left", fs=10); label(ax, 0, 1.36, r"$I$", fs=10, va="bottom")
    m = Id < 1.3
    ax.plot(V[m], Id[m], color=MUTED, lw=1.5, ls=(0, (5, 3)), zorder=3)
    m2 = Il < 1.3
    ax.plot(V[m2], Il[m2], color=BLUE, lw=2.0, zorder=4)
    ax.plot([Voc], [0], "o", color=INK, ms=4, zorder=5); ax.plot([0], [-IL], "o", color=INK, ms=4, zorder=5)
    ax.plot([Vmp], [Imp], "o", color=GREEN, ms=5, zorder=5)
    label(ax, Voc + 0.012, 0.13, r"$V_{oc}$", fs=9, ha="left"); label(ax, 0.012, -IL - 0.12, r"$-I_{sc}=-I_L$", fs=9, ha="left", va="top")
    label(ax, 0.03, 0.55, "dark", color=MUTED, fs=9, ha="right")
    label(ax, Voc + 0.09, 0.95, "illuminated" + chr(10) + "(dark curve" + chr(10) + "shifted down by $I_L$)", color=BLUE, fs=8.5, ha="left")
    label(ax, Vmp / 2 - 0.005, Imp / 2 - 0.04, r"$V_{mp}\times|I_{mp}|$" "\n" "max power", color=GREEN, fs=8.3)
    label(ax, 0.72, 0.30, "1st: absorbs" + chr(10) + "power (diode," + chr(10) + "LED)", color=MUTED, fs=7.8)
    # quadrant labels
    label(ax, -0.46, -0.5, "3rd: reverse bias\nphotodiode\n$I\\approx-I_L$", color=PURPLE, fs=8, ha="left")
    label(ax, 0.50, -1.4, "4th: $V>0$, $I<0$\nsolar cell delivers power", color=GREEN, fs=8, ha="left")
    ax.plot([-0.3, -0.05], [-IL, -IL], color=PURPLE, lw=0.0)
    save(fig, "07_solar")


# ---------- 7. direct vs indirect gap, and LED line shape ----------
def light():
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.8), gridspec_kw=dict(width_ratios=[1, 1, 1.05]))
    fig.subplots_adjust(0.01, 0.04, 0.99, 0.93, wspace=0.07)
    for a in axs: a.axis("off")
    Eg = 1.0
    k = np.linspace(-1, 1, 200)

    def wavy(ax, x0, y0, x1, y1, color, n=4.5, amp=0.04):
        s = np.linspace(0, 1, 200)
        dx, dy = x1 - x0, y1 - y0; L = np.hypot(dx, dy); ux, uy = dx / L, dy / L
        px, py = -uy, ux
        w = amp * np.sin(2 * np.pi * n * s) * np.minimum(1, 6 * s) * np.minimum(1, 6 * (1 - s))
        ax.plot(x0 + dx * s + px * w, y0 + dy * s + py * w, color=color, lw=1.4)
        ax.annotate("", xy=(x1, y1), xytext=(x0 + dx * 0.97, y0 + dy * 0.97), arrowprops=dict(arrowstyle="-|>", color=color, lw=1.2, mutation_scale=9))
    # direct
    ax = axs[0]; ax.set_xlim(-1.5, 1.6); ax.set_ylim(-0.95, 2.75)
    ax.plot(k, Eg + 0.9 * k**2, **BAND); ax.plot(k, -0.9 * k**2, **BAND)
    arrow(ax, -1.15, -0.62, 1.15, -0.62, lw=1.0, ms=8); label(ax, 1.2, -0.62, "k", ha="left", fs=9)
    label(ax, -1.45, Eg + 0.9 + 0.05, "E_C", ha="left", fs=9, va="bottom"); label(ax, -1.45, -0.9 - 0.0, "E_V", ha="left", fs=9, va="top")
    ax.plot([0], [Eg], "o", color=BLUE, ms=4); ax.plot([0], [0], "o", mfc="white", mec=RED, ms=4.5)
    wavy(ax, -0.38, 0.05, -0.38, Eg - 0.05, GREEN)
    ax.plot([-0.38, -0.38], [0.5, 0.5], color=GREEN)
    label(ax, -0.98, 0.52, r"$h\nu\geq E_g$", color=GREEN, fs=8.5, ha="center")
    wavy(ax, 0.40, Eg - 0.05, 0.40, 0.05, ORANGE if False else RED)
    label(ax, 0.70, 0.55, r"$h\nu\approx E_g$" "\nemitted", color=RED, fs=8.3, ha="left")
    label(ax, 0.0, 2.4, "direct gap (GaAs):\nvertical transitions,\nefficient emitter", fs=8.5, va="center")
    label(ax, 0.55, 0.0 + 1.5, "", fs=8)
    # indirect
    ax = axs[1]; ax.set_xlim(-1.5, 1.6); ax.set_ylim(-0.95, 2.75)
    k0 = 0.75
    ax.plot(k, Eg + 0.35 * (k - k0)**2, **BAND); ax.plot(k, -0.9 * k**2, **BAND)
    ax.plot(k, Eg + 0.35 * (k + k0)**2, **BAND)
    arrow(ax, -1.15, -0.62, 1.15, -0.62, lw=1.0, ms=8); label(ax, 1.2, -0.62, "k", ha="left", fs=9)
    ax.plot([k0], [Eg], "o", color=BLUE, ms=4); ax.plot([0], [0], "o", mfc="white", mec=RED, ms=4.5)
    arrow(ax, k0 - 0.03, Eg - 0.03, 0.05, 0.05, color=PURPLE, lw=1.2, ls=(0, (3, 2)))
    label(ax, 0.50, 0.38, "needs a\nphonon (Δk)\nas well as a\nphoton", color=PURPLE, fs=8.0, ha="left")
    label(ax, 0.0, 2.4, "indirect gap (Si, Ge):\nslow, poor LED", fs=8.5, va="center")
    # spectrum
    ax = axs[2]; ax.set_xlim(-1.2, 8.8); ax.set_ylim(-0.3, 1.45)
    u = np.linspace(0, 7, 400)
    y = np.sqrt(u) * np.exp(-u); y /= y.max()
    half = u[y >= 0.5]
    u1, u2 = half[0], half[-1]
    print("LED line shape: peak at", u[np.argmax(y)], "kT; FWHM", u2 - u1, "kT")
    ax.plot(u, y, color=RED, lw=1.8); ax.fill_between(u, y, 0, color=RED_FILL)
    arrow(ax, -0.2, 0, 7.8, 0, lw=1.0, ms=8); arrow(ax, 0, -0.1, 0, 1.3, lw=1.0, ms=8)
    label(ax, 7.9, 0, r"$h\nu$", ha="left", fs=9); label(ax, 0.1, 1.33, "emitted intensity", ha="left", fs=8.5, va="bottom")
    ax.plot([0, 0], [0, 0], color=INK); label(ax, 0.0, -0.17, r"$E_g$", fs=9)
    ax.plot([u1, u2], [0.5, 0.5], color=INK, lw=1.0)
    label(ax, u2 + 0.15, 0.5, "width ≈ %.1f $k_BT$" % (u2 - u1), ha="left", fs=8.5)
    ax.plot([u[np.argmax(y)]] * 2, [0, 1.0], color=GRID, lw=0.9, ls=(0, (3, 3)))
    label(ax, u[np.argmax(y)] + 0.1, 1.08, r"peak $E_g+k_BT/2$", ha="left", fs=8.3)
    
    save(fig, "07_light")


if __name__ == "__main__":
    bias_bands(); minority(); currents(); iv(); hetero(); solar(); light()
