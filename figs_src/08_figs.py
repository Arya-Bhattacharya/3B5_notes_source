"""Figures for note 08 (Metal-semiconductor contacts). Run: py -3.13 08_figs.py

Physics every figure must satisfy (energies in eV, E_F of the semiconductor = 0 unless stated):
 * n-type Schottky: phi_m > phi_s. E_C(0) = E_F,m + e*phi_B0 with phi_B0 = phi_m - chi (independent of doping/bias).
   E_C(inf) = E_F,s + e*phi_n.  Band bending e*V_bi = e(phi_B0 - phi_n) (equilibrium), e(V_bi - V_a) under bias.
   Bands bend UP towards the metal, parabolic over W = sqrt(2 eps (V_bi - V_a) / (e N_d)).  Vacuum level = E_C + e*chi
   everywhere in the semiconductor, continuous at the interface, flat (no bending) inside the metal.
 * p-type Schottky: phi_m < phi_s. E_V(0) = E_F,m - e*phi_Bp0, phi_Bp0 = chi + Eg/e - phi_m.  Bands bend DOWN towards metal.
   phi_B0 + phi_Bp0 = Eg/e.
 * Bias (n-type): V_a > 0 = metal positive => metal E_F goes DOWN by eV_a; barrier e*phi_B0 unchanged.
   Fluxes: s->m ~ exp(e V_a/kT) (large in forward), m->s constant, equal at V_a = 0.
 * rho/E/V: n-type rho = +eN_d on 0<x<W, E = -(eN_d/eps)(W-x) (negative, max |E| at x=0), V rises 0 -> V_bi, parabola with
   zero slope at x = W.  p-type: all signs flipped (V = -V_bi in the neutral semiconductor).
"""
from diag import *
import matplotlib.pyplot as plt

EG = 1.12
CHI = 4.01


def grid(w, h, rows, cols, **kw):
    fig, axs = plt.subplots(rows, cols, figsize=(w, h), squeeze=False, gridspec_kw=kw)
    fig.subplots_adjust(0.02, 0.03, 0.98, 0.95)
    for a in axs.ravel():
        a.axis("off")
    return fig, axs


# =====================================================================================================
# 1. Equilibrium band diagrams, n-type (phi_m>phi_s) and p-type (phi_m<phi_s), with vacuum level
# =====================================================================================================
def schottky_np():
    fig, axs = grid(7.2, 4.9, 1, 2, wspace=0.12)
    W = 2.2
    xs = np.linspace(0, 6.45, 500)
    s = np.clip(xs / W, 0, 1)

    # ---------- n-type ----------
    phim, phin = 4.90, 0.21                    # Pt-like metal, Si N_d ~1e16 cm^-3
    phiB0 = phim - CHI; Vbi = phiB0 - phin     # 0.89, 0.68
    phis = CHI + phin
    a = axs[0, 0]; a.set_xlim(-1.9, 6.9); a.set_ylim(-1.45, 5.45)
    EC = phin + Vbi * (1 - s) ** 2; EV = EC - EG; EVAC = EC + CHI
    shade(a, -1.5, 0, -1.3, 0.0, GREY_FILL)
    shade(a, 0, W, -1.3, 5.2, BLUE_FILL, alpha=0.55)
    a.plot([0, 0], [-1.3, 5.2], color=GRID, lw=0.9)
    a.plot(xs, EC, **BAND); a.plot(xs, EV, **BAND)
    a.plot(xs, EVAC, color=PURPLE, lw=1.3)
    a.plot([-1.5, 0], [phim, phim], color=PURPLE, lw=1.3)
    a.plot([-1.5, 6.45], [0, 0], color=RED, lw=1.3, ls=(0, (5, 3)))
    label(a, 6.55, 0, r"$E_F$", color=RED, ha="left", fs=8.5)
    label(a, 6.55, EC[-1], r"$E_C$", ha="left", fs=8.5)
    label(a, 6.55, EV[-1], r"$E_V$", ha="left", fs=8.5)
    label(a, 6.55, EVAC[-1], r"$E_{vac}$", color=PURPLE, ha="left", fs=8.5)
    label(a, -0.85, -1.2, "metal", fs=9, color=MUTED); label(a, W / 2, -1.2, "depletion, $W$", fs=8.5, color=BLUE)
    label(a, 4.6, -1.2, "neutral n-type", fs=9, color=MUTED)
    # e phi_m
    dim(a, -1.0, 0, phim, None); label(a, -1.12, phim / 2, r"$e\phi_m$", ha="right", fs=9)
    # e phi_B0 (metal E_F up to E_C(0)), dotted extension into metal
    a.plot([-0.55, 0], [phiB0, phiB0], color=GRID, lw=0.9, ls=(0, (3, 3)))
    dim(a, -0.45, 0, phiB0, None); label(a, -0.52, phiB0 + 0.25, r"$e\phi_{B0}$", ha="right", fs=8.5, va="bottom")
    # e chi (E_C to E_vac in the neutral region) and e phi_s (E_F to E_vac)
    dim(a, 5.75, phin, phin + CHI, None); label(a, 5.85, phin + CHI * 0.6, r"$e\chi$", ha="left", fs=9)
    dim(a, 5.0, 0, phis, None); label(a, 4.9, phis * 0.55, r"$e\phi_s$", ha="right", fs=9)
    # e V_bi and e phi_n
    a.plot([0, 3.35], [phiB0, phiB0], color=GRID, lw=0.9, ls=(0, (3, 3)))
    dim(a, 3.3, phin, phiB0, None); label(a, 3.4, 0.80, r"$eV_{bi}$", ha="left", fs=8.5)
    dim(a, 3.9, 0, phin, None); label(a, 3.8, -0.15, r"$e\phi_n$", ha="right", fs=8.5, va="top")
    label(a, 3.0, 5.35, "(a) n-type, $\\phi_m>\\phi_s$: Schottky", fs=9.5, fontweight="bold")

    # ---------- p-type ----------
    phim, phip = 4.28, 0.18                    # Al-like metal, Si N_a ~1e16 cm^-3
    phis = CHI + EG - phip                      # 4.95
    phiBp0 = CHI + EG - phim                    # 0.85
    Vbi = phiBp0 - phip                         # 0.67
    a = axs[0, 1]; a.set_xlim(-1.9, 6.9); a.set_ylim(-1.45, 5.45)
    EV = -phip - Vbi * (1 - s) ** 2; EC = EV + EG; EVAC = EC + CHI
    shade(a, -1.5, 0, -1.3, 0.0, GREY_FILL)
    shade(a, 0, W, -1.3, 5.2, BLUE_FILL, alpha=0.55)
    a.plot([0, 0], [-1.3, 5.2], color=GRID, lw=0.9)
    a.plot(xs, EC, **BAND); a.plot(xs, EV, **BAND)
    a.plot(xs, EVAC, color=PURPLE, lw=1.3)
    a.plot([-1.5, 0], [phim, phim], color=PURPLE, lw=1.3)
    a.plot([-1.5, 6.45], [0, 0], color=RED, lw=1.3, ls=(0, (5, 3)))
    label(a, 6.55, 0, r"$E_F$", color=RED, ha="left", fs=8.5)
    label(a, 6.55, EC[-1], r"$E_C$", ha="left", fs=8.5)
    label(a, 6.55, EV[-1], r"$E_V$", ha="left", fs=8.5)
    label(a, 6.55, EVAC[-1], r"$E_{vac}$", color=PURPLE, ha="left", fs=8.5)
    label(a, -0.85, -1.2, "metal", fs=9, color=MUTED); label(a, W / 2, -1.2, "depletion, $W$", fs=8.5, color=BLUE)
    label(a, 4.6, -1.2, "neutral p-type", fs=9, color=MUTED)
    dim(a, -1.0, 0, phim, None); label(a, -1.12, phim / 2, r"$e\phi_m$", ha="right", fs=9)
    # e phi_Bp0: metal E_F down to E_V(0)
    a.plot([-0.55, 0], [-phiBp0, -phiBp0], color=GRID, lw=0.9, ls=(0, (3, 3)))
    dim(a, -0.45, -phiBp0, 0, None); label(a, -0.52, -phiBp0 / 2, r"$e\phi_{Bp0}$", ha="right", fs=8.5)
    # e chi + Eg and e phi_s
    dim(a, 5.75, EG - phip, EG - phip + CHI, None)
    label(a, 5.85, EG - phip + CHI * 0.55, r"$e\chi$", ha="left", fs=9)
    dim(a, 5.0, 0, phis, None); label(a, 4.9, phis * 0.55, r"$e\phi_s$", ha="right", fs=9)
    # e V_bi, e phi_p
    a.plot([0, 3.35], [-phiBp0, -phiBp0], color=GRID, lw=0.9, ls=(0, (3, 3)))
    dim(a, 3.3, -phiBp0, -phip, None); label(a, 3.4, -0.55, r"$eV_{bi}$", ha="left", fs=8.5)
    dim(a, 3.9, -phip, 0, None); label(a, 3.8, 0.14, r"$e\phi_p$", ha="right", fs=8.5, va="bottom")
    # E_g
    dim(a, 5.75, EV[-1], EC[-1], None); label(a, 5.85, (EV[-1] + EC[-1]) / 2, r"$E_g$", ha="left", fs=8.5)
    label(a, 3.0, 5.35, "(b) p-type, $\\phi_m<\\phi_s$: Schottky", fs=9.5, fontweight="bold")
    save(fig, "08_schottky_np")


# =====================================================================================================
# 2. rho, E, V for the Schottky depletion region (n-type left, p-type right)
# =====================================================================================================
def rho_E_V():
    fig, axs = grid(7.0, 5.6, 3, 2, hspace=0.12, wspace=0.12)
    W = 1.8
    x = np.linspace(-1.1, 3.6, 800)
    xl = (-2.2, 4.3)
    for j, kind in enumerate(("n", "p")):
        sg = 1 if kind == "n" else -1
        for i in range(3):
            a = axs[i, j]; a.set_xlim(*xl)
            shade(a, -1.1, 0, -3, 3, GREY_FILL, z=0)
            a.plot([-1.1, 3.6], [0, 0], color=GRID, lw=0.9)
            for xx in (0, W): vline(a, xx, -2.4 if i == 1 else -1.35, 1.35 if i == 1 else 1.35)
            label(a, -0.55, -0.0, "", fs=7)
        # rho
        a = axs[0, j]; a.set_ylim(-2.2, 2.5)
        col = GREEN if kind == "n" else RED; fill = GREEN_FILL if kind == "n" else RED_FILL
        a.add_patch(Rectangle((0, 0), W, sg * 1.0, facecolor=fill, edgecolor=col, lw=1.2))
        # sheet of opposite charge on the metal surface (delta-like bar)
        a.plot([-0.05, -0.05], [0, -sg * 1.55], color=RED if kind == "n" else GREEN, lw=3.2, solid_capstyle="butt")
        label(a, 0.9, sg * 1.0 + sg * 0.3, r"$+eN_d$" if kind == "n" else r"$-eN_a$", color=col, fs=8.5)
        label(a, 0.12, -sg * 1.55, ("negative" if kind == "n" else "positive") + " sheet\non the metal", color=RED if kind == "n" else GREEN, fs=7.5, ha="left")
        label(a, 3.1, sg * 0.35, "neutral", color=MUTED, fs=8)
        label(a, -2.1, 0, r"$\rho(x)$", ha="left", fs=9.5)
        # E
        a = axs[1, j]; a.set_ylim(-2.2, 2.2)
        E = np.where((x > 0) & (x < W), -sg * (W - x), 0.0)
        a.fill_between(x, E, 0, color=BLUE_FILL); a.plot(x, E, color=BLUE, lw=1.6)
        label(a, -2.1, 0, r"$\mathcal{E}(x)$", ha="left", fs=9.5)
        if kind == "n":
            label(a, 0.18, -1.95, r"$\mathcal{E}_{max}=-eN_dx_n/\varepsilon_s$", color=BLUE, fs=8, ha="left")
            label(a, 2.55, -0.55, "directed along $-x$\n(semiconductor $\\to$ metal)", color=BLUE, fs=7.5, ha="left")
        else:
            label(a, 0.18, 1.95, r"$\mathcal{E}_{max}=+eN_ax_p/\varepsilon_s$", color=BLUE, fs=8, ha="left")
            label(a, 2.55, 0.55, "directed along $+x$\n(metal $\\to$ semiconductor)", color=BLUE, fs=7.5, ha="left")
        # V
        a = axs[2, j]; a.set_ylim(-1.6, 1.6)
        sx = np.clip(x / W, 0, 1)
        V = np.where(x > 0, sg * (1 - (1 - sx) ** 2), 0.0)
        a.plot(x, V, color=INK, lw=1.7)
        label(a, -2.1, 0, r"$V(x)$", ha="left", fs=9.5)
        lbl = r"$V_{bi}$" if kind == "n" else r"$-V_{bi}$"
        a.plot([W, 3.7], [sg, sg], color=GRID, lw=0.9, ls=(0, (3, 3)))
        dim(a, 3.7, 0, sg, None); label(a, 3.8, sg * 0.5, lbl, ha="left", fs=9)
        label(a, -0.55, 0.0, "", fs=7)
        label(a, 0, -1.5, "0", fs=8.5); label(a, W, -1.5, r"$x_n=W$" if kind == "n" else r"$x_p=W$", fs=8.5)
        label(a, -0.55, 0.62 * (-sg), "metal\n$V=0$", color=MUTED, fs=7.5)
        axs[0, j].set_title(("n-type  ($\\phi_m>\\phi_s$)" if kind == "n" else "p-type  ($\\phi_m<\\phi_s$)"), fontsize=9.5, fontweight="bold", pad=6)
    save(fig, "08_rho_E_V")


# =====================================================================================================
# 3. n-type Schottky under bias: SAME e*phi_B0 in all three, both fluxes drawn
# =====================================================================================================
def biased():
    fig, axs = grid(7.4, 3.9, 1, 3, wspace=0.04)
    phiB0, phin = 0.70, 0.20
    Vbi = phiB0 - phin
    W0 = 1.5
    cases = [("(a) equilibrium, $V_a=0$", 0.0, 0.8, 0.8),
             ("(b) reverse, $V_a=-V_R$", -0.5, 0.8, 0.32),
             ("(c) forward, $V_a>0$", 0.3, 0.8, 2.3)]
    for a, (title, Va, Lms, Lsm) in zip(axs[0], cases):
        a.set_xlim(-1.8, 6.3); a.set_ylim(-1.7, 2.55)
        Vt = Vbi - Va
        W = W0 * np.sqrt(Vt / Vbi)
        EFm = -Va                                  # metal E_F (semiconductor E_F = 0); forward => metal goes DOWN
        EC0 = EFm + phiB0                          # interface E_C sits a FIXED e*phi_B0 above the metal E_F
        xs = np.linspace(0, 3.6, 400); s = np.clip(xs / W, 0, 1)
        EC = phin + Vt * (1 - s) ** 2; EV = EC - EG
        assert abs(EC[0] - EC0) < 1e-9
        shade(a, -1.5, 0, -1.6, EFm, GREY_FILL)
        shade(a, 0, W, -1.6, 2.0, BLUE_FILL, alpha=0.5)
        a.plot(xs, EC, **BAND); a.plot(xs, EV, **BAND)
        a.plot([0, 0], [-1.6, 2.0], color=GRID, lw=0.8)
        a.plot([0, 3.6], [0, 0], color=RED, lw=1.2, ls=(0, (5, 3)))
        a.plot([-1.5, 0], [EFm, EFm], color=RED, lw=1.3, ls=(0, (5, 3)))
        # fixed barrier e*phi_B0 (metal E_F up to E_C at the interface)
        a.plot([-0.8, 0], [EC0, EC0], color=GRID, lw=0.9, ls=(0, (3, 3)))
        dim(a, -0.65, EFm, EC0, None); label(a, -0.72, (EFm + EC0) / 2, r"$e\phi_{B0}$", ha="right", fs=8)
        # semiconductor-side barrier e(V_bi - V_a)
        a.plot([0, 3.85], [EC0, EC0], color=GRID, lw=0.9, ls=(0, (3, 3)))
        dim(a, 3.8, phin, EC0, None)
        t = r"$eV_{bi}$" if Va == 0 else (r"$e(V_{bi}+V_R)$" if Va < 0 else r"$e(V_{bi}-V_a)$")
        label(a, 3.9, (phin + EC0) / 2 + (0.0 if Va >= 0 else 0.0), t, ha="left", fs=7.5)
        if Va != 0:
            a.plot([3.3, 5.5], [EFm, EFm], color=RED, lw=1.2, ls=(0, (6, 2, 1, 2)))
            dim(a, 5.2, min(EFm, 0), max(EFm, 0), None, color=RED)
            label(a, 5.3, (EFm + 0) / 2, r"$eV_R$" if Va < 0 else r"$eV_a$", ha="left", fs=8, color=RED)
        label(a, -1.55, EFm + 0.13, r"$E_{F,m}$", color=RED, ha="left", fs=8)
        label(a, 3.55, -0.14 if Va >= 0 else -0.14, r"$E_{F,s}$", color=RED, ha="right", fs=8, va="top")
        label(a, 3.5, EC[-1] + 0.12, r"$E_C$", ha="right", fs=8); label(a, 3.5, EV[-1] + 0.12, r"$E_V$", ha="right", fs=8)
        label(a, -0.8, -1.5, "metal", fs=8.5, color=MUTED); label(a, 2.4, -1.5, "n-type", fs=8.5, color=MUTED)
        label(a, W / 2, 1.88, "$W$", fs=8.5, color=BLUE)
        label(a, 2.3, 2.45, title, fs=9, fontweight="bold")
        # the two electron fluxes (direction of electron motion), above the bands
        y1, y2 = EC0 + 0.20, EC0 + 0.52
        arrow(a, -1.3, y1, -1.3 + Lms, y1, color=GREEN, lw=1.6, ms=9)
        label(a, -1.3, y1 + 0.1, r"$m\to s$", color=GREEN, fs=7.5, va="bottom", ha="left")
        arrow(a, 3.55, y2, 3.55 - Lsm, y2, color=RED, lw=1.7 if Lsm > 0.5 else 1.0, ms=9)
        label(a, 3.55 - Lsm, y2 + 0.1, r"$s\to m$", color=RED, fs=7.5, va="bottom", ha="left" if Lsm < 1 else "center")
    save(fig, "08_biased")


# =====================================================================================================
# 4. Ohmic contacts: (a) accumulation, (b) tunnelling through a thin barrier
# =====================================================================================================
def ohmic():
    fig, axs = grid(7.0, 3.3, 1, 2, wspace=0.08)
    # (a) phi_m < phi_s on n-type: bands bend DOWN, electrons accumulate. phi_B0 = phi_m - chi < phi_n (here < 0)
    a = axs[0, 0]; a.set_xlim(-1.9, 6.0); a.set_ylim(-1.5, 1.7)
    phin, phiB0 = 0.25, -0.12
    xs = np.linspace(0, 4.6, 400)
    EC = phin + (phiB0 - phin) * np.exp(-xs / 0.55); EV = EC - EG
    shade(a, -1.5, 0, -1.4, 0.0, GREY_FILL)
    a.plot(xs, EC, **BAND); a.plot(xs, EV, **BAND)
    a.plot([-1.5, 4.6], [0, 0], color=RED, lw=1.3, ls=(0, (5, 3)))
    a.plot([0, 0], [-1.4, 1.5], color=GRID, lw=0.8)
    label(a, 4.75, 0, r"$E_F$", color=RED, ha="left", fs=8.5)
    label(a, 4.75, EC[-1], r"$E_C$", ha="left", fs=8.5); label(a, 4.75, EV[-1], r"$E_V$", ha="left", fs=8.5)
    label(a, -0.75, -1.2, "metal", fs=9, color=MUTED); label(a, 3.2, -1.2, "n-type", fs=9, color=MUTED)
    # accumulated electrons: dots where E_C < E_F
    rng = np.random.default_rng(3)
    for xx in np.linspace(0.08, 0.5, 6):
        yy = np.interp(xx, xs, EC) + 0.07
        dot(a, xx, yy, filled=True, color=BLUE, s=11)
    label(a, 1.05, -0.33, "accumulated\nelectrons", color=BLUE, fs=7.5, ha="left")
    # arrows both ways, no barrier
    arrow(a, -1.1, 0.55, 1.6, 0.55, color=GREEN, lw=1.4, ms=8); arrow(a, 1.6, 0.85, -1.1, 0.85, color=RED, lw=1.4, ms=8)
    label(a, 0.2, 1.1, "electrons cross freely both ways", fs=8, color=INK)
    label(a, 2.0, 1.62, r"(a) $\phi_m<\phi_s$ on n-type", fs=9.5, fontweight="bold")
    # (b) n+ under the metal: thin barrier
    a = axs[0, 1]; a.set_xlim(-1.9, 6.0); a.set_ylim(-1.5, 1.7)
    phin, phiB0 = 0.10, 0.62
    W = 0.55
    xs = np.linspace(0, 4.6, 600); s = np.clip(xs / W, 0, 1)
    EC = phin + (phiB0 - phin) * (1 - s) ** 2; EV = EC - EG
    shade(a, -1.5, 0, -1.4, 0.0, GREY_FILL)
    shade(a, 0, W, -1.4, 1.5, BLUE_FILL, alpha=0.6)
    a.plot(xs, EC, **BAND); a.plot(xs, EV, **BAND)
    a.plot([-1.5, 4.6], [0, 0], color=RED, lw=1.3, ls=(0, (5, 3)))
    a.plot([0, 0], [-1.4, 1.5], color=GRID, lw=0.8)
    label(a, 4.75, 0, r"$E_F$", color=RED, ha="left", fs=8.5)
    label(a, 4.75, EC[-1] + 0.15, r"$E_C$", ha="left", fs=8.5); label(a, 4.75, EV[-1], r"$E_V$", ha="left", fs=8.5)
    label(a, -0.75, -1.2, "metal", fs=9, color=MUTED); label(a, 3.2, -1.2, "n$^+$-type", fs=9, color=MUTED)
    arrow(a, -0.6, 0.12, 1.15, 0.12, color=GREEN, lw=1.6, ms=9, both=True)
    label(a, 0.95, 0.36, "tunnelling", color=GREEN, fs=8, bbox=dict(fc="white", ec="none", pad=0.5))
    a.annotate("", xy=(0, -0.55), xytext=(W, -0.55), arrowprops=dict(arrowstyle="<->", lw=1.0, color=BLUE))
    label(a, 1.45, -0.55, r"$W$ = a few nm", color=BLUE, fs=8)
    label(a, 1.7, 0.95, r"barrier $e\phi_{B0}$ still present,", fs=7.8, ha="left"); label(a, 1.7, 0.75, r"but too thin to block", fs=7.8, ha="left")
    label(a, 2.0, 1.62, r"(b) heavily doped n$^+$: thin barrier", fs=9.5, fontweight="bold")
    save(fig, "08_ohmic")


# =====================================================================================================
# 5. Ideal forward I-V: Schottky vs p-n (semilog), numbers from L12 Example 12.B
# =====================================================================================================
def iv_compare():
    kT = 0.0259
    JsT, Js = 5.98e-5, 1.29e-10   # L12 Example 12.B: 114*300^2*5.83e-12 = 5.98e-5 A/cm^2
    V = np.linspace(0.03, 0.78, 400)
    fig, ax = plt.subplots(figsize=(4.3, 2.9))
    fig.subplots_adjust(0.17, 0.16, 0.97, 0.94)
    ax.semilogy(V, JsT * (np.exp(V / kT) - 1) + 1e-30, color=GREEN, lw=1.8)
    ax.semilogy(V, Js * (np.exp(V / kT) - 1) + 1e-30, color=BLUE, lw=1.8)
    ax.set_ylim(1e-9, 1e2); ax.set_xlim(0, 0.8)
    for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    ax.set_xlabel(r"forward bias $V_a$ (V)", fontsize=9); ax.set_ylabel(r"$J$ (A/cm$^2$)", fontsize=9)
    ax.tick_params(labelsize=8)
    J0 = 0.1
    v1, v2 = kT * np.log(J0 / JsT), kT * np.log(J0 / Js)
    ax.plot([0, v2], [J0, J0], color=GRID, lw=0.9, ls=(0, (3, 3)))
    ax.annotate("", xy=(v1, J0), xytext=(v2, J0), arrowprops=dict(arrowstyle="<->", lw=1.0, color=INK))
    ax.text((v1 + v2) / 2, J0 * 1.9, r"%.2f V" % (kT*np.log(JsT/Js)), ha="center", fontsize=8.5)
    ax.text(0.30, 2e-7, "Schottky\n" + r"$J_{sT}=6\times10^{-5}$ A/cm$^2$", color=GREEN, fontsize=8, ha="left")
    ax.text(0.56, 3e-8, "p-n\n" + r"$J_s=1.3\times10^{-10}$ A/cm$^2$", color=BLUE, fontsize=8, ha="left")
    save(fig, "08_iv_compare")


if __name__ == "__main__":
    schottky_np(); rho_E_V(); biased(); ohmic(); iv_compare()
