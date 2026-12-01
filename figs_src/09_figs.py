"""Figures for note 09 (MOS capacitor). Run: py -3.13 09_figs.py

Physics every figure must satisfy (energies in eV, semiconductor E_F = 0, sigma = +1 for p-type, -1 for n-type):
 * E_F of the semiconductor is flat at every bias.  Gate Fermi level E_Fm = -e V_G (positive V_G pulls it DOWN).
 * Bulk: E_Fi = sigma*phi_f (p-type: E_Fi ABOVE E_F by e phi_fp; n-type: BELOW E_F by e phi_fn), E_C = E_Fi + Eg/2.
 * Surface potential Phi_s shifts the surface bands DOWN by e Phi_s (Phi_s>0 bends down).  Depletion: parabola
   shift(x) = -Phi_s (1 - x/x_d)^2 with x_d = sqrt(2 eps_s |Phi_s| / e N).  Accumulation: exponential over ~a Debye length.
 * Ideal capacitor (phi_m = phi_s):  V_G = V_ox + Phi_s,  V_ox = -Q'_s / C'_ox  (p-type depletion: +e N_a x_d / C'_ox).
   Oxide band edge: metal end = E_Fm + phi_m - chi_ox, semiconductor end = E_C(0) + (chi - chi_ox); their difference is eV_ox.
 * p-type regimes: accumulation Phi_s<0; depletion 0<Phi_s<phi_fp; surface intrinsic at phi_fp; weak inversion phi_fp..2phi_fp;
   threshold Phi_s = 2 phi_fp (E_Fi at the surface is phi_fp BELOW E_F).  n-type: all Phi_s signs reversed.
 * Field/potential (L13 Fig 3): E_ox constant, E_s(0) = (eps_ox/eps_s) E_ox, linear to zero at x_d; V_G = V_ox + Phi_s.
"""
from diag import *
import matplotlib.pyplot as plt

E = 1.602e-19
E0 = 8.854e-12
KT = 0.0259                       # kT/e in volts (300 K)
NI = 1.5e16
EG = 1.12
CHI = 4.01
ES = 11.7 * E0
EOX = 3.9 * E0
TOX = 20e-9
COX = EOX / TOX


def grid(w, h, rows, cols, **kw):
    fig, axs = plt.subplots(rows, cols, figsize=(w, h), squeeze=False, gridspec_kw=kw)
    fig.subplots_adjust(0.02, 0.02, 0.98, 0.96)
    for a in axs.ravel():
        a.axis("off")
    return fig, axs


def phif(N):
    return KT * np.log(N / NI)


def xd_of(Phi, N):
    return np.sqrt(2 * ES * abs(Phi) / (E * N))


# ------------------------------------------------------------------------------------------------------
# generic MOS band-diagram panel (ideal capacitor, phi_m = phi_s)
# ------------------------------------------------------------------------------------------------------
X_M, X_O, X_S0, X_S1 = -1.2, 1.0, 1.0, 6.3   # metal left edge, oxide thickness, semiconductor start / end (plot units)
XD_T = 3.1                                   # plot width of x_dT (schematic: x not to scale)
DEC = 0.9                                    # oxide conduction-band offset drawn (schematic, not the real 3.1 eV)


def mos_panel(a, sub, Phi, VG, title, sub2, charges=None, lam=0.4, show_surface_fp=False):
    sg = 1 if sub == "p" else -1
    N = 3e22
    pf = phif(N)
    EFi_b = sg * pf
    EC_b, EV_b = EFi_b + EG / 2, EFi_b - EG / 2
    depl = sg * Phi > 0
    xs = np.linspace(0, X_S1 - X_S0, 500)
    xdT = xd_of(2 * pf, N)
    if depl:
        xdp = XD_T * xd_of(Phi, N) / xdT
        shift = np.where(xs < xdp, -Phi * (1 - xs / xdp) ** 2, 0.0)
    else:
        xdp = 1.2
        shift = -Phi * np.exp(-xs / lam)
    EC, EV, EFi = EC_b + shift, EV_b + shift, EFi_b + shift
    X = X_S0 + xs
    ylo, yhi = -1.85, 3.0
    # semiconductor bands
    a.set_xlim(X_M - 0.1, X_S1 + 1.25); a.set_ylim(ylo, yhi)
    if depl:
        shade(a, X_S0, X_S0 + xdp, ylo, yhi - 0.62, BLUE_FILL, alpha=0.45)
    a.plot(X, EC, **BAND); a.plot(X, EV, **BAND)
    a.plot(X, EFi, color=MUTED, lw=0.9, ls=(0, (1, 2)))
    a.plot([X_S0, X_S1], [0, 0], color=RED, lw=1.3, ls=(0, (5, 3)))
    # metal
    EFm = -VG
    shade(a, X_M, 0, ylo, EFm, GREY_FILL)
    a.plot([X_M, 0], [EFm, EFm], color=RED, lw=1.3, ls=(0, (5, 3)))
    # oxide
    Vox = VG - Phi
    y_s = EC[0] + DEC
    y_m = EC_b + DEC - VG                    # = E_Fm + phi_m - chi_ox
    assert abs((y_m - y_s) - (-Vox)) < 1e-9
    a.add_patch(plt.Polygon([[0, ylo], [0, y_m], [X_O, y_s], [X_O, ylo]], closed=True, facecolor="#f4ecd2", edgecolor="none"))
    a.plot([0, X_O], [y_m, y_s], color=INK, lw=1.3)
    a.plot([0, 0], [ylo, y_m], color=GRID, lw=0.8); a.plot([X_O, X_O], [ylo, y_s], color=GRID, lw=0.8)
    # right-hand labels
    xr = X_S1 + 0.08
    label(a, xr, 0, r"$E_F$", color=RED, ha="left", fs=8)
    label(a, xr, EC_b + 0.12, r"$E_C$", ha="left", fs=8); label(a, xr, EV_b - 0.02, r"$E_V$", ha="left", fs=8)
    label(a, xr, EFi_b + (0.0 if sg > 0 else 0.0), r"$E_{Fi}$", color=MUTED, ha="left", fs=8)
    label(a, X_M + 0.05, EFm + (0.12 if EFm > 0 else -0.12), r"$E_{Fm}$", color=RED, ha="left", fs=8, va="bottom" if EFm > 0 else "top")
    # region names
    label(a, -0.1 + X_M / 2 + 0.05, ylo + 0.18, "M", fs=9, color=MUTED, fontweight="bold")
    label(a, X_O / 2, ylo + 0.18, "O", fs=9, color=MUTED, fontweight="bold")
    label(a, 3.7, ylo + 0.18, "S (p-type)" if sub == "p" else "S (n-type)", fs=9, color=MUTED, fontweight="bold")
    # eV_G
    if abs(VG) > 0.04:
        a.plot([X_M, -0.1], [0, 0], color=GRID, lw=0.9, ls=(0, (3, 3)))
        dim(a, -0.38, 0, EFm, None)
        label(a, -0.45, EFm / 2, r"$eV_G$", ha="right", fs=8)
    # eV_ox
    if abs(Vox) > 0.04:
        xo = 1.3
        a.plot([0, xo + 0.08], [y_m, y_m], color=GRID, lw=0.8, ls=(0, (3, 3)))
        a.plot([X_O, xo + 0.08], [y_s, y_s], color=GRID, lw=0.8, ls=(0, (3, 3)))
        dim(a, xo, y_s, y_m, None)
        label(a, xo + 0.1, (y_s + y_m) / 2, r"$eV_{ox}$", ha="left", fs=8)
    # e Phi_s
    if abs(Phi) > 0.04:
        xp_ = X_S0 + max(xdp, 1.0) + 0.75
        a.plot([X_S0, xp_ + 0.1], [EC_b, EC_b], color=GRID, lw=0.8, ls=(0, (3, 3)))
        a.plot([X_S0, xp_ + 0.1], [EC[0], EC[0]], color=GRID, lw=0.8, ls=(0, (3, 3)))
        dim(a, xp_, EC[0], EC_b, None)
        label(a, xp_ + 0.09, (EC[0] + EC_b) / 2, r"$e\Phi_s$", ha="left", fs=8)
    # e phi_f in the bulk
    xb = X_S1 - 0.55
    dim(a, xb, 0, EFi_b, None)
    label(a, xb + 0.08, EFi_b / 2, r"$e\phi_{fp}$" if sub == "p" else r"$e\phi_{fn}$", ha="left", fs=8)
    if show_surface_fp:
        xs_ = X_S0 + 1.1
        dim(a, xs_, 0, EFi[0], None)
        label(a, xs_ + 0.08, EFi[0] / 2 - 0.02, r"$e\phi_{fp}$" if sub == "p" else r"$e\phi_{fn}$", ha="left", fs=8, va="center")
    # carriers at the surface
    if charges == "acc_p":
        for xx in np.linspace(0.04, 0.45, 5): dot(a, X_S0 + xx, np.interp(xx, xs, EV) + 0.08, True, BLUE, 12)
    if charges == "inv_n":
        for xx in np.linspace(0.04, 0.4, 5): dot(a, X_S0 + xx, np.interp(xx, xs, EC) - 0.08, True, BLUE, 12)
    if charges == "acc_n":
        for xx in np.linspace(0.04, 0.45, 5): dot(a, X_S0 + xx, np.interp(xx, xs, EC) + 0.08, True, BLUE, 12)
    if charges == "inv_p":
        for xx in np.linspace(0.04, 0.4, 5): dot(a, X_S0 + xx, np.interp(xx, xs, EV) + 0.08, False, GREEN, 12)
    if charges == "inv_p_acc":
        pass
    label(a, (X_M + X_S1) / 2 + 0.3, yhi - 0.02, title, fs=9, fontweight="bold")
    label(a, (X_M + X_S1) / 2 + 0.3, yhi - 0.3, sub2, fs=8, color=MUTED)


def mos_set(sub, name, w=7.2, h=6.3):
    fig, axs = grid(w, h, 2, 2, hspace=0.04, wspace=0.05)
    N = 3e22
    pf = phif(N)
    sg = 1 if sub == "p" else -1
    xdT = xd_of(2 * pf, N)
    f = "fp" if sub == "p" else "fn"
    # (a) accumulation
    VGa = -0.55 * sg
    Pa = -0.12 * sg
    # depletion Phi_s = 0.55 phi_f, threshold, onset
    Pd = sg * 0.55 * pf
    VGd = sg * (E * N * xd_of(Pd, N) / COX) + Pd
    Pc = sg * pf
    VGc = sg * (E * N * xd_of(Pc, N) / COX) + Pc
    Pt = sg * 2 * pf
    VGt = sg * (E * N * xdT / COX) + Pt
    if sub == "p":
        mos_panel(axs[0, 0], sub, Pa, VGa, "(a) Accumulation", r"$V_G<0$, $\Phi_s<0$, $p_s>N_a$", charges="acc_p")
        mos_panel(axs[0, 1], sub, Pd, VGd, "(b) Depletion", r"$V_G>0$, $0<\Phi_s<\phi_{fp}$, $n_s<p_s<N_a$")
        mos_panel(axs[1, 0], sub, Pc, VGc, "(c) Onset of inversion", r"$\Phi_s=\phi_{fp}$, surface intrinsic, $n_s=p_s=n_i$")
        mos_panel(axs[1, 1], sub, Pt, VGt, "(d) Threshold, $V_G=V_T$", r"$\Phi_s=2\phi_{fp}$, $n_s=N_a$", charges="inv_n", show_surface_fp=True)
    else:
        mos_panel(axs[0, 0], sub, Pa, VGa, "(a) Accumulation", r"$V_G>0$, $\Phi_s>0$, $n_s>N_d$", charges="acc_n")
        mos_panel(axs[0, 1], sub, Pd, VGd, "(b) Depletion", r"$V_G<0$, $-\phi_{fn}<\Phi_s<0$, $p_s<n_s<N_d$")
        mos_panel(axs[1, 0], sub, Pc, VGc, "(c) Onset of inversion", r"$\Phi_s=-\phi_{fn}$, surface intrinsic, $n_s=p_s=n_i$")
        mos_panel(axs[1, 1], sub, Pt, VGt, "(d) Threshold, $V_G=V_T$", r"$\Phi_s=-2\phi_{fn}$, $p_s=N_d$", charges="inv_p", show_surface_fp=True)
    save(fig, name)


# ------------------------------------------------------------------------------------------------------
# real capacitor: flat-band panel (with vacuum level, full-size oxide barrier)
# ------------------------------------------------------------------------------------------------------
def flatband():
    N = 3e22
    pf = phif(N)
    phim = 4.28
    phis = CHI + EG / 2 + pf
    phims = phim - phis                       # -0.666
    # V_G = 0: V_ox + Phi_s = -phims.  Solve  Phi + e N xd/Cox = -phims
    lo, hi = 0.0, 1.0
    for _ in range(80):
        m = (lo + hi) / 2
        if m + E * N * xd_of(m, N) / COX > -phims: hi = m
        else: lo = m
    Phi0 = lo
    Vox0 = -phims - Phi0
    print("flat-band figure: phi_s=%.3f phi_ms=%.3f Phi_s0=%.3f Vox0=%.3f xd=%.0f nm" % (phis, phims, Phi0, Vox0, xd_of(Phi0, N) * 1e9))
    CHIOX = 0.9
    fig, axs = grid(7.2, 4.9, 1, 2, wspace=0.05)
    for a, VG, Phi, title in ((axs[0, 0], 0.0, Phi0, r"(a) $V_G=0$: bands bent down"), (axs[0, 1], phims, 0.0, r"(b) $V_G=V_{FB}=\phi_{ms}$: bands flat")):
        EC_b = pf + EG / 2
        xs = np.linspace(0, X_S1 - X_S0, 500)
        xdp = XD_T * xd_of(Phi, N) / xd_of(2 * pf, N) if Phi > 0 else 1.0
        shift = np.where(xs < xdp, -Phi * (1 - xs / xdp) ** 2, 0.0) if Phi > 0 else 0 * xs
        EC, EV, EFi = EC_b + shift, EC_b - EG + shift, pf + shift
        X = X_S0 + xs
        ylo, yhi = -1.5, 5.75
        a.set_xlim(X_M - 0.1, X_S1 + 1.15); a.set_ylim(ylo, yhi)
        EFm = -VG
        Vox = VG - Phi - phims if False else (VG - phims) - Phi     # V_G -> V_G - V_FB in the ideal relation
        # oxide edge: metal end = E_Fm + phi_m - chi_ox ; semiconductor end = E_C(0) + chi - chi_ox
        y_m = EFm + phim - CHIOX
        y_s = EC[0] + CHI - CHIOX
        assert abs((y_m - y_s) - (-Vox)) < 1e-9, (y_m - y_s, Vox)
        if Phi > 0: shade(a, X_S0, X_S0 + xdp, ylo, yhi - 0.3, BLUE_FILL, alpha=0.45)
        shade(a, X_M, 0, ylo, EFm, GREY_FILL)
        a.add_patch(plt.Polygon([[0, ylo], [0, y_m], [X_O, y_s], [X_O, ylo]], closed=True, facecolor="#f4ecd2", edgecolor="none"))
        a.plot(X, EC, **BAND); a.plot(X, EV, **BAND)
        a.plot(X, EFi, color=MUTED, lw=0.9, ls=(0, (1, 2)))
        a.plot([0, X_O], [y_m, y_s], color=INK, lw=1.3)
        a.plot([X_S0, X_S1], [0, 0], color=RED, lw=1.3, ls=(0, (5, 3)))
        a.plot([X_M, 0], [EFm, EFm], color=RED, lw=1.3, ls=(0, (5, 3)))
        # vacuum level: metal flat at E_Fm + phi_m; oxide E_C,ox + chi_ox; semiconductor E_C + chi
        vm = EFm + phim
        a.plot([X_M, 0], [vm, vm], color=PURPLE, lw=1.3)
        a.plot([0, X_O], [y_m + CHIOX, y_s + CHIOX], color=PURPLE, lw=1.3)
        a.plot(X, EC + CHI, color=PURPLE, lw=1.3)
        xr = X_S1 + 0.08
        label(a, xr, 0, r"$E_F$", color=RED, ha="left", fs=8)
        label(a, xr, EC_b + 0.18, r"$E_C$", ha="left", fs=8); label(a, xr, EC_b - EG - 0.02, r"$E_V$", ha="left", fs=8)
        label(a, xr, pf + 0.1, r"$E_{Fi}$", color=MUTED, ha="left", fs=8)
        label(a, xr, EC_b + CHI, r"$E_{vac}$", color=PURPLE, ha="left", fs=8)
        label(a, X_M + 0.05, EFm + (0.12 if EFm > 0 else -0.12), r"$E_{Fm}$", color=RED, ha="left", fs=8, va="bottom" if EFm > 0 else "top")
        label(a, -0.1 + X_M / 2 + 0.05, ylo + 0.18, "M", fs=9, color=MUTED, fontweight="bold")
        label(a, X_O / 2, ylo + 0.18, "O", fs=9, color=MUTED, fontweight="bold")
        label(a, 3.7, ylo + 0.18, "S (p-type)", fs=9, color=MUTED, fontweight="bold")
        # e phi_m (metal E_F to vacuum)
        dim(a, -0.8, EFm, vm, None); label(a, -0.88, (EFm + vm) / 2, r"$e\phi_m$", ha="right", fs=8.5)
        # e chi and e phi_s in the neutral semiconductor
        dim(a, 5.55, EC_b, EC_b + CHI, None); label(a, 5.47, EC_b + CHI / 2, r"$e\chi$", ha="right", fs=8.5)
        dim(a, 4.7, 0, EC_b + CHI, None); label(a, 4.62, (EC_b + CHI) * 0.6, r"$e\phi_s$", ha="right", fs=8.5)
        # eV_G
        if abs(VG) > 0.04:
            a.plot([X_M, -0.05], [0, 0], color=GRID, lw=0.9, ls=(0, (3, 3)))
            dim(a, -0.4, 0, EFm, None)
            label(a, -0.47, EFm / 2, r"$e|V_{FB}|$" if VG < 0 else r"$eV_G$", ha="right", fs=8, va="center")
        if abs(Vox) > 0.04:
            xo = 1.3
            a.plot([0, xo + 0.08], [y_m, y_m], color=GRID, lw=0.8, ls=(0, (3, 3)))
            a.plot([X_O, xo + 0.08], [y_s, y_s], color=GRID, lw=0.8, ls=(0, (3, 3)))
            dim(a, xo, y_s, y_m, None)
            label(a, xo + 0.1, (y_s + y_m) / 2, r"$eV_{ox}$", ha="left", fs=8)
        if abs(Phi) > 0.04:
            xp_ = X_S0 + xdp + 0.75
            a.plot([X_S0, xp_ + 0.1], [EC_b, EC_b], color=GRID, lw=0.8, ls=(0, (3, 3)))
            a.plot([X_S0, xp_ + 0.1], [EC[0], EC[0]], color=GRID, lw=0.8, ls=(0, (3, 3)))
            dim(a, xp_, EC[0], EC_b, None)
            label(a, xp_ + 0.09, (EC[0] + EC_b) / 2, r"$e\Phi_s$", ha="left", fs=8)
        label(a, (X_M + X_S1) / 2 + 0.3, yhi - 0.05, title, fs=9, fontweight="bold")
    save(fig, "09_flatband")


# ------------------------------------------------------------------------------------------------------
# charge, field, potential at threshold (to scale for Example 13.A: x_dT = 9 t_ox, eps_s = 3 eps_ox)
# ------------------------------------------------------------------------------------------------------
def rho_E_V():
    t, xd = 1.0, 9.0
    ratio = 3.0                                     # eps_s / eps_ox
    Eox = 1.0
    Es0 = Eox / ratio
    Vox = Eox * t
    Phi = 0.5 * Es0 * xd                            # 1.5 Vox
    fig, axs = grid(6.4, 6.0, 3, 1, hspace=0.12)
    for a in axs[:, 0]:
        a.set_xlim(-2.6, 11.2)
        shade(a, -t, 0, -5, 5, "#f4ecd2", z=0)
        shade(a, -2.2, -t, -5, 5, GREY_FILL, z=0)
    for a, (y0, y1) in zip(axs[:, 0], ((-1.8, 2.5), (-0.28, 1.45), (-0.3, 2.95))):
        a.set_ylim(y0, y1)
        a.plot([-2.2, 10.4], [0, 0], color=GRID, lw=0.9)
        for xx in (-t, 0, xd): vline(a, xx, y0 + 0.05, y1 - 0.05)
    # charge
    a = axs[0, 0]
    a.add_patch(Rectangle((0, -1.0), xd, 1.0, facecolor=RED_FILL, edgecolor=RED, lw=1.2))
    a.plot([-t, -t], [0, 2.0], color=GREEN, lw=3.5, solid_capstyle="butt")
    label(a, -t - 0.15, 2.15, r"$+Q'_G$", color=GREEN, fs=9, ha="right")
    label(a, xd / 2, -1.45, r"$-eN_a$, width $x_{dT}$", color=RED, fs=9)
    label(a, -t - 0.15, 0.9, "gate", color=MUTED, fs=8, ha="right")
    label(a, -t / 2, 1.3, "oxide", color=MUTED, fs=7.5)
    label(a, 5.0, 1.4, "no charge in the oxide;\n$Q'_n\\approx0$ at onset of inversion", color=MUTED, fs=8)
    label(a, -2.5, 0.2, r"$\rho(x)$", fs=9.5, ha="left", zorder=20)
    # field
    a = axs[1, 0]
    x = np.linspace(-t, xd, 400)
    Ef = np.where(x < 0, Eox, Es0 * (1 - x / xd))
    a.fill_between(x, Ef, 0, where=x < 0, color="#e8c9a0", alpha=0.8); a.fill_between(x, Ef, 0, where=x >= 0, color=BLUE_FILL)
    a.plot(x, Ef, color=BLUE, lw=1.7)
    a.plot([-2.2, -t], [0, 0], color=BLUE, lw=1.7)
    label(a, -2.5, 0.35, r"$\mathcal{E}(x)$", fs=9.5, ha="left", zorder=20)
    label(a, -0.1, 1.28, r"$\mathcal{E}_{ox}=Q'_G/\varepsilon_{ox}$", color=BLUE, fs=8.5, ha="left")
    label(a, 0.35, 0.52, r"$\mathcal{E}_s(0)=\dfrac{\varepsilon_{ox}}{\varepsilon_s}\mathcal{E}_{ox}$", color=BLUE, fs=8.5, ha="left")
    label(a, 6.2, 0.3, r"area $=\Phi_s$", color=BLUE, fs=8.5)
    label(a, -t / 2 - 0.05, -0.17, r"area $=V_{ox}$", color="#9a6a1c", fs=7.5)
    a.annotate("", xy=(0.0, 0.34), xytext=(0.0, 1.0), arrowprops=dict(arrowstyle="-", lw=0))
    # potential
    a = axs[2, 0]
    VG = Vox + Phi
    xo = np.linspace(-t, 0, 50); xsi = np.linspace(0, xd, 400)
    Vo = Phi + Vox * (-xo / t)
    Vs = Phi * (1 - xsi / xd) ** 2
    a.plot([-2.2, -t], [VG, VG], color=INK, lw=1.7)
    a.plot(xo, Vo, color=INK, lw=1.7); a.plot(xsi, Vs, color=INK, lw=1.7)
    a.plot([xd, 10.4], [0, 0], color=INK, lw=1.7)
    a.plot([-t, 6], [VG, VG], color=GRID, lw=0.8, ls=(0, (3, 3))); a.plot([0, 3.5], [Phi, Phi], color=GRID, lw=0.8, ls=(0, (3, 3)))
    dim(a, 5.6, 0, VG, None); label(a, 5.7, VG * 0.5, r"$V_G=V_{ox}+\Phi_s$", ha="left", fs=8.5)
    dim(a, 3.5, 0, Phi, None); label(a, 3.6, Phi * 0.5, r"$\Phi_s=2\phi_{fp}$", ha="left", fs=8.5)
    dim(a, -t - 0.3, Phi, VG, None); label(a, -t - 0.4, (Phi + VG) / 2, r"$V_{ox}$", ha="right", fs=8.5)
    label(a, -2.5, 1.0, r"$V(x)$", fs=9.5, ha="left")
    label(a, 0, -0.2, "0", fs=8.5); label(a, xd, -0.2, r"$x_{dT}$", fs=8.5); label(a, -t, -0.2, r"$-t_{ox}$", fs=8.5)
    save(fig, "09_rho_E_V")


# ------------------------------------------------------------------------------------------------------
# C-V curve, p-type: exact low-frequency curve, high-frequency curve, deep depletion
# ------------------------------------------------------------------------------------------------------
def cv():
    N = 3e22
    pf = phif(N)
    beta = 1 / KT
    kTJ = KT * E
    p0 = N
    r = (NI / N) ** 2
    VFB = -0.71
    Phi = np.linspace(-0.45, 1.10, 6001) + 1e-7
    A = np.sqrt(2 * ES * kTJ * p0)

    def F_full(P): return np.sqrt(np.exp(-beta * P) + beta * P - 1 + r * (np.exp(beta * P) - beta * P - 1))
    def F_hole(P): return np.sqrt(np.exp(-beta * P) + beta * P - 1)
    Q = -np.sign(Phi) * A * F_full(Phi)
    dQ = -np.sign(Phi) * A * beta / (2 * F_full(Phi)) * ((1 - np.exp(-beta * Phi)) + r * (np.exp(beta * Phi) - 1))
    Cs_lf = np.abs(dQ)
    dQh = A * beta / (2 * F_hole(Phi)) * np.abs(1 - np.exp(-beta * Phi))
    Cs_hf = dQh
    VGi = Phi - Q / COX
    VG = VGi + VFB
    ser = lambda Cs: 1 / (1 / COX + 1 / Cs)
    C_lf, C_hf = ser(Cs_lf) / COX, ser(Cs_hf) / COX
    # deep depletion (no inversion layer): depletion approximation continues
    Pd = np.linspace(2 * pf, 6.0, 300)
    xdd = xd_of(Pd, N)
    VGd = Pd + E * N * xdd / COX + VFB
    Cdd = (1 / (1 / COX + xdd / ES)) / COX
    xdT = xd_of(2 * pf, N)
    VT = E * N * xdT / COX + 2 * pf + VFB
    Cmin = (1 / (1 / COX + xdT / ES)) / COX
    LD = np.sqrt(ES * kTJ / (E * E * N))
    Cfb = (1 / (1 / COX + LD / ES)) / COX
    i0 = np.argmin(np.abs(Phi))
    print("C-V check: phi_fp=%.4f xdT=%.1f nm VT=%.3f Cmin/Cox=%.3f CFB/Cox=%.3f (numeric C_LF at VFB %.3f, C_HF %.3f) LD=%.1f nm"
          % (pf, xdT * 1e9, VT, Cmin, Cfb, C_lf[i0], C_hf[i0], LD * 1e9))
    fig, ax = new(6.2, 3.7, xlim=(-3.1, 4.6), ylim=(-0.2, 1.28))
    # regions
    for x0, x1, lab in ((-3.0, VFB, "accumulation"), (VFB, VT, "depletion"), (VT, 4.2, "inversion")):
        shade(ax, x0, x1, 0, 1.2, GREY_FILL if lab == "depletion" else "white", alpha=0.7, z=0)
        label(ax, (x0 + x1) / 2, 1.2 + 0.04, lab, fs=8.5, color=MUTED, va="bottom")
    for xx in (VFB, VT): vline(ax, xx, 0, 1.2)
    sel = (VG > -3.0) & (VG < 4.2)
    ax.plot(VG[sel], C_lf[sel], color=BLUE, lw=1.9)
    # high frequency: same curve in accumulation and depletion, flat in inversion
    ax.plot(VG[sel], C_hf[sel], color=GREEN, lw=1.9, ls=(0, (6, 2)))
    sd = (VGd > VT) & (VGd < 4.2)
    ax.plot(VGd[sd], Cdd[sd], color=RED, lw=1.7, ls=(0, (1.5, 1.5)))
    # axes
    axes(ax, -3.05, -0.08, 4.55, 1.22, xlabel=r"$V_G$", ylabel=r"$C'/C'_{ox}$", origin=(-3.05, 0))
    for yv, tx in ((1.0, r"$1$  ($C'_{ox}$)"), (Cfb, r"$C'_{FB}/C'_{ox}=%.2f$" % Cfb), (Cmin, r"$C'_{min}/C'_{ox}=%.2f$" % Cmin)):
        ax.plot([-3.05, 4.1], [yv, yv], color=GRID, lw=0.8, ls=(0, (3, 3)))
    label(ax, 4.15, 1.0, r"$C'_{ox}$", ha="left", fs=8.5)
    label(ax, 4.15, Cfb, r"$C'_{FB}$", ha="left", fs=8.5)
    label(ax, 4.15, Cmin - 0.0, r"$C'_{min}$", ha="left", fs=8.5)
    ax.plot([VFB], [Cfb], "o", color=INK, ms=3.5)
    label(ax, VFB, -0.07, r"$V_{FB}$", fs=9, va="top"); label(ax, VT, -0.07, r"$V_T$", fs=9, va="top")
    label(ax, 1.0, 0.70, r"low frequency", color=BLUE, fs=8.5, ha="left")
    label(ax, 2.3, 0.405, r"high frequency", color=GREEN, fs=8.5, ha="left", va="bottom")
    label(ax, 1.9, 0.07, r"deep depletion (fast sweep)", color=RED, fs=8.5, ha="left")
    save(fig, "09_cv")


if __name__ == "__main__":
    mos_set("p", "09_mos_p")
    mos_set("n", "09_mos_n")
    flatband()
    rho_E_V()
    cv()
