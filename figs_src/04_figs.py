"""Figures for note 04 (carriers, doping, Hall effect). Run: py -3.13 04_figs.py

Physics every figure must satisfy (written before drawing):
 * Carrier counting: n(E) = g_C(E) f(E),  p(E) = g_V(E) [1 - f(E)] with g ~ sqrt(distance from the band edge), f the
   REAL Fermi function.  Product of a rising sqrt and a falling exponential => a HUMP: zero at the edge, peak at
   E_C + kT/2 (for g f ~ sqrt(x) e^{-x}), decaying within a few kT.  Moving E_F up by dE multiplies n by e^{dE/kT}
   and divides p by the same factor.  Intrinsic: E_F at mid-gap (equal masses drawn), equal areas.
 * Arrhenius: ln n vs 1/T, hot on the left.  Freeze-out slope -(E_C-E_D)/2k (uncompensated) is much SHALLOWER than the
   intrinsic slope -E_g/2k; plateau n = N_d between.  n(T) solved from full charge neutrality.
 * Hall bar: current J along +x, B along +z (out of page).  p-type: holes drift +x, F = q v x B points -y, holes pile up
   on the -y face, E_y points +y.  n-type: electrons drift -x, F still -y, electrons pile on -y face, E_y points -y.
 * Band positions: n-type E_F between E_i and E_C (E_C - E_F = kT ln N_C/N_d), p-type between E_V and E_i; donor level
   just below E_C, acceptor level just above E_V.
NB mathtext lacks \\propto, \\sqrt, \\gg here: use literal characters / powers instead.
"""
from diag import *
from matplotlib.patches import Circle

kB_eV = 8.617333e-5


# ---------------------------------------------------------------- 1. counting carriers: g, f, g*f, humps
def carriers():
    Eg, kT = 1.0, 0.0259
    EV, EC = 0.0, Eg
    ylo, yhi = -0.30, Eg + 0.30
    E = np.linspace(ylo, yhi, 1400)
    L = 0.30                               # energy range over which sqrt DOS is drawn
    def gC(E): return np.where(E > EC, np.sqrt(np.clip((E - EC) / L, 0, None)), 0.0)
    def gV(E): return np.where(E < EV, np.sqrt(np.clip((EV - E) / L, 0, None)), 0.0)
    fig = plt.figure(figsize=(7.0, 5.3))
    W, H = 0.185, 0.385
    xs = [0.075, 0.30, 0.525]
    rows = [(0.535, "Intrinsic", 0.5 * Eg), (0.075, "n-type", 0.5 * Eg + 0.10)]
    axs = {}
    for r, (b, name, EF) in enumerate(rows):
        for c, x in enumerate(xs):
            a = fig.add_axes([x, b, W, H]); a.set_xlim(0, 1.05); a.set_ylim(ylo, yhi)
            a.axis("off"); axs[(r, c)] = a
            a.add_patch(Rectangle((0, EC), 1.05, yhi - EC, facecolor=GREY_FILL, edgecolor="none", zorder=0))
            a.add_patch(Rectangle((0, ylo), 1.05, EV - ylo, facecolor=GREY_FILL, edgecolor="none", zorder=0))
            a.plot([0, 0], [ylo, yhi], color=INK, lw=0.9)
            a.plot([0, 1.05], [EC, EC], color=INK, lw=0.8); a.plot([0, 1.05], [EV, EV], color=INK, lw=0.8)
            a.plot([0, 1.05], [EF, EF], color=RED, lw=1.0, ls=(0, (5, 3)))
        fF = fermi(E, EF, kT)
        a = axs[(r, 0)]
        a.plot(gC(E), E, color=BLUE, lw=1.8); a.plot(gV(E), E, color=BLUE, lw=1.8)
        label(a, -0.08, EC, r"$E_C$", ha="right", fs=9); label(a, -0.08, EV, r"$E_V$", ha="right", fs=9)
        label(a, -0.08, EF, r"$E_F$", ha="right", fs=9, color=RED)
        label(a, -0.5, (ylo + yhi) / 2, name, fs=10, fontweight="bold", color=INK, rotation=90)
        a = axs[(r, 1)]
        a.plot(fF, E, color=INK, lw=1.8)
        label(a, 0.5, EF + 0.07, r"$f=\frac{1}{2}$" if False else "", fs=8)
        a.plot([0.5], [EF], "o", color=RED, ms=3.5)
        # products on a common scale per row
        n_e = gC(E) * fF
        p_e = gV(E) * (1 - fF)
        sc = max(n_e.max(), p_e.max())
        a = axs[(r, 2)]
        a.fill_betweenx(E, 0, n_e / sc, where=E > EC, color=BLUE_FILL); a.plot(n_e / sc, E, color=BLUE, lw=1.6)
        a.fill_betweenx(E, 0, p_e / sc, where=E < EV, color=RED_FILL); a.plot(p_e / sc, E, color=RED, lw=1.6)
        label(a, 0.55, EC + 0.17, r"area $=n$", color=BLUE, fs=8.5, ha="left")
        label(a, 0.55, EV - 0.17, r"area $=p$", color=RED, fs=8.5, ha="left")
        if r == 1: label(a, 0.55, EV - 0.25, "(much smaller)", color=RED, fs=7.5, ha="left")
        print(name, "n/p area ratio = %.2f ; peak of n hump at E_C + %.2f kT" %
              (np.trapezoid(n_e, E) / np.trapezoid(p_e, E), (E[np.argmax(n_e)] - EC) / kT))
    for c, t in enumerate([r"density of states $g(E)$", r"Fermi function $f(E)$", r"$g f$ and $g(1-f)$"]):
        label(axs[(0, c)], 0.5, yhi + 0.02, t, fs=8.5, va="bottom")
    for r in (0, 1):
        a = axs[(r, 1)]; label(a, 0.02, -0.26, "0", fs=7.5, va="center"); label(a, 1.0, -0.26, "1", fs=7.5, va="center")
    # zoom of one hump: x = (E-E_C)/kT  (bottom right)
    a = fig.add_axes([0.775, 0.085, 0.215, 0.27]); a.axis("off")
    x = np.linspace(0, 8, 400)
    a.set_xlim(-0.9, 8.9); a.set_ylim(-0.6, 1.85)
    arrow(a, 0, 0, 8.5, 0, lw=1.0, ms=7); arrow(a, 0, 0, 0, 1.7, lw=1.0, ms=7)
    a.plot(x, np.sqrt(x) * 0.55, color=GRID, lw=1.3, ls=(0, (4, 2)))
    a.plot(x, np.exp(-x) * 1.6, color=MUTED, lw=1.3, ls=(0, (4, 2)))
    h = np.sqrt(x) * np.exp(-x) / (np.sqrt(0.5) * np.exp(-0.5)) * 1.25
    a.fill_between(x, h, 0, color=BLUE_FILL); a.plot(x, h, color=BLUE, lw=2.0)
    vline(a, 0.5, 0, 1.25); label(a, 0.5, -0.2, "1/2", fs=8, va="center")
    label(a, 8.5, -0.2, r"$(E-E_C)/k_BT$", fs=8, ha="right", va="center")
    label(a, 2.3, 1.5, "hump " + r"$=g\,f$" "\npeak at " + r"$E_C+k_BT/2$", color=BLUE, fs=8, ha="left", va="center")
    label(a, 7.2, 1.0, "g ~ sqrt(E-E$_C$)", color=MUTED, fs=7.5, ha="right")
    label(a, 3.6, 0.45, r"$f\approx e^{-(E-E_F)/k_BT}$", color=MUTED, fs=7.5, ha="left")
    label(a, 4.0, 2.05, "zoom at the CB edge", fs=8.5, fontweight="bold")
    t = fig.add_axes([0.775, 0.50, 0.215, 0.40]); t.axis("off"); t.set_xlim(0, 1); t.set_ylim(0, 1)
    t.text(0.0, 0.97, r"Doping moves $E_F$ by $\delta$:", fontsize=8.5, va="top")
    t.text(0.0, 0.80, r"$n \times e^{+\delta/k_BT}$", fontsize=9, va="top", color=BLUE)
    t.text(0.0, 0.64, r"$p \div e^{+\delta/k_BT}$", fontsize=9, va="top", color=RED)
    t.text(0.0, 0.46, "so " + r"$np=n_i^2$" + " is\nunchanged.", fontsize=8.5, va="top")
    t.text(0.0, 0.22, "(drawn: " + r"$\delta=0.1$ eV =" + "\n3.9 " + r"$k_BT$" + "; real doping\nshifts " + r"$E_F$" + " further)", fontsize=7.5, va="top", color=MUTED)
    save(fig, "04_carriers")


# ---------------------------------------------------------------- 2. E_F position in n, intrinsic, p
def ef_bands():
    fig, ax = new(6.8, 2.7, xlim=(-0.4, 14.3), ylim=(-0.62, 1.85))
    Eg = 1.2
    specs = [("n-type", 0.5 * Eg + 0.28), ("intrinsic", 0.5 * Eg), ("p-type", 0.5 * Eg - 0.28)]
    for i, (name, EF) in enumerate(specs):
        x0 = 0.9 + i * 4.4; x1 = x0 + 3.2
        shade(ax, x0, x1, Eg, Eg + 0.28, GREY_FILL); shade(ax, x0, x1, -0.28, 0, GREY_FILL)
        ax.plot([x0, x1], [Eg, Eg], **BAND); ax.plot([x0, x1], [0, 0], **BAND)
        ax.plot([x0, x1], [0.5 * Eg] * 2, color=MUTED, lw=1.0, ls=(0, (2, 2)))
        ax.plot([x0, x1], [EF, EF], color=RED, lw=1.5, ls=(0, (5, 3)))
        label(ax, x1 + 0.08, Eg, r"$E_C$", ha="left", fs=9); label(ax, x1 + 0.08, 0, r"$E_V$", ha="left", fs=9)
        label(ax, x1 + 0.08, EF + (0.0 if i != 1 else 0.0), r"$E_F$" if i != 1 else r"$E_F=E_{Fi}$", ha="left", fs=9, color=RED)
        if i != 1: label(ax, x1 + 0.08, 0.5 * Eg + (-0.06 if i == 0 else 0.06), r"$E_{Fi}$", ha="left", fs=8, color=MUTED)
        label(ax, (x0 + x1) / 2, 1.72, name, fs=10, fontweight="bold")
    # donor / acceptor levels
    ax.plot([0.9, 0.9 + 3.2], [Eg - 0.06] * 2, color=GREEN, lw=1.2, ls=(0, (1, 2)))
    label(ax, 0.82, Eg - 0.06, r"$E_D$", ha="right", fs=8.5, color=GREEN)
    ax.plot([9.7, 9.7 + 3.2], [0.06] * 2, color=GREEN, lw=1.2, ls=(0, (1, 2)))
    label(ax, 9.62, 0.06, r"$E_A$", ha="right", fs=8.5, color=GREEN)
    # n-type dimensions
    x = 0.9 + 2.85
    dim(ax, x, 0.5 * Eg + 0.28, Eg, None, color=BLUE)
    label(ax, x - 0.1, 1.04, r"$E_C-E_F$", ha="right", fs=8, color=BLUE)
    dim(ax, 0.9 + 0.35, 0.5 * Eg, 0.5 * Eg + 0.28, None, color=RED)
    label(ax, 0.9 + 0.45, 0.74, r"$k_BT\ln\frac{N_d}{n_i}$", ha="left", fs=8, color=RED)
    x = 9.7 + 2.85
    dim(ax, x, 0, 0.5 * Eg - 0.28, None, color=BLUE)
    label(ax, x - 0.1, 0.16, r"$E_F-E_V$", ha="right", fs=8, color=BLUE)
    dim(ax, 9.7 + 0.35, 0.5 * Eg - 0.28, 0.5 * Eg, None, color=RED)
    label(ax, 9.7 + 0.45, 0.46, r"$k_BT\ln\frac{N_a}{n_i}$", ha="left", fs=8, color=RED)
    label(ax, 2.5, -0.45, r"$E_C-E_F=k_BT\ln\frac{N_C}{N_d}$", fs=8.5)
    label(ax, 11.3, -0.45, r"$E_F-E_V=k_BT\ln\frac{N_V}{N_a}$", fs=8.5)
    label(ax, 6.9, -0.45, r"$E_{Fi}=\frac{E_C+E_V}{2}+\frac{k_BT}{2}\ln\frac{N_V}{N_C}$", fs=8.5)
    save(fig, "04_ef")


# ---------------------------------------------------------------- 3. Arrhenius plot with full charge neutrality
def arrhenius():
    Nd = 5e20                        # m^-3  (= 5e14 cm^-3, as in lecture 9 Fig. 4)
    Ed = 0.045                       # E_C - E_D (eV), phosphorus in Si
    Eg = 1.12
    def NC(T): return 2.8e25 * (T / 300) ** 1.5
    def NV(T): return 1.04e25 * (T / 300) ** 1.5
    def ni(T): return np.sqrt(NC(T) * NV(T)) * np.exp(-Eg / (2 * kB_eV * T))
    def solve(T, Na=0.0):
        kT = kB_eV * T
        lo, hi = np.log(1e8), np.log(1e28)
        for _ in range(200):
            mid = 0.5 * (lo + hi); n = np.exp(mid)
            Ndp = Nd / (1 + 2 * (n / NC(T)) * np.exp(Ed / kT))
            rhs = Ndp - Na + ni(T) ** 2 / n
            if n > rhs: hi = mid
            else: lo = mid
        return np.exp(0.5 * (lo + hi))
    xT = np.linspace(1.15, 45.0, 600)     # 1000/T
    T = 1000.0 / xT
    n = np.array([solve(t) for t in T]) * 1e-6      # cm^-3
    nic = ni(T) * 1e-6
    Na = 5e19                       # compensating acceptors (10 % of N_d)
    nc = np.array([solve(t, Na) for t in T]) * 1e-6
    fo = np.sqrt(NC(T) * Nd / 2) * np.exp(-Ed / (2 * kB_eV * T)) * 1e-6
    fig, ax = plt.subplots(figsize=(5.0, 3.2))
    fig.subplots_adjust(0.13, 0.14, 0.97, 0.93)
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    ax.spines["left"].set_color(INK); ax.spines["bottom"].set_color(INK)
    ax.set_yscale("log")
    ax.set_xlim(0, 46); ax.set_ylim(1e7, 3e16)
    ax.plot(xT, nic, color=MUTED, lw=1.1, ls=(0, (4, 3)))
    ax.plot(xT[xT > 14], fo[xT > 14], color=MUTED, lw=1.1, ls=(0, (4, 3)))
    ax.axhline(Nd * 1e-6, xmin=0.0, xmax=0.5, color=GRID, lw=0.8, ls=(0, (2, 3)))
    ax.plot(xT, n, color=BLUE, lw=2.3)
    ax.plot(xT, nc, color=RED, lw=1.8, ls=(0, (5, 2)))
    ax.set_xlabel(r"$1000/T$  (K$^{-1}$)    hot $\leftarrow$    $\rightarrow$ cold", fontsize=9)
    ax.set_ylabel(r"$n$  (cm$^{-3}$, log scale)", fontsize=9)
    ax.tick_params(labelsize=8, colors=INK)
    def at(xv, arr): return float(np.interp(xv, xT, arr))
    # slope numbers: d log10 n / d(1000/T)
    s_i = -(Eg / (2 * kB_eV)) / np.log(10) / 1000
    s_f = -(Ed / (2 * kB_eV)) / np.log(10) / 1000
    print("slopes (decades per unit of 1000/T): intrinsic %.2f, freeze-out %.3f, ratio %.1f" % (s_i, s_f, s_i / s_f))
    ax.text(4.2, 2e9, "intrinsic: " + r"slope $=-E_g/2k$", color=INK, fontsize=8.5, ha="left")
    ax.text(2.6, 1.5e15, r"extrinsic: $n\approx N_d$ (all donors ionised)", color=BLUE, fontsize=8.5, ha="left")
    ax.text(31.5, at(31, n) * 8, "freeze-out: " + r"slope $=-(E_C-E_D)/2k$" "\n(~25x shallower than intrinsic)", color=INK, fontsize=8.5, ha="left", va="bottom")
    ax.text(33.0, 4e8, "compensated ($N_a=0.1N_d$, dashed):\nslope $-(E_C-E_D)/k$ while $n$ << $N_a$", color=RED, fontsize=8, ha="right", va="top")
    ax.annotate("", xy=(8.6, 3e14), xytext=(10.8, 3e14), arrowprops=dict(arrowstyle="-", color="none"))
    save(fig, "04_arrhenius")


# ---------------------------------------------------------------- 4. Hall bars (p-type and n-type)
def hall():
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.9))
    fig.subplots_adjust(0.01, 0.01, 0.99, 0.99, wspace=0.04)
    for a, typ in zip(axs, ("p", "n")):
        a.set_xlim(-1.4, 9.2); a.set_ylim(-2.6, 4.4); a.axis("off"); a.set_aspect("equal")
        w = 2.4; L = 7.0
        a.add_patch(Rectangle((0, 0), L, w, facecolor=BLUE_FILL, edgecolor=BLUE, lw=1.4))
        # current: always +x
        arrow(a, 0.4, 1.2, 6.6, 1.2, color=BLUE, lw=1.6, ms=11)
        label(a, 3.5, 1.52, r"$J_x$  (+x)", color=BLUE, fs=9)
        # carriers: p: + drift +x ; n: - drift -x (drawn with small arrow)
        sgn = +1 if typ == "p" else -1
        for xc in (1.5, 3.2, 4.9):
            a.add_patch(Circle((xc, 0.62), 0.2, facecolor="white", edgecolor=RED if typ == "p" else PURPLE, lw=1.2, zorder=4))
            label(a, xc, 0.62, "+" if typ == "p" else "−", fs=9, color=RED if typ == "p" else PURPLE)
            arrow(a, xc + sgn * 0.3, 0.62, xc + sgn * 0.85, 0.62, color=INK, lw=0.9, ms=7)
        label(a, 3.5, 1.95, "carriers drift " + ("+x" if typ == "p" else "-x") + r"  ($v_x$)", fs=8, color=INK)
        # force on carriers
        arrow(a, 6.0, 0.9, 6.0, 0.15, color=GREEN, lw=1.4, ms=9)
        label(a, 6.2, 0.5, r"$F$", color=GREEN, fs=9, ha="left")
        # charge pile-up: bottom face (-y) gets the carrier sign
        for xc in np.linspace(0.5, 6.5, 9):
            label(a, xc, -0.32, "+" if typ == "p" else "−", fs=10, color=RED if typ == "p" else PURPLE)
            label(a, xc, w + 0.32, "−" if typ == "p" else "+", fs=10, color=PURPLE if typ == "p" else RED)
        # E_y field arrow
        ys, ye = (0.1, 2.3) if typ == "p" else (2.3, 0.1)
        arrow(a, 7.6, ys + (0.1 if typ == "p" else -0.1), 7.6, ye, color=INK, lw=1.4, ms=9)
        label(a, 7.8, 1.2, r"$E_y$", ha="left", fs=9)
        # B out of page
        a.add_patch(Circle((8.3, 3.7), 0.38, facecolor="white", edgecolor=INK, lw=1.2))
        a.add_patch(Circle((8.3, 3.7), 0.08, facecolor=INK, edgecolor=INK))
        label(a, 8.8, 3.7, r"$B_z$", ha="left", fs=9)
        # width and axes
        hdim(a, 0, L, -1.45, r"length $l$", fs=8, above=False)
        arrow(a, -0.55, 0, -0.55, w, color=MUTED, both=True, ms=6, lw=0.9)
        label(a, -0.7, w / 2, r"$w$", ha="right", fs=9, color=MUTED)
        label(a, 3.5, 4.0, ("p-type: " if typ == "p" else "n-type: ") + ("holes" if typ == "p" else "electrons") + " pile up on the lower face",
              fs=8.5, fontweight="bold")
        arrow(a, -1.2, -2.3, -0.2, -2.3, lw=1.0, ms=7); arrow(a, -1.2, -2.3, -1.2, -1.3, lw=1.0, ms=7)
        label(a, -0.1, -2.3, "x", ha="left", fs=8); label(a, -1.2, -1.2, "y", va="bottom", fs=8)
        label(a, 3.6, -2.3, r"$V_H=E_y w$;  " + ("lower face +" if typ == "p" else "lower face −") + r",  $R_H=" + ("+1/pe" if typ == "p" else "-1/ne") + "$",
              fs=8.5, color=INK)
    save(fig, "04_hall")


if __name__ == "__main__":
    carriers(); ef_bands(); arrhenius(); hall()
