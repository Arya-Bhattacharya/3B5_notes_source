"""Figures for note 01 (quantum mechanics). Run: py -3.13 01_figs.py"""
from diag import *

HB2M = 1.0   # units with hbar^2/2m = 1  ->  E = k^2 (inside a V=0 region), kappa^2 = V0 - E


# ---------- 1. Infinite well: levels 1:4:9, psi_n and |psi_n|^2 ----------
# Physics: E_n = n^2 E_1 (so levels drawn at 1, 4, 9; spacings 3, 5 = (2n+1)E_1);
# psi_n = sqrt(2/L) sin(n pi x/L): n half-wavelengths, n-1 interior nodes, zero at walls;
# |psi_2|^2 vanishes at the centre; classical probability is flat = 1/L.
def inf_well():
    fig, ax = new(6.6, 3.6, xlim=(-0.45, 4.4), ylim=(-1.2, 11.3))
    L = 1.0
    x = np.linspace(0, L, 300)
    cols = [BLUE, GREEN, PURPLE]
    # walls
    for xw in (0, L):
        ax.plot([xw, xw], [-0.5, 11.0], color=INK, lw=2.2)
    ax.plot([0, L], [0, 0], color=INK, lw=1.2)
    ax.plot([-0.12, 0], [-0.5, -0.5], color=INK, lw=0)
    label(ax, 0.5, 11.0, r"$V=\infty$ walls, $V=0$ inside", fs=8, color=MUTED, va="bottom")
    for n, c in zip((1, 2, 3), cols):
        E = n * n
        ax.plot([0, L], [E, E], color=c, lw=1.0, ls=(0, (4, 2)))
        psi = np.sqrt(2) * np.sin(n * np.pi * x / L)
        ax.plot(x, E + 0.95 * psi, color=c, lw=1.8)
        label(ax, -0.08, E, rf"$n={n}$", ha="right", fs=8.5, color=c)
        label(ax, 1.08, E, rf"$E_{n}={n*n}E_1$" if n > 1 else r"$E_1$", ha="left", fs=8.5, color=c)
    # level spacing annotations
    dim(ax, 1.62, 1, 4, r"$3E_1$", side="right", fs=8, color=MUTED)
    dim(ax, 1.62, 4, 9, r"$5E_1$", side="right", fs=8, color=MUTED)
    label(ax, 0.0, -0.95, r"$0$", fs=8.5); label(ax, 1.0, -0.95, r"$L$", fs=8.5)
    # right-hand part: |psi|^2
    x0 = 2.6
    xs = x0 + x
    for base, n, c in ((7.6, 3, PURPLE), (4.0, 2, GREEN), (0.4, 1, BLUE)):
        ax.plot([x0 - 0.1, x0 + L + 0.1], [base, base], color=GRID, lw=0.9)
        ax.plot(xs, base + 1.35 * 2 * np.sin(n * np.pi * x / L) ** 2, color=c, lw=1.8)
        ax.fill_between(xs, base, base + 1.35 * 2 * np.sin(n * np.pi * x / L) ** 2, color=c, alpha=0.12, lw=0)
        ax.plot([x0, x0 + L], [base + 1.35, base + 1.35], color=MUTED, lw=1.0, ls=(0, (3, 3)))
        label(ax, x0 - 0.12, base + 0.7, rf"$|\psi_{n}|^2$", ha="right", fs=8.5, color=c)
    label(ax, x0 + L + 0.08, 4.0 + 1.35, "classical:\nflat", ha="left", fs=8, color=MUTED)
    label(ax, x0 + 0.5, 4.0 - 0.55, r"zero at centre", fs=8, color=GREEN)
    ax.plot([x0 + 0.5], [4.0], "o", color=GREEN, ms=3.5)
    save(fig, "01_inf_well")


# ---------- 2. Finite well: solve even/odd conditions, draw psi with exponential tails ----------
# Physics: inside k^2 = E (units hbar^2/2m = 1), outside kappa^2 = V0 - E. Matching psi and psi' at the walls:
# even: kappa = k tan(kL/2); odd: kappa = -k cot(kL/2). All finite-well levels lie below the infinite-well levels
# (pi n/L)^2; the tails decay as exp(-kappa x); the n-th state has n-1 nodes.
def finite_well_levels(V0, L=1.0):
    k0 = np.sqrt(V0)
    out = []

    def f_even(k): return np.sqrt(np.maximum(V0 - k * k, 0)) - k * np.tan(k * L / 2)
    def f_odd(k): return np.sqrt(np.maximum(V0 - k * k, 0)) + k / np.tan(k * L / 2)

    def roots(f, lo, hi, n=4000):
        ks = np.linspace(lo, hi, n)
        vs = f(ks)
        r = []
        for i in range(n - 1):
            if np.isfinite(vs[i]) and np.isfinite(vs[i + 1]) and vs[i] * vs[i + 1] < 0 and abs(vs[i] - vs[i + 1]) < 50:
                a, b = ks[i], ks[i + 1]
                for _ in range(60):
                    m = 0.5 * (a + b)
                    if f(a) * f(m) <= 0: b = m
                    else: a = m
                r.append(0.5 * (a + b))
        return r

    ev = roots(f_even, 1e-3, k0 - 1e-9)
    od = roots(f_odd, 1e-3, k0 - 1e-9)
    for k in ev: out.append((k, "even"))
    for k in od: out.append((k, "odd"))
    out.sort()
    return out


def finite_well():
    V0, L = 100.0, 1.0
    lev = finite_well_levels(V0, L)
    assert len(lev) == 4, lev
    fig, ax = new(6.0, 3.9, xlim=(-1.6, 2.75), ylim=(-12, 118))
    xl = np.linspace(-0.6, 0, 100); xr = np.linspace(L, L + 0.6, 100); xi = np.linspace(0, L, 300)
    shade(ax, -0.6, 0, 0, V0, GREY_FILL); shade(ax, L, L + 0.6, 0, V0, GREY_FILL)
    ax.plot([-0.6, 0, 0, L, L, L + 0.6], [V0, V0, 0, 0, V0, V0], color=INK, lw=2.0)
    label(ax, -0.3, V0 + 5, r"$V_0$", fs=9, va="bottom"); label(ax, 0.5, -7, r"$V=0$", fs=8.5, color=MUTED)
    label(ax, 0.0, -7, r"$0$", fs=8.5); label(ax, L, -7, r"$L$", fs=8.5)
    cols = [BLUE, GREEN, PURPLE]
    for n in (1, 2, 3):
        k, par = lev[n - 1]
        E = k * k
        kap = np.sqrt(V0 - E)
        c = cols[n - 1]
        if par == "even":
            f_in = lambda x: np.cos(k * (x - L / 2)); edge = np.cos(k * L / 2); sgnR = 1; sgnL = 1
        else:
            f_in = lambda x: np.sin(k * (x - L / 2)); edge = np.sin(k * L / 2); sgnR = 1; sgnL = -1  # psi(L)=+edge, psi(0)=-edge
        amp = 11.0
        yl = E + amp * (sgnL * edge) * np.exp(kap * xl)            # x<0, decays toward -inf
        yr = E + amp * (sgnR * edge) * np.exp(-kap * (xr - L))
        yi = E + amp * f_in(xi)
        ax.plot(np.r_[xl, xi, xr], np.r_[yl, yi, yr], color=c, lw=1.8)
        ax.plot([-0.6, L + 0.6], [E, E], color=c, lw=0.8, ls=(0, (4, 2)))
        # infinite-well level for comparison
        Einf = (n * np.pi / L) ** 2
        ax.plot([0.02, L - 0.02], [Einf, Einf], color=MUTED, lw=1.0, ls=(0, (1, 2)))
        label(ax, L + 0.66, E, rf"$E_{n}={E:.0f}$", ha="left", fs=8.5, color=c)
        label(ax, -0.66, Einf, rf"$\infty$-well: {Einf:.0f}", ha="right", fs=7.5, color=MUTED)
    label(ax, 0.5, 112, r"units: $\hbar^2/2m=1$, $L=1$, $V_0=100$", fs=8, color=MUTED, va="center")
    # tail annotation
    label(ax, 1.25, 80, r"tails: $e^{-\kappa x}$", fs=8.5, color=PURPLE, ha="left")
    ax.annotate("", xy=(1.17, 61), xytext=(1.3, 73), arrowprops=dict(arrowstyle="-|>", color=PURPLE, lw=0.8))
    save(fig, "01_finite_well")


# ---------- 3. Step and barrier ----------
# Units hbar^2/2m = 1. psi = A e^{jkx} + B e^{-jkx} left of step; matching psi, psi' at x=0 (and x=a).
def solve_step(E, V0):
    k1 = np.sqrt(E + 0j)
    if E > V0:
        k2 = np.sqrt(E - V0 + 0j)
        B = (k1 - k2) / (k1 + k2); C = 2 * k1 / (k1 + k2)
        R = abs(B) ** 2; T = (k2.real / k1.real) * abs(C) ** 2
        assert abs(R + T - 1) < 1e-12 and abs(T - 4 * k1.real * k2.real / (k1.real + k2.real) ** 2) < 1e-12
        return k1, k2, B, C
    kap = np.sqrt(V0 - E)
    B = (1j * k1 + kap) / (1j * k1 - kap); C = 1 + B
    assert abs(abs(B) - 1) < 1e-12
    return k1, kap, B, C


def step_barrier():
    fig, axs = plt.subplots(3, 1, figsize=(6.4, 5.4), sharex=False, gridspec_kw=dict(hspace=0.12))
    fig.subplots_adjust(0.03, 0.03, 0.97, 0.97)
    for a in axs: a.axis("off")
    # (a) E > V0
    E, V0 = 2.0, 1.0
    k1, k2, B, C = solve_step(E, V0)
    a = axs[0]; a.set_xlim(-7, 7.6); a.set_ylim(-1.0, 3.3)
    xl = np.linspace(-6.5, 0, 500); xr = np.linspace(0, 6.5, 500)
    shade(a, 0, 6.8, 0, V0, GREY_FILL); a.plot([-6.8, 0, 0, 6.8], [0, 0, V0, V0], color=INK, lw=1.8)
    a.plot([-6.8, 6.8], [E, E], color=RED, lw=0.9, ls=(0, (4, 2)))
    psi_l = np.exp(1j * k1 * xl) + B * np.exp(-1j * k1 * xl); psi_r = C * np.exp(1j * k2 * xr)
    s = 0.55
    a.plot(xl, E + s * psi_l.real, color=BLUE, lw=1.6); a.plot(xr, E + s * psi_r.real, color=BLUE, lw=1.6)
    label(a, 7.0, E, r"$E$", color=RED, ha="left", fs=9); label(a, 7.0, V0, r"$V_0$", ha="left", fs=9)
    label(a, -6.8, 3.05, r"(a)  $E>V_0$: partial reflection, longer wavelength", ha="left", fs=8.5, color=INK)
    label(a, -3.3, -0.55, r"$k_1=(2mE)^{1/2}/\hbar$", fs=8.5, color=MUTED); label(a, 3.3, -0.55, r"$k_2=[2m(E-V_0)]^{1/2}/\hbar<k_1$", fs=8.5, color=MUTED)
    # (b) E < V0
    E, V0 = 1.0, 2.0
    k1, kap, B, C = solve_step(E, V0)
    a = axs[1]; a.set_xlim(-7, 7.6); a.set_ylim(-1.0, 3.3)
    xl = np.linspace(-6.5, 0, 500); xr = np.linspace(0, 6.5, 500)
    shade(a, 0, 6.8, 0, V0, GREY_FILL); a.plot([-6.8, 0, 0, 6.8], [0, 0, V0, V0], color=INK, lw=1.8)
    a.plot([-6.8, 6.8], [E, E], color=RED, lw=0.9, ls=(0, (4, 2)))
    psi_l = np.exp(1j * k1 * xl) + B * np.exp(-1j * k1 * xl); psi_r = C * np.exp(-kap * xr)
    a.plot(xl, E + s * psi_l.real, color=BLUE, lw=1.6); a.plot(xr, E + s * psi_r.real, color=BLUE, lw=1.6)
    a.plot(xr, E + s * abs(C) * np.exp(-kap * xr), color=BLUE, lw=0.8, ls=(0, (3, 2)))
    a.plot(xr, E - s * abs(C) * np.exp(-kap * xr), color=BLUE, lw=0.8, ls=(0, (3, 2)))
    label(a, 7.0, E, r"$E$", color=RED, ha="left", fs=9); label(a, 7.0, V0, r"$V_0$", ha="left", fs=9)
    label(a, -6.8, 3.05, r"(b)  $E<V_0$: total reflection ($|B|=|A|$), decays as $e^{-\kappa x}$", ha="left", fs=8.5, color=INK)
    hdim(a, 0, 1 / kap, 0.55, None, color=BLUE)
    label(a, 0.5 / kap, 0.30, r"$1/\kappa$", fs=8, color=BLUE)
    # (c) barrier
    E, V0, aw = 1.0, 2.0, 1.5
    k = np.sqrt(E); kap = np.sqrt(V0 - E)
    # x<0: e^{jkx}+B e^{-jkx};  0<x<a: C e^{-kap x}+D e^{kap x};  x>a: F e^{jkx}  (A = 1)
    # equations: (x=0 psi) 1 + B = C + D -> B - C - D = -1 ; (x=0 psi') jk(1 - B) = kap(-C + D) -> -jkB + kapC - kapD = -jk
    M = np.array([[1, -1, -1, 0],
                  [-1j * k, kap, -kap, 0],
                  [0, np.exp(-kap * aw), np.exp(kap * aw), -np.exp(1j * k * aw)],
                  [0, -kap * np.exp(-kap * aw), kap * np.exp(kap * aw), -1j * k * np.exp(1j * k * aw)]], dtype=complex)
    rhs = np.array([-1, -1j * k, 0, 0], dtype=complex)
    B, C, D, F = np.linalg.solve(M, rhs)
    T_num = abs(F) ** 2
    T_exact = 1 / (1 + (k * k + kap * kap) ** 2 * np.sinh(kap * aw) ** 2 / (4 * k * k * kap * kap))
    assert abs(T_num - T_exact) < 1e-10 and abs(abs(B) ** 2 + T_num - 1) < 1e-10
    print("barrier T =", T_num)
    a = axs[2]; a.set_xlim(-7, 7.6); a.set_ylim(-1.0, 3.3)
    xl = np.linspace(-6.5, 0, 500); xm = np.linspace(0, aw, 200); xr = np.linspace(aw, 6.5, 500)
    shade(a, 0, aw, 0, V0, GREY_FILL)
    a.plot([-6.8, 0, 0, aw, aw, 6.8], [0, 0, V0, V0, 0, 0], color=INK, lw=1.8)
    a.plot([-6.8, 6.8], [E, E], color=RED, lw=0.9, ls=(0, (4, 2)))
    pl = np.exp(1j * k * xl) + B * np.exp(-1j * k * xl); pm = C * np.exp(-kap * xm) + D * np.exp(kap * xm); pr = F * np.exp(1j * k * xr)
    a.plot(xl, E + s * pl.real, color=BLUE, lw=1.6); a.plot(xm, E + s * pm.real, color=BLUE, lw=1.6); a.plot(xr, E + s * pr.real, color=BLUE, lw=1.6)
    label(a, 7.0, E, r"$E$", color=RED, ha="left", fs=9); label(a, 7.0, V0, r"$V_0$", ha="left", fs=9)
    label(a, -6.8, 3.05, r"(c)  barrier of width $a$, $E<V_0$: tunnelling, transmitted wave smaller", ha="left", fs=8.5, color=INK)
    hdim(a, 0, aw, 2.45, None, color=MUTED); label(a, aw / 2, 2.62, r"$a$", fs=8.5, color=MUTED)
    label(a, 3.6, -0.55, r"$T=|F|^2/|A|^2$ (here 0.18)", fs=8.5, color=MUTED)
    label(a, -3.3, -0.55, "incident + reflected", fs=8.5, color=MUTED)
    save(fig, "01_step_barrier")


if __name__ == "__main__":
    inf_well(); finite_well(); step_barrier()
