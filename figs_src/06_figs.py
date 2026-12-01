"""Figures for note 06 (p-n junction electrostatics). Run: py -3.13 06_figs.py"""
from diag import *

# Common junction: p side on the LEFT, n side on the RIGHT, Na = 2 Nd -> xn = 2 xp.
Na, Nd = 2.0, 1.0
xp, xn = 1.0, 2.0


# ---------- 1. Equilibrium band diagram ----------
def band_eq():
    Eg = 1.12
    EF = 0.0
    EVp = -0.15                 # E_F - E_V = 0.15 eV on p side
    ECp = EVp + Eg              # 0.97
    ECn = 0.20                  # E_C - E_F = 0.20 eV on n side
    Vbi = ECp - ECn             # 0.77 eV
    x = np.linspace(-4, 5, 600)
    V = depletion_profile(x, xp, xn, Vbi, Na, Nd)   # potential rises p -> n
    Ec = ECp - V; Ev = Ec - Eg                       # electron energy = -eV
    fig, ax = new(6.4, 3.0, xlim=(-4.6, 6.6), ylim=(-1.45, 1.25))
    shade(ax, -xp, xn, -1.25, 1.12, BLUE_FILL)
    ax.plot(x, Ec, **BAND); ax.plot(x, Ev, **BAND)
    level(ax, -4, 5, EF, None, color=RED, dashed=True, lw=1.3)
    label(ax, 5.15, EF, "E_F", color=RED, ha="left")
    label(ax, -4.1, ECp, "E_C", ha="right")
    label(ax, -4.1, EVp, "E_V", ha="right")
    label(ax, 5.15, ECn, "E_C", ha="left"); label(ax, 5.15, ECn - Eg, "E_V", ha="left")
    # eVbi dimension
    ax.plot([xn, 5.6], [ECp, ECp], color=GRID, lw=0.9, ls=(0, (3, 3)))
    dim(ax, 5.55, ECn, ECp, r"$eV_{bi}$", side="right")
    label(ax, -2.6, 0.45, "p", fs=11, fontweight="bold"); label(ax, 3.6, -0.55, "n", fs=11, fontweight="bold")
    label(ax, -xp, 1.19, r"$-x_p$", fs=8.5); label(ax, xn, 1.19, r"$x_n$", fs=8.5)
    label(ax, (xn - xp) / 2, -1.36, "depletion region", color=BLUE, fs=8.5)
    # E_C - E_F and E_F - E_V marks
    dim(ax, -3.3, EVp, EF, None)
    label(ax, -3.35, 0.16, r"$k_BT\,\ln(N_V/N_a)$", fs=8, ha="left", va="bottom")
    dim(ax, 4.2, EF, ECn, "", side="right")
    label(ax, 4.0, 0.42, r"$k_BT\,\ln(N_C/N_d)$", fs=8, ha="center")
    save(fig, "06_band_eq")


# ---------- 2. rho, E, V for an abrupt junction ----------
def rho_E_V():
    x = np.linspace(-3, 4, 800)
    fig, axs = panels(6.0, 5.4, 3, hspace=0.18)
    xl = (-3.6, 4.9)
    for a in axs: a.set_xlim(*xl)
    # rho
    a = axs[0]; a.set_ylim(-2.6, 1.6)
    a.plot([-3, 4], [0, 0], color=GRID, lw=0.9)
    a.add_patch(Rectangle((-xp, -Na), xp, Na, facecolor=RED_FILL, edgecolor=RED, lw=1.2))
    a.add_patch(Rectangle((0, 0), xn, Nd, facecolor=GREEN_FILL, edgecolor=GREEN, lw=1.2))
    label(a, -0.5, -Na - 0.32, r"$-eN_a$", color=RED, fs=8.5)
    label(a, 1.0, Nd + 0.3, r"$+eN_d$", color=GREEN, fs=8.5)
    label(a, -3.35, 0.0, r"$\rho(x)$", ha="right", fs=9.5)
    label(a, -2.2, 0.55, "p (neutral)", color=MUTED, fs=8); label(a, 3.2, 0.55, "n (neutral)", color=MUTED, fs=8)
    for xx, t in [(-xp, r"$-x_p$"), (0, "0"), (xn, r"$x_n$")]:
        vline(a, xx, -2.4, 1.4)
    # E field (negative: points from n to p, i.e. -x)
    a = axs[1]; a.set_ylim(-2.6, 0.9)
    E = np.where((x > -xp) & (x <= 0), -Na * (x + xp), 0.0)
    E = np.where((x > 0) & (x < xn), -Nd * (xn - x), E)
    a.plot([-3, 4], [0, 0], color=GRID, lw=0.9)
    a.fill_between(x, E, 0, color=BLUE_FILL)
    a.plot(x, E, color=BLUE, lw=1.6)
    label(a, -3.35, 0.0, r"$\mathcal{E}(x)$", ha="right", fs=9.5)
    label(a, 0.0, -2.38, r"$-|\mathcal{E}_{max}|$ at $x=0$", color=BLUE, fs=8.5)
    label(a, 2.75, -0.95, r"area $= V_{bi}-V_a$", color=BLUE, fs=8.5, ha="left")
    for xx in (-xp, 0, xn): vline(a, xx, -2.4, 0.7)
    # V(x)
    a = axs[2]; a.set_ylim(-0.25, 1.25)
    V = depletion_profile(x, xp, xn, 1.0, Na, Nd)
    a.plot(x, V, color=INK, lw=1.6)
    label(a, -3.35, 0.5, r"$V(x)$", ha="right", fs=9.5)
    for xx in (-xp, 0, xn): vline(a, xx, -0.2, 1.15)
    a.plot([0], [1 / 3], "o", color=PURPLE, ms=3.5)
    label(a, 0.15, 1 / 3 - 0.1, r"$V(0)=V_{bi}/3$", color=PURPLE, fs=8, ha="left")
    a.plot([xn, 4.4], [1, 1], color=GRID, lw=0.9, ls=(0, (3, 3)))
    dim(a, 4.4, 0, 1, r"$V_{bi}-V_a$", side="right", fs=8.5)
    label(a, -xp, -0.2, r"$-x_p$", fs=8.5); label(a, 0, -0.2, "0", fs=8.5); label(a, xn, -0.2, r"$x_n$", fs=8.5)
    save(fig, "06_rho_E_V")


# ---------- 3. 1/C'^2 vs reverse bias ----------
def cv_plot():
    fig, ax = new(4.2, 2.5, xlim=(-1.6, 5.4), ylim=(-0.5, 3.4))
    axes(ax, -1.4, -0.2, 5.0, 3.2, xlabel=r"$V_R$", ylabel=r"$1/C'^2$", origin=(0, 0))
    Vbi = 0.8; slope = 0.5
    v = np.linspace(0, 4.6, 50)
    ax.plot(v, slope * (v + Vbi), color=BLUE, lw=1.8)
    ax.plot([-Vbi, 0], [0, slope * Vbi], color=BLUE, lw=1.2, ls=(0, (4, 3)))
    ax.plot([-Vbi], [0], "o", color=RED, ms=4)
    label(ax, -Vbi, -0.3, r"$-V_{bi}$", color=RED, fs=8.5)
    # slope triangle
    ax.plot([2.5, 3.7, 3.7], [slope * 3.3, slope * 3.3, slope * 4.5], color=MUTED, lw=0.9)
    label(ax, 3.8, slope * 3.9, r"slope $=\dfrac{2}{e\varepsilon_s N_{light}}$", ha="left", fs=8.5)
    save(fig, "06_cv")


# ---------- 4. Linearly graded junction ----------
def graded():
    W = 2.0
    x = np.linspace(-2.2, 2.2, 400)
    fig, axs = panels(5.0, 3.0, 2, hspace=0.15)
    for a in axs: a.set_xlim(-2.9, 2.9)
    a = axs[0]; a.set_ylim(-1.4, 1.4)
    rho = np.where(np.abs(x) < W / 2, x, 0.0)
    a.plot([-2.2, 2.2], [0, 0], color=GRID, lw=0.9)
    a.fill_between(x, rho, 0, where=rho < 0, color=RED_FILL); a.fill_between(x, rho, 0, where=rho > 0, color=GREEN_FILL)
    a.plot(x, rho, color=INK, lw=1.5)
    label(a, -2.5, 0, r"$\rho=eax$", ha="right", fs=9)
    label(a, -W / 2, 0.35, r"$-W/2$", fs=8.5); label(a, W / 2, -0.35, r"$W/2$", fs=8.5)
    a = axs[1]; a.set_ylim(-0.75, 0.25)
    E = np.where(np.abs(x) < W / 2, 0.5 * (x**2 - (W / 2) ** 2), 0.0)
    a.plot([-2.2, 2.2], [0, 0], color=GRID, lw=0.9)
    a.fill_between(x, E, 0, color=BLUE_FILL); a.plot(x, E, color=BLUE, lw=1.5)
    label(a, -2.5, -0.1, r"$\mathcal{E}(x)$", ha="right", fs=9)
    label(a, 0, -0.66, r"$|\mathcal{E}_{max}|=eaW^2/8\varepsilon_s$", color=BLUE, fs=8.5)
    save(fig, "06_graded")


if __name__ == "__main__":
    band_eq(); rho_E_V(); cv_plot(); graded()
