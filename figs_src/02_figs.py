"""Figures for note 02 (atoms, bonding and bands). Run: py -3.13 02_figs.py"""
from diag import *

HC = 1239.84   # eV nm


# ---------- 1. Hydrogen 1s: |psi|^2 and radial probability P(r) ----------
# Physics: psi = (pi a^3)^(-1/2) exp(-r/a): max at r=0, monotonic decay; |psi|^2 ~ exp(-2r/a);
# P(r) = 4 pi r^2 |psi|^2 = (4 r^2/a^3) exp(-2r/a): zero at r=0, maximum EXACTLY at r=a, mean <r> = 3a/2;
# integral of P dr = 1.
def h1s():
    r = np.linspace(0, 5.2, 600)
    psi2 = np.exp(-2 * r)                      # |psi|^2 in units of |psi(0)|^2
    P = 4 * r ** 2 * np.exp(-2 * r)            # a * P(r)
    assert abs(np.trapezoid(P, r) - 1) < 2e-3 and abs(r[np.argmax(P)] - 1) < 0.01
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.7))
    fig.subplots_adjust(0.02, 0.05, 0.98, 0.95, wspace=0.12)
    for a in (a1, a2): a.axis("off")
    a1.set_xlim(-0.8, 5.9); a1.set_ylim(-0.38, 1.35)
    arrow(a1, -0.1, 0, 5.5, 0, lw=1.0, ms=8); arrow(a1, 0, -0.05, 0, 1.25, lw=1.0, ms=8)
    a1.plot(r, np.exp(-r), color=GREEN, lw=1.7); a1.plot(r, psi2, color=BLUE, lw=1.9)
    label(a1, 5.5, -0.13, r"$r/a$", fs=9, ha="right"); label(a1, 0.05, 1.3, "", fs=8)
    label(a1, 1.5, 0.62, r"$\psi/\psi(0)=e^{-r/a}$", color=GREEN, fs=9, ha="left")
    label(a1, 1.7, 0.38, r"$|\psi|^2/|\psi(0)|^2=e^{-2r/a}$", color=BLUE, fs=9, ha="left")
    label(a1, 0.0, 1.32, r"largest at the nucleus", fs=8.5, color=MUTED, ha="left", va="bottom")
    for t in (1, 2, 3, 4, 5): label(a1, t, -0.13, str(t), fs=8, color=MUTED)
    a2.set_xlim(-0.8, 5.9); a2.set_ylim(-0.38, 1.35)
    arrow(a2, -0.1, 0, 5.5, 0, lw=1.0, ms=8); arrow(a2, 0, -0.05, 0, 1.25, lw=1.0, ms=8)
    a2.plot(r, P, color=PURPLE, lw=1.9); a2.fill_between(r, 0, P, color=PURPLE, alpha=0.10, lw=0)
    label(a2, 5.5, -0.13, r"$r/a$", fs=9, ha="right")
    mx = 4 * np.exp(-2)
    vline(a2, 1.0, 0, mx + 0.1); a2.plot([1.0], [mx], "o", color=PURPLE, ms=4)
    label(a2, 1.0, -0.13, r"$a$", fs=9, color=PURPLE)
    label(a2, 1.12, 0.78, r"maximum at $r_{max}=a$", fs=8.5, color=PURPLE, ha="left")
    label(a2, 2.9, 0.42, r"$P(r)=4\pi r^2|\psi|^2$", fs=9, color=PURPLE, ha="left")
    label(a2, 0.0, 1.32, r"zero at $r=0$ (shell volume $\to0$)", fs=8.5, color=MUTED, ha="left", va="bottom")
    vline(a2, 1.5, 0, 0.0)
    save(fig, "02_h1s")


# ---------- 2. H2+ LCAO: psi+-, |psi+-|^2 along the line through the protons ----------
# Physics: psi1, psi2 ~ exp(-|x -+ d/2|) (1s tails, cusp at each proton); psi+ = C(psi1+psi2): no node, charge
# piles up between protons; psi- = C(psi1-psi2): node at the midpoint, zero charge there.
# |psi+-|^2 = C^2 (psi1^2 + psi2^2 +- 2 psi1 psi2); C^2 ~ 1/2. Reference: no-overlap sum (psi1^2+psi2^2)/2.
def lcao():
    d = 2.0
    x = np.linspace(-4.2, 4.2, 900)
    p1 = np.exp(-np.abs(x + d / 2)); p2 = np.exp(-np.abs(x - d / 2))
    C = 1 / np.sqrt(2)
    pp, pm = C * (p1 + p2), C * (p1 - p2)
    ref = (p1 ** 2 + p2 ** 2) / 2
    fig, axs = plt.subplots(2, 2, figsize=(7.0, 3.9), gridspec_kw=dict(hspace=0.12, wspace=0.12))
    fig.subplots_adjust(0.02, 0.03, 0.98, 0.95)
    for a in axs.ravel():
        a.axis("off"); a.set_xlim(-4.6, 4.8)
        a.plot([-4.3, 4.3], [0, 0], color=GRID, lw=0.9)
        for xp in (-d / 2, d / 2): a.plot([xp], [0], "o", color=RED, ms=5, zorder=5)
    (a1, a2), (b1, b2) = axs
    for a in (a1, a2): a.set_ylim(-0.95, 1.2)
    for a in (b1, b2): a.set_ylim(-0.12, 1.05)
    a1.plot(x, pp, color=BLUE, lw=1.9); a1.plot(x, C * p1, color=GRID, lw=0.9, ls=(0, (3, 2))); a1.plot(x, C * p2, color=GRID, lw=0.9, ls=(0, (3, 2)))
    a2.plot(x, pm, color=GREEN, lw=1.9); a2.plot(x, C * p1, color=GRID, lw=0.9, ls=(0, (3, 2))); a2.plot(x, -C * p2, color=GRID, lw=0.9, ls=(0, (3, 2)))
    label(a1, 0, 1.13, r"bonding  $\psi_+=C(\psi_1+\psi_2)$", fs=9, color=BLUE, va="bottom")
    label(a2, 0, 1.13, r"antibonding  $\psi_-=C(\psi_1-\psi_2)$", fs=9, color=GREEN, va="bottom")
    label(a2, -1.9, -0.45, "node at midpoint", fs=8, color=GREEN); a2.plot([0], [0], "o", mfc="white", mec=GREEN, ms=5, zorder=6)
    b1.plot(x, pp ** 2, color=BLUE, lw=1.9); b1.fill_between(x, 0, pp ** 2, color=BLUE, alpha=0.12, lw=0)
    b2.plot(x, pm ** 2, color=GREEN, lw=1.9); b2.fill_between(x, 0, pm ** 2, color=GREEN, alpha=0.12, lw=0)
    for b in (b1, b2): b.plot(x, ref, color=MUTED, lw=1.0, ls=(0, (4, 2)))
    label(b1, 0.0, 0.93, r"charge piles up between the protons", fs=8, color=BLUE)
    label(b2, 0.0, 0.83, r"no charge midway: protons repel", fs=8, color=GREEN)
    label(b1, 3.0, 0.36, r"$|\psi_+|^2$", fs=9, color=BLUE, ha="left")
    label(b2, 3.0, 0.36, r"$|\psi_-|^2$", fs=9, color=GREEN, ha="left")
    label(b1, -4.55, 0.55, "", fs=8)
    label(b2, -4.4, 0.62, "grey dashed: no overlap,\n" + r"$(\psi_1^2+\psi_2^2)/2$", fs=7.5, color=MUTED, ha="left", va="center")
    for a in axs.ravel(): label(a, -d / 2, -0.07 if a in (b1, b2) else -0.2, "", fs=8)
    save(fig, "02_lcao")


# ---------- 3. Two-level splitting: schematic + vs separation ----------
# Physics: E+- = E0 -+ Delta exp(-d/d0) (overlap decays exponentially); bonding lower, antibonding higher;
# both -> E0 at large d. Two electrons (up, down) both occupy the bonding level in H2.
def split():
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.9), gridspec_kw=dict(width_ratios=[1, 1.05], wspace=0.18))
    fig.subplots_adjust(0.02, 0.06, 0.98, 0.97)
    for a in (a1, a2): a.axis("off")
    a1.set_xlim(0, 10); a1.set_ylim(-1.9, 2.1)
    E0 = 0.0
    a1.plot([0.4, 2.4], [E0, E0], color=INK, lw=2); a1.plot([7.6, 9.6], [E0, E0], color=INK, lw=2)
    a1.plot([3.7, 6.3], [1.25, 1.25], color=RED, lw=2.2); a1.plot([3.7, 6.3], [-1.25, -1.25], color=GREEN, lw=2.2)
    for xe, ye, c in ((2.4, 0, INK),):
        pass
    for (x0, y0, x1, y1) in ((2.4, 0, 3.7, 1.25), (2.4, 0, 3.7, -1.25), (7.6, 0, 6.3, 1.25), (7.6, 0, 6.3, -1.25)):
        a1.plot([x0, x1], [y0, y1], color=GRID, lw=0.9, ls=(0, (3, 3)))
    label(a1, 1.4, 0.35, "atom A", fs=8.5); label(a1, 8.6, 0.35, "atom B", fs=8.5)
    label(a1, 5.0, 1.62, r"antibonding $E_-$ (empty)", fs=8.5, color=RED)
    label(a1, 5.0, -1.62, r"bonding $E_+$", fs=8.5, color=GREEN)
    label(a1, 5.0, -0.97, r"$\uparrow\downarrow$", fs=11, color=GREEN)
    a1.plot([4.0, 4.0], [-1.25, 1.25], color="none")
    # splitting vs d
    a2.set_xlim(-1.2, 8.6); a2.set_ylim(-2.2, 2.4)
    d = np.linspace(0.3, 7.0, 200)
    D = 2.0 * np.exp(-d / 1.6)
    arrow(a2, -0.1, -2.0, 8.0, -2.0, lw=1.0, ms=8); arrow(a2, 0, -2.05, 0, 2.2, lw=1.0, ms=8)
    a2.plot(d, D, color=RED, lw=1.9); a2.plot(d, -D, color=GREEN, lw=1.9)
    a2.plot([0, 7.4], [0, 0], color=MUTED, lw=0.8, ls=(0, (3, 3)))
    label(a2, 7.5, 0.0, "isolated\nlevel", fs=8, color=MUTED, ha="left")
    label(a2, 7.95, -2.0 - 0.28, r"$d$", fs=9, ha="center"); label(a2, 0, 2.3, "energy", fs=8.5, va="bottom")
    label(a2, 1.9, 1.5, "antibonding", fs=8.5, color=RED, ha="left"); label(a2, 1.9, -1.5, "bonding", fs=8.5, color=GREEN, ha="left")
    save(fig, "02_split")


# ---------- 4. Si band formation vs interatomic spacing ----------
# Physics (schematic, as in lecture 4): isolated 3s (2N states) and 3p (6N states) levels on the right; as spacing
# falls each broadens into a band, 3p more (outer, larger overlap). The bands overlap near d_c; at the crystal
# (equilibrium) spacing they re-split (sp3 hybridisation) into a lower band of 4N bonding states (VB, full) and an
# upper band of 4N antibonding states (CB, empty), gap Eg between. The shaded VB/CB bars are drawn ON the equilibrium
# line and use the SAME edge curves, so they match the band edges there.
def bands():
    Es, Ep = 0.0, 3.0
    d = np.linspace(0.40, 2.6, 800)
    d_eq = 0.52
    ws = 1.8 * np.exp(-(d - d_eq) / 0.40); wp = 3.0 * np.exp(-(d - d_eq) / 0.40)
    s_top, s_bot = Es + ws, Es - ws
    p_bot, p_top = Ep - wp, Ep + wp
    # avoided crossing of the s-band top and p-band bottom (sp3 hybridisation) with coupling Delta
    Dl = 0.3
    c = 0.5 * (s_top + p_bot); u = p_bot - s_top
    root = np.sqrt((u / 2) ** 2 + Dl ** 2)
    vb_top, cb_bot = c - root, c + root
    i = np.argmin(np.abs(d - d_eq))
    assert cb_bot[i] > vb_top[i] > s_bot[i] and p_top[i] > cb_bot[i]
    print('Eg at eq (schematic units):', cb_bot[i]-vb_top[i])
    fig, ax = new(6.4, 3.7, xlim=(-0.2, 7.6), ylim=(-2.9, 7.0))
    x = (d - d.min()) / (d.max() - d.min()) * 6.0 + 0.4       # plot coordinate; small spacing on the left
    xeq = x[i]
    axes(ax, 0.2, -2.7, 6.9, 6.9, xlabel="", ylabel="", origin=(0.2, -2.7))
    label(ax, 3.5, -3.05, "interatomic spacing  (isolated atoms on the right)", fs=8.5)
    label(ax, 0.2, 6.95, "energy", fs=8.5, va="bottom", ha="center")
    ax.fill_between(x, s_bot, vb_top, color=BLUE_FILL, lw=0); ax.fill_between(x, cb_bot, p_top, color=RED_FILL, lw=0)
    ax.plot(x, s_bot, color=BLUE, lw=1.5); ax.plot(x, vb_top, color=BLUE, lw=1.5)
    ax.plot(x, cb_bot, color=RED, lw=1.5); ax.plot(x, p_top, color=RED, lw=1.5)
    # equilibrium line and bars (same curves)
    vline(ax, xeq, -2.7, 6.6, color=INK, ls=(0, (4, 3)), lw=1.0)
    shade(ax, xeq - 0.16, xeq + 0.16, s_bot[i], vb_top[i], "#9db9e0", z=3); shade(ax, xeq - 0.16, xeq + 0.16, cb_bot[i], p_top[i], "#f0b79c", z=3)
    label(ax, xeq + 0.1, 6.75, "equilibrium spacing", fs=8.5, ha="left")
    ax.text(xeq + 0.9, s_bot[i] + 0.1, "VB: $4N$ states,\nfull (bonding)", fontsize=8.5, color=BLUE, va="center", ha="left")
    ax.text(xeq + 0.9, p_top[i] - 0.9, "CB: $4N$ states,\nempty (antibonding)", fontsize=8.5, color=RED, va="center", ha="left")
    xg = xeq - 0.08
    dim(ax, xg, vb_top[i], cb_bot[i], None); label(ax, xeq + 0.1, 0.5 * (vb_top[i] + cb_bot[i]), r"$E_g$", fs=9, ha="left")
    # isolated levels on the right
    xr = x[-1]
    ax.plot([xr - 0.5, xr], [Es, Es], color=INK, lw=1.8); ax.plot([xr - 0.5, xr], [Ep, Ep], color=INK, lw=1.8)
    label(ax, xr + 0.08, Es, r"3s ($2N$ states)", fs=8.5, ha="left"); label(ax, xr + 0.08, Ep, r"3p ($6N$ states)", fs=8.5, ha="left")
    save(fig, "02_bands")


# ---------- 5. Hydrogen levels and Balmer transitions ----------
def hlevels():
    En = lambda n: -13.6 / n ** 2
    fig, ax = new(5.2, 3.6, xlim=(-1.4, 6.3), ylim=(-14.4, 1.4))
    nud = {5: 0.28, 4: -0.12, 3: 0.0, 2: 0.0, 1: 0.0}
    for n in range(1, 6):
        ax.plot([0, 4.6], [En(n), En(n)], color=INK, lw=1.4)
        label(ax, -0.1, En(n) + nud[n], rf"$n={n}$", ha="right", fs=8)
        label(ax, 4.7, En(n) + nud[n], rf"${En(n):.2f}$ eV" if n > 1 else r"$-13.6$ eV", ha="left", fs=8, color=MUTED)
    ax.plot([0, 4.6], [0, 0], color=INK, lw=1.4, ls=(0, (4, 2)))
    label(ax, -0.1, 0.3, r"$n=\infty$", ha="right", fs=8); label(ax, 4.7, 0.3, "0 (ionised)", ha="left", fs=8, color=MUTED)
    cols = {3: RED, 4: GREEN, 5: PURPLE}
    xs = {5: 1.0, 4: 2.2, 3: 3.4}
    for n in (5, 4, 3):
        dE = En(n) - En(2); lam = HC / dE
        arrow(ax, xs[n], En(n), xs[n], En(2), color=cols[n], lw=1.5, ms=9)
        label(ax, xs[n], En(2) - 0.35, rf"${n}\to2$" + "\n" + rf"${dE:.2f}$ eV" + "\n" + rf"{lam:.0f} nm", ha="center", va="top", fs=8, color=cols[n])
    save(fig, "02_hlevels")


if __name__ == "__main__":
    h1s(); lcao(); split(); bands(); hlevels()
