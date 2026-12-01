"""Figures for note 03 (free and nearly-free electrons). Run: py -3.13 03_figs.py

Physics every figure must satisfy (written before drawing):
 * Units: k in pi/a, E in E_pi = hbar^2 (pi/a)^2 / 2m, so the free parabola is E0 = k^2 and m*/m = 2/(d2E/dk2).
 * NFE bands are the eigenvalues of a plane-wave Hamiltonian with ATTRACTIVE ion potential (Fourier
   coefficients U_G < 0): each gap at k = n pi/a STRADDLES the free parabola (lower edge ~ E0 - |U|,
   upper edge ~ E0 + |U|), and the bands rejoin the parabola away from n pi/a.
 * Extended zone: band n occupies n-1 < |k| < n.  Reduced zone: band n folded into |k| <= 1:
   odd n  |k_ext| = (n-1) + |k_r| ; even n  |k_ext| = n - |k_r|.
 * Every band has dE/dk = 0 at k = 0 (by symmetry) and at the zone edge; v = 0 there, |v| max in between.
   v rises steepest at k = 0 (m* smallest, ~m).  m* -> +inf then -inf at the inflection point.
 * Lower standing wave at the zone edge is cos^2(pi x/a) (peaks ON the ions), upper is sin^2 (BETWEEN the ions).
 * DOS: 3-D ~ E^{1/2}, 2-D constant, 1-D ~ E^{-1/2}; g(E) f(E) at 0 K is g up to E_F then zero;
   at T > 0 only a ~kT window about E_F is smeared.
NB mathtext in this font set lacks \\propto, \\sqrt, \\gg: use a literal '~' in plain text instead.
"""
from diag import *

U_FOUR = (-0.28, -0.25, -0.22)       # Fourier coefficients of the ion potential at G = 2pi/a, 4pi/a, 6pi/a (E_pi)
BCOL = {1: BLUE, 2: RED, 3: GREEN, 4: PURPLE}


def _ham_parts(M, U):
    m = np.arange(-M, M + 1)
    D = np.abs(m[:, None] - m[None, :])
    off = np.zeros((len(m), len(m)))
    for d, u in enumerate(U, start=1):
        off[D == d] = u
    return m, off


def nfe_bands(kr, nb=4, M=10, U=U_FOUR):
    """Eigenvalues (lowest nb) at reduced wavevector(s) kr (units pi/a), basis k+2m, m=-M..M."""
    kr = np.atleast_1d(kr)
    m, off = _ham_parts(M, U)
    out = np.zeros((len(kr), nb))
    for i, k in enumerate(kr):
        out[i] = np.linalg.eigvalsh(off + np.diag((k + 2 * m) ** 2))[:nb]
    return out


def nfe_vectors(k, M=10, U=U_FOUR):
    m, off = _ham_parts(M, U)
    w, v = np.linalg.eigh(off + np.diag((k + 2 * m) ** 2))
    return m, w, v


def ext_band(n, nk=401):
    """(|k_ext|, E) for band n, continuous over n-1 < |k| < n."""
    kr = np.linspace(0, 1, nk)
    E = nfe_bands(kr, nb=n)[:, n - 1]
    kext = (n - 1) + kr if n % 2 == 1 else n - kr
    o = np.argsort(kext)
    return kext[o], E[o]


def gap_edges():
    """gap n: between top of band n (at |k|=n) and bottom of band n+1 (at |k|=n)."""
    ed = {}
    for n in (1, 2, 3):
        kx, E = ext_band(n); top = E[np.argmax(kx)]
        kx2, E2 = ext_band(n + 1); bot = E2[np.argmin(kx2)]
        ed[n] = (top, bot)
    return ed


# ---------------------------------------------------------------- 1. E-k, extended and reduced zone
def ek():
    ed = gap_edges()
    for n, (lo, hi) in ed.items():            # the physics check: each gap straddles the free parabola
        assert lo < n ** 2 < hi, (n, lo, hi)
        print("gap %d at E0=%d: lower %.3f upper %.3f centre %.3f" % (n, n ** 2, lo, hi, (lo + hi) / 2))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 4.6), gridspec_kw=dict(width_ratios=[1.7, 1]))
    fig.subplots_adjust(0.01, 0.03, 0.99, 0.97, wspace=0.06)
    for a in (a1, a2): a.axis("off")
    y0, ymax = -0.9, 10.9                      # baseline of k-axis, top of axes
    # ----- extended zone
    a1.set_xlim(-3.7, 4.0); a1.set_ylim(y0 - 1.0, ymax + 0.7)
    kk = np.linspace(-3.3, 3.3, 600)
    a1.plot(kk, kk ** 2, color=MUTED, lw=1.1, ls=(0, (4, 3)), zorder=1)
    for n in (1, 2, 3, 4):
        kx, E = ext_band(n)
        sel = (np.abs(kx) <= 3.3) & (E <= ymax - 0.3)
        for s in (+1, -1):
            a1.plot(s * kx[sel], E[sel], color=BCOL[n], lw=2.0, solid_capstyle="butt", zorder=3)
    arrow(a1, -3.6, y0, 3.8, y0, lw=1.0, ms=8); arrow(a1, 0, y0, 0, ymax, lw=1.0, ms=8)
    label(a1, 3.9, y0, "k", ha="left", fs=10); label(a1, 0, ymax + 0.15, "E", va="bottom", fs=10)
    for t in range(-3, 4):
        a1.plot([t, t], [y0 - 0.12, y0 + 0.12], color=INK, lw=0.9)
        if t: label(a1, t, y0 - 0.3, (r"$%d\pi/a$" % t) if abs(t) > 1 else (r"$\pi/a$" if t > 0 else r"$-\pi/a$"), fs=8, va="top")
    for n, (lo, hi) in ed.items():            # shaded gaps at +-n pi/a
        for s in (1, -1):
            a1.add_patch(Rectangle((s * n - 0.05, lo), 0.1, hi - lo, facecolor=GREY_FILL, edgecolor="none", zorder=0))
            vline(a1, s * n, y0, lo - 0.05)
    # Delta E marks at the first gap (to the right of pi/a)
    lo, hi = ed[1]
    xm = 1.18
    arrow(a1, xm, 1.0, xm, lo, color=BLUE, lw=1.1, ms=7)
    arrow(a1, xm, 1.0, xm, hi, color=RED, lw=1.1, ms=7)
    a1.plot([0.97, xm + 0.1], [1.0, 1.0], color=MUTED, lw=0.7)
    label(a1, xm + 0.1, 0.52, r"$\Delta E$", ha="left", fs=8.5, color=BLUE)
    label(a1, xm + 0.1, 1.55, r"$\Delta E$", ha="left", fs=8.5, color=RED)
    xg = 1.95
    dim(a1, xg, lo, hi, None)
    label(a1, xg + 0.08, 1.9, r"$E_{g1}=2\Delta E$", ha="left", fs=8.5)
    a1.plot([1.0, xg], [lo, lo], color=GRID, lw=0.7); a1.plot([1.0, xg], [hi, hi], color=GRID, lw=0.7)
    label(a1, 0.0, 6.2, "dashed: free-electron\nparabola " + r"$E=\hbar^2k^2/2m$", color=MUTED, fs=8.5)
    label(a1, -1.05, ymax - 0.1, "Extended zone", fs=9.5, fontweight="bold")
    for t, s in [(0, "1st zone"), (1.5, "2nd zone"), (-1.5, "2nd zone"), (2.5, "3rd zone"), (-2.5, "3rd zone")]:
        label(a1, t, y0 - 1.0, s, fs=7.5, color=MUTED, va="center")
    label(a1, 0.0, 2.05, "band 1", color=BLUE, fs=8.5)
    label(a1, 1.7, 3.7, "band 2", color=RED, fs=8.5, ha="right")
    label(a1, 2.45, 7.3, "band 3", color=GREEN, fs=8.5, ha="left")
    # ----- reduced zone
    a2.set_xlim(-1.45, 1.8); a2.set_ylim(y0 - 1.0, ymax + 0.7)
    kr = np.linspace(-1, 1, 500)
    B = nfe_bands(np.abs(kr), nb=4)
    for n in (1, 2, 3, 4):
        sel = B[:, n - 1] <= ymax - 0.3
        a2.plot(np.where(sel, kr, np.nan), B[:, n - 1], color=BCOL[n], lw=2.0, zorder=3)
    arrow(a2, -1.35, y0, 1.55, y0, lw=1.0, ms=8); arrow(a2, 0, y0, 0, ymax, lw=1.0, ms=8)
    label(a2, 1.62, y0, "k", ha="left", fs=10); label(a2, 0, ymax + 0.15, "E", va="bottom", fs=10)
    for t, s in [(-1, r"$-\pi/a$"), (0, "0"), (1, r"$\pi/a$")]:
        a2.plot([t, t], [y0 - 0.12, y0 + 0.12], color=INK, lw=0.9); label(a2, t, y0 - 0.3, s, fs=8, va="top")
    for t in (-1, 1): vline(a2, t, y0, ymax - 0.4)
    label(a2, -0.15, ymax + 0.25, "Reduced zone", ha="right", fs=9.5, fontweight="bold")
    lo1, hi1 = ed[1]; lo2, hi2 = ed[2]
    for (x, lo_, hi_) in [(-1, lo1, hi1), (1, lo1, hi1), (0, lo2, hi2)]:
        a2.add_patch(Rectangle((x - 0.07, lo_), 0.14, hi_ - lo_, facecolor=GREY_FILL, edgecolor="none", zorder=0))
    label(a2, 1.1, lo1 - 0.05, "band 1 (VB)", color=BLUE, fs=8, ha="left", va="top")
    label(a2, 1.1, hi1 + 0.05, "band 2 (CB)", color=RED, fs=8, ha="left", va="bottom")
    label(a2, 1.1, 6.2, "band 3", color=GREEN, fs=8, ha="left")
    label(a2, -0.14, (lo2 + hi2) / 2, "gap at " + r"$k=0$", fs=7.5, ha="right", color=MUTED)
    label(a2, -1.1, (lo1 + hi1) / 2 - 0.1, "gap", fs=7.5, ha="right", color=MUTED)
    save(fig, "03_ek")


# ---------------------------------------------------------------- 2. E, v, m* in first two zones
def vm():
    zones = []
    for n in (1, 2):
        kx, E = ext_band(n, 1201)
        v = np.gradient(E, kx, edge_order=2)
        d2 = np.gradient(v, kx, edge_order=2)
        zones.append((kx, E, v, d2))
    kx, E, v, d2 = zones[0]
    print("band1: m*(0)=%.3f m ; E'' max at k=%.3f ; v max at k=%.3f" %
          (2 / d2[3], kx[3:-3][np.argmax(d2[3:-3])], kx[np.argmax(v)]))
    infl = []
    for kx, E, v, d2 in zones:
        j = np.where(np.diff(np.sign(d2[5:-5])) != 0)[0][0] + 5
        infl.append(kx[j])
    print("inflection points", infl)
    fig, axs = panels(3.7, 5.9, 3, hspace=0.10)
    xl = (-2.5, 2.8)
    ylims = [(-0.9, 5.4), (-5.2, 5.2), (-5.6, 5.6)]
    labs = [r"$E(k)$", r"$v=\hbar^{-1}\,dE/dk$", r"$m^*=\hbar^2/(d^2E/dk^2)$"]
    for a, yl, lab in zip(axs, ylims, labs):
        a.set_xlim(*xl); a.set_ylim(*yl)
        a.plot([-2.3, 2.5], [0, 0] if yl[0] < 0 < yl[1] else [yl[0] + 0.2] * 2, color=INK, lw=0.9)
        for t in (-2, -1, 1, 2): vline(a, t, yl[0] + 0.15, yl[1] - 0.15)
        label(a, -2.45, yl[1] - 0.15, lab, ha="left", fs=9, va="top", bbox=dict(fc="white", ec="none", pad=0.8), zorder=6)
    a = axs[0]
    a.plot(np.linspace(-2.3, 2.3, 100), np.linspace(-2.3, 2.3, 100) ** 2, color=MUTED, lw=0.9, ls=(0, (4, 3)))
    for kx, E, v, d2 in zones:
        for s in (1, -1): a.plot(s * kx, E, color=INK, lw=1.8)
    label(a, 0.0, 2.9, "1st zone", color=MUTED, fs=7.5)
    label(a, 1.5, 5.0, "2nd zone", color=MUTED, fs=7.5, bbox=dict(fc="white", ec="none", pad=0.5)); label(a, -1.5, 5.0, "2nd zone", color=MUTED, fs=7.5, bbox=dict(fc="white", ec="none", pad=0.5))
    a = axs[1]
    for kx, E, v, d2 in zones:
        a.plot(kx, v, color=INK, lw=1.8); a.plot(-kx, -v, color=INK, lw=1.8)
    label(a, 0.07, -2.2, r"$v=0$ at $k=0$" "\nslope " + r"$\hbar/m^*$ largest here", ha="left", fs=7.5, color=MUTED)
    a = axs[2]
    clip = 5.0
    for kx, E, v, d2 in zones:
        m = 2.0 / d2
        m[np.abs(m) > clip] = np.nan
        j = np.where(np.isfinite(m))[0]
        for s in (1, -1):
            a.plot(s * kx, m, color=INK, lw=1.8)
    for xi in infl:
        for s in (1, -1):
            for a_, yy in ((axs[0], (-0.7, 5.0)), (axs[1], (-5.0, 5.0)), (axs[2], (-5.4, 5.4))):
                a_.plot([s * xi] * 2, yy, color=RED, lw=0.9, ls=(0, (3, 3)))
    label(axs[2], 0.0, 3.3, r"$m^*(0)\approx m$", ha="center", fs=8, color=MUTED)
    label(axs[2], infl[0] - 0.06, -3.9, "inflection\n" + r"$m^*\to\pm\infty$", ha="right", fs=7.5, color=RED, bbox=dict(fc="white", ec="none", pad=0.5), zorder=6)
    label(axs[0], infl[0] - 0.06, 3.9, "inflection:\n" + r"$d^2E/dk^2=0$", ha="right", fs=7.5, color=RED, bbox=dict(fc="white", ec="none", pad=0.5), zorder=6)
    a = axs[2]
    for t, s in [(-2, r"$-2\pi/a$"), (-1, r"$-\pi/a$"), (0, "0"), (1, r"$\pi/a$"), (2, r"$2\pi/a$")]:
        label(a, t, -5.85, s, fs=8, va="top")
    label(a, 2.55, -5.6, "k", ha="left", fs=10)
    save(fig, "03_vm")


# ---------------------------------------------------------------- 3. standing waves at the zone edge
def standing():
    x = np.linspace(-0.2, 3.2, 700)       # in units of a
    m, w, vec = nfe_vectors(1.0)

    def psi(c):
        return sum(c[i] * np.exp(1j * (1.0 + 2 * m[i]) * np.pi * x) for i in range(len(m)))
    p_lo, p_hi = np.abs(psi(vec[:, 0])) ** 2, np.abs(psi(vec[:, 1])) ** 2
    s = 1.0 / max(p_lo.max(), p_hi.max()); p_lo *= s; p_hi *= s
    sel = (x > 0.6) & (x < 1.4)
    print("lower |psi|^2 peak at x/a=%.2f (ion at 1); upper at %.2f (between ions)" %
          (x[sel][np.argmax(p_lo[sel])], x[(x > 0.1) & (x < 0.9)][np.argmax(p_hi[(x > 0.1) & (x < 0.9)])]))
    fig, ax = new(5.4, 3.4, xlim=(-0.55, 4.3), ylim=(-2.0, 2.2))
    Vx = -sum(np.exp(-((x - i) / 0.13) ** 2) for i in range(-1, 5))
    ax.plot(x, Vx * 0.8 + 1.5, color=INK, lw=1.5)
    label(ax, -0.25, 1.5, r"$V(x)$", ha="right", fs=9)
    for i in range(4): dot(ax, i, 1.5 - 0.8 - 0.07, color=INK, s=16)
    ax.plot(x, p_lo * 0.95 - 0.6, color=BLUE, lw=1.9)
    ax.plot(x, p_hi * 0.95 - 1.75, color=RED, lw=1.9)
    ax.plot([-0.2, 3.2], [-0.6, -0.6], color=GRID, lw=0.7); ax.plot([-0.2, 3.2], [-1.75, -1.75], color=GRID, lw=0.7)
    label(ax, -0.25, -0.2, r"$|\psi_+|^2$", ha="right", fs=9, color=BLUE)
    label(ax, -0.25, -1.35, r"$|\psi_-|^2$", ha="right", fs=9, color=RED)
    label(ax, 3.3, -0.2, r"$\cos^2(\pi x/a)$" "\npiled ON the ions:\n" + r"$E=E_0-\Delta E$", ha="left", color=BLUE, fs=8)
    label(ax, 3.3, -1.35, r"$\sin^2(\pi x/a)$" "\nBETWEEN the ions:\n" + r"$E=E_0+\Delta E$", ha="left", color=RED, fs=8)
    for i in range(4): vline(ax, i, -1.85, 1.6)
    for i, t in enumerate(["0", "$a$", "$2a$", "$3a$"]): label(ax, i, 2.0, t, fs=8, color=MUTED)
    label(ax, 3.3, 1.5, "ion cores\n(wells)", ha="left", fs=8, color=MUTED)
    save(fig, "03_standing")


# ---------------------------------------------------------------- 4. density of states and g f
def dos():
    fig, axs = plt.subplots(1, 4, figsize=(7.0, 2.1))
    fig.subplots_adjust(0.01, 0.17, 0.995, 0.88, wspace=0.12)
    for a in axs: a.axis("off")
    E = np.linspace(0.002, 1.0, 400)

    def frame(a, ytop=1.35):
        a.set_xlim(-0.15, 1.45); a.set_ylim(-0.38, ytop)
        arrow(a, 0, 0, 1.2, 0, lw=1.0, ms=7); arrow(a, 0, 0, 0, 1.22, lw=1.0, ms=7)
        label(a, 1.24, 0, "E", ha="left", fs=9)
    frame(axs[0]); axs[0].plot(E, np.sqrt(E), color=BLUE, lw=1.9)
    label(axs[0], 0.0, 1.27, "g(E)", fs=9, va="bottom"); label(axs[0], 0.6, 1.52, "3-D (bulk)", fs=9, fontweight="bold")
    label(axs[0], 0.62, -0.17, "g ~ E$^{1/2}$", fs=8.5, va="center")
    frame(axs[1]); axs[1].plot([0, 0], [0, 0.6], color=BLUE, lw=1.9); axs[1].plot([0, 1.0], [0.6, 0.6], color=BLUE, lw=1.9)
    label(axs[1], 0.0, 1.27, "g(E)", fs=9, va="bottom"); label(axs[1], 0.6, 1.52, "2-D (well)", fs=9, fontweight="bold")
    label(axs[1], 0.62, -0.17, "g = const", fs=8.5, va="center")
    frame(axs[2]); E1 = np.linspace(0.015, 1.0, 400); g1 = 0.16 / np.sqrt(E1)
    axs[2].plot(E1[g1 <= 1.15], g1[g1 <= 1.15], color=BLUE, lw=1.9)
    label(axs[2], 0.0, 1.27, "g(E)", fs=9, va="bottom"); label(axs[2], 0.6, 1.52, "1-D (wire)", fs=9, fontweight="bold")
    label(axs[2], 0.62, -0.17, "g ~ E$^{-1/2}$", fs=8.5, va="center")
    # g f for a 3-D metal: filled up to E_F; thermal smearing drawn with exaggerated kT = 0.05 E_F ... here E_F = 0.6
    a = axs[3]; frame(a)
    EF, kT = 0.6, 0.04
    Ee = np.linspace(0.002, 1.0, 600); g = np.sqrt(Ee)
    f = 1.0 / (1.0 + np.exp((Ee - EF) / kT))
    a.plot(Ee, g, color=GRID, lw=1.3, ls=(0, (4, 2)))
    a.fill_between(Ee, g * f, 0, color=BLUE_FILL)
    a.plot(Ee, g * f, color=BLUE, lw=1.9)
    vline(a, EF, 0, 1.0, color=RED)
    label(a, EF, -0.17, r"$E_F$", fs=9, va="center", color=RED)
    label(a, 0.0, 1.27, "g(E)f(E)", fs=9, va="bottom"); label(a, 0.7, 1.52, "filled states", fs=9, fontweight="bold")
    label(a, 0.38, 0.28, "filled", fs=8, color=BLUE)
    label(a, 1.0, 0.95, "g(E)", fs=8, color=MUTED, ha="left")
    label(a, 0.83, 0.5, r"$k_BT$-wide" "\nsmearing", fs=7.5, color=BLUE, ha="left")
    save(fig, "03_dos")


if __name__ == "__main__":
    ek(); vm(); standing(); dos()
