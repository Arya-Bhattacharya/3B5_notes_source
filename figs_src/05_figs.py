"""Figures for note 05 (carrier transport). Run: py -3.13 05_figs.py

Physics checklist (written before drawing):
 drift_bands : field E along +x  =>  bands RISE along +x, dE_C/dx = e*E. Electron (energy = height) rolls DOWN the
               slope, i.e. towards -x. Hole (energy = -height) floats UP, i.e. towards +x (along E).
 graded      : N_d(x)=N0 exp(-a x) falls with x. E_F FLAT. E_C - E_F = kT ln(N_C/N_d(x)) = kT ln(N_C/N0) + kT a x:
               positive everywhere, grows linearly => E_C and E_V RISE towards low N_d. Field = (1/e) dE_C/dx = kT a/e,
               points towards +x (low doping). Electrons diffuse +x, drift -x (cancel). (L9 Fig. 11)
 profiles    : wide region: exp(-x/L). Narrow region ending in a sink (Dn=0 at x=W): sinh((W-x)/L)/sinh(W/L),
               nearly the straight line 1-x/W when W << L.
 light       : dn/dt = g - dn/tau. Rise g*tau(1-e^{-t/tau}); decay e^{-t/tau}.
 haynes      : pulse dp = A/sqrt(Dt) exp(-(x-vt)^2/4Dt) exp(-t/tau): centre moves at v, width grows ~sqrt(t), area ~exp(-t/tau).
"""
from diag import *


# ---------- 1. drift in the band picture ----------
def drift_bands():
    Eg = 1.0
    x = np.linspace(0, 10, 50)
    slope = 0.11
    Ec = 2.6 + slope * x
    Ev = Ec - Eg
    fig, ax = new(5.6, 2.9, xlim=(-1.6, 11.8), ylim=(0.4, 4.6))
    ax.plot(x, Ec, **BAND); ax.plot(x, Ev, **BAND)
    label(ax, -0.15, Ec[0], "E_C", ha="right"); label(ax, -0.15, Ev[0], "E_V", ha="right")
    # electron near the bottom of the conduction band, rolling down (to -x)
    ex = 6.4
    dot(ax, ex, 2.6 + slope * ex + 0.12, filled=True, color=BLUE, s=34)
    arrow(ax, ex - 0.25, 2.6 + slope * ex + 0.12 - 0.03, ex - 2.3, 2.6 + slope * (ex - 2.3) + 0.12 - 0.03, color=BLUE, lw=1.6)
    label(ax, ex - 1.3, 2.6 + slope * (ex - 1.3) + 0.50, r"$e^-$ rolls down: moves to $-x$", color=BLUE, fs=8.5)
    # hole near top of the valence band: floats up (to +x)
    hx = 3.0
    dot(ax, hx, Ev[0] + slope * hx - 0.12, filled=False, color=RED, s=34)
    arrow(ax, hx + 0.25, Ev[0] + slope * hx - 0.12 + 0.02, hx + 2.3, Ev[0] + slope * (hx + 2.3) - 0.12 + 0.02, color=RED, lw=1.6)
    label(ax, hx + 1.4, Ev[0] + slope * (hx + 1.4) - 0.58, r"hole floats up: moves to $+x$", color=RED, fs=8.5)
    # field arrow
    arrow(ax, 7.6, 4.15, 10.2, 4.15, color=INK, lw=1.8)
    label(ax, 8.9, 4.4, r"field $\mathcal{E}$ along $+x$", fs=9)
    label(ax, 11.0, 3.2, r"$\frac{dE_C}{dx}=e\mathcal{E}$", fs=10, ha="left")
    # x axis
    arrow(ax, -0.2, 0.55, 10.6, 0.55, lw=1.0, ms=8); label(ax, 10.75, 0.55, "x", ha="left")
    label(ax, 5.2, 0.8, r"both currents $J_n$, $J_p$ point along $+\mathcal{E}$", fs=8.5, color=MUTED)
    save(fig, "05_drift_bands")


# ---------- 2. graded doping ----------
def graded():
    kT = 0.0259; Eg = 1.12
    L = 10.0
    lnNcN0 = 3.0                        # N_C/N0 = e^3
    a = np.log(1e6) / L                 # N_d falls by x10^6 over the bar
    x = np.linspace(0, L, 200)
    Nd = np.exp(-a * x)                 # N_d/N0
    EF = 0.0
    Ec = EF + kT * (lnNcN0 + a * x)     # E_C - E_F = kT ln(N_C/N_d(x))
    Ev = Ec - Eg
    fig, axs = plt.subplots(2, 1, figsize=(5.6, 4.7), gridspec_kw=dict(height_ratios=[0.8, 1.7], hspace=0.12), sharex=True)
    fig.subplots_adjust(0.04, 0.03, 0.98, 0.97)
    for a_ in axs: a_.axis("off")
    ax = axs[0]; ax.set_xlim(-1.8, 12.3); ax.set_ylim(-0.3, 1.25)
    ax.plot(x, Nd, color=INK, lw=1.6)
    arrow(ax, -0.2, 0, 10.6, 0, lw=1.0, ms=8); arrow(ax, 0, -0.1, 0, 1.18, lw=1.0, ms=8)
    label(ax, 0.15, 1.24, r"$N_d(x)\approx n(x)$", ha="left", fs=9)
    label(ax, 6.2, 0.55, r"$N_d=N_0e^{-ax}$", fs=9.5, ha="left")
    ax = axs[1]; ax.set_xlim(-1.8, 12.3); ax.set_ylim(-1.35, 0.75)
    ax.plot(x, Ec, **BAND); ax.plot(x, Ev, **BAND)
    ax.plot([0, L], [EF, EF], color=RED, lw=1.4, ls=(0, (5, 3)))
    label(ax, L + 0.25, EF, "E_F", color=RED, ha="left")
    label(ax, -0.2, Ec[0], "E_C", ha="right"); label(ax, -0.2, Ev[0], "E_V", ha="right")
    # E_C - E_F marks at the two ends
    dim(ax, 1.2, EF, Ec[int(1.2 / L * 199)], None)
    label(ax, 1.5, 0.5 * (EF + Ec[int(1.2 / L * 199)]), r"$E_C-E_F$ small (high $N_d$)", fs=8, ha="left")
    xe = 8.3; ie = int(xe / L * 199)
    dim(ax, xe, EF, Ec[ie], None)
    label(ax, xe - 0.2, 0.5 * (EF + Ec[ie]), r"larger (low $N_d$)", fs=8, ha="right")
    # electrons: diffusion right, drift left
    arrow(ax, 1.5, -0.45, 4.7, -0.45 + 0.0, color=BLUE, lw=1.4); label(ax, 3.1, -0.33, r"$e^-$ diffuse to $+x$", color=BLUE, fs=8.5)
    arrow(ax, 4.9, -0.62, 1.7, -0.62, color=PURPLE, lw=1.4); label(ax, 3.3, -0.76, r"drift back to $-x$", color=PURPLE, fs=8.5)
    # field arrow
    arrow(ax, 5.5, 0.66, 9.0, 0.66, color=INK, lw=1.8); label(ax, 7.25, 0.74, r"built-in field $\mathcal{E}=kTa/e$ towards low $N_d$", fs=8.5)
    arrow(ax, -0.2, -1.3, 10.6, -1.3, lw=1.0, ms=8); label(ax, 10.75, -1.3, "x", ha="left")
    label(ax, 6.6, -1.1, r"bands rise by $kT\ln(N_{d,\max}/N_{d,\min})$ along $x$", fs=8, color=MUTED)
    save(fig, "05_graded")


# ---------- 3. excess-carrier profiles: wide vs narrow region ----------
def profiles():
    x = np.linspace(0, 3.2, 300)
    fig, ax = new(4.8, 2.7, xlim=(-0.55, 3.9), ylim=(-0.25, 1.25))
    arrow(ax, -0.05, 0, 3.6, 0, lw=1.0, ms=8); label(ax, 3.7, 0, r"$x/L$", ha="left")
    arrow(ax, 0, -0.1, 0, 1.18, lw=1.0, ms=8); label(ax, 0.0, 1.22, r"$\Delta n/\Delta n(0)$", fs=9, va="bottom")
    ax.plot(x, np.exp(-x), color=BLUE, lw=1.8)
    label(ax, 1.25, 0.46, r"$W$ >> $L$:  $e^{-x/L}$", color=BLUE, ha="left", fs=9)
    W = 0.12
    xs = np.linspace(0, W, 80)
    ax.plot(xs, np.sinh((W - xs)) / np.sinh(W), color=RED, lw=1.8)
    ax.plot(xs, 1 - xs / W, color=RED, lw=1.0, ls=(0, (3, 3)))
    ax.plot([W, W], [-0.07, 0.06], color=RED, lw=1.2)
    label(ax, W, -0.17, r"$W=0.12L$", color=RED, fs=8.5)
    ax.plot([0.1, 0.55], [0.55, 0.85], color=RED, lw=0.7)
    label(ax, 0.62, 0.9, r"$W$ << $L$: $\sinh[(W-x)/L]/\sinh(W/L)$" "\n" r"$\approx 1-x/W$ (straight line)", color=RED, ha="left", fs=8.5)
    ax.plot([1, 1], [0, np.exp(-1)], color=GRID, lw=0.9, ls=(0, (3, 3))); ax.plot([0, 1], [np.exp(-1)] * 2, color=GRID, lw=0.9, ls=(0, (3, 3)))
    label(ax, -0.08, np.exp(-1), r"$1/e$", ha="right", fs=8.5); label(ax, 1.0, -0.17, r"$L$", fs=8.5)
    save(fig, "05_profiles")


# ---------- 4. uniform illumination: rise and decay ----------
def light():
    tau = 1.0; t_off = 4.5
    t = np.linspace(0, 8.5, 600)
    gt = 1 - np.exp(-t / tau)
    y = np.where(t < t_off, gt, (1 - np.exp(-t_off / tau)) * np.exp(-(t - t_off) / tau))
    fig, ax = new(4.8, 2.5, xlim=(-0.9, 9.9), ylim=(-0.3, 1.38))
    arrow(ax, -0.1, 0, 9.1, 0, lw=1.0, ms=8); label(ax, 9.25, 0, "t", ha="left")
    arrow(ax, 0, -0.08, 0, 1.3, lw=1.0, ms=8)
    label(ax, 0.1, 1.33, r"$\Delta n$  (and $\Delta\sigma$)", ha="left", fs=9, va="bottom")
    ax.plot([0, t_off], [1, 1], color=GRID, lw=0.9, ls=(0, (3, 3)))
    label(ax, -0.12, 1.0, r"$g\tau$", ha="right", fs=9)
    ax.plot(t, y, color=BLUE, lw=1.8)
    ax.plot([0, t_off], [1.12, 1.12], color=GREEN, lw=3.0, solid_capstyle="butt")
    label(ax, t_off / 2, 1.22, "light on  ($g$ pairs m$^{-3}$s$^{-1}$)", color=GREEN, fs=8.5)
    i1 = np.argmin(abs(t - 1.0))
    ax.plot([1, 1], [0, 1 - np.exp(-1)], color=GRID, lw=0.9, ls=(0, (3, 3)))
    ax.plot([1], [1 - np.exp(-1)], "o", color=BLUE, ms=3.5)
    label(ax, 1.15, 0.52, r"$63\%$ at $t=\tau$", ha="left", fs=8.5, color=BLUE)
    label(ax, 1.0, -0.14, r"$\tau$", fs=8.5)
    label(ax, t_off, -0.14, "off", fs=8.5)
    td = t_off + 1.0
    ax.plot([td, td], [0, (1 - np.exp(-t_off)) * np.exp(-1)], color=GRID, lw=0.9, ls=(0, (3, 3)))
    ax.plot([td], [(1 - np.exp(-t_off)) * np.exp(-1)], "o", color=BLUE, ms=3.5)
    label(ax, td + 0.15, 0.50, r"falls to $1/e$ after $\tau$", ha="left", fs=8.5, color=BLUE)
    save(fig, "05_light")


# ---------- 5. Haynes-Shockley pulses ----------
def haynes():
    v = 1.0; D = 0.003; tau = 1.5; L = 1.0
    x = np.linspace(-0.25, 1.35, 900)
    fig, axs = plt.subplots(2, 1, figsize=(5.8, 4.4), gridspec_kw=dict(height_ratios=[0.55, 1.7], hspace=0.08), sharex=True)
    fig.subplots_adjust(0.04, 0.03, 0.98, 0.97)
    for a_ in axs: a_.axis("off")
    # --- bar
    ax = axs[0]; ax.set_xlim(-0.3, 1.5); ax.set_ylim(-0.6, 1.2)
    ax.add_patch(Rectangle((-0.05, 0.05), 1.2, 0.5, facecolor=GREY_FILL, edgecolor=INK, lw=1.2))
    label(ax, 0.55, 0.30, "n-type bar", fs=8.5, color=MUTED)
    ax.add_patch(Rectangle((-0.05, 0.05), 0.04, 0.5, facecolor=GREEN, edgecolor=GREEN))
    ax.add_patch(Rectangle((1.11, 0.05), 0.04, 0.5, facecolor=RED, edgecolor=RED))
    label(ax, 0.0, 0.82, "(1) inject\nholes, $x=0$", fs=8, color=GREEN)
    label(ax, 1.0, 0.82, "(2) detect, $x=L$", fs=8, color=RED, ha="center")
    arrow(ax, 0.25, -0.22, 0.85, -0.22, lw=1.5)
    label(ax, 0.55, -0.45, r"applied field $\mathcal{E}=V_0/L_0$ along $+x$", fs=8.5)
    # --- pulses
    ax = axs[1]; ax.set_xlim(-0.3, 1.5); ax.set_ylim(-0.22, 1.12)
    ax.plot([-0.15, 1.3], [0, 0], color=INK, lw=1.0)
    arrow(ax, 1.25, 0, 1.4, 0, lw=1.0, ms=8); label(ax, 1.43, 0, "x", ha="left")
    peak = lambda t: 1 / np.sqrt(D * t) * np.exp(-t / tau)
    norm = peak(1 / 3) / 0.82
    cols = [GREEN, PURPLE, RED]
    for t, c, nm in zip((1 / 3, 2 / 3, 1.0), cols, (r"$t=t_d/3$", r"$t=2t_d/3$", r"$t=t_d$")):
        p = 1 / np.sqrt(D * t) * np.exp(-(x - v * t) ** 2 / (4 * D * t)) * np.exp(-t / tau) / norm
        ax.plot(x, p, color=c, lw=1.7)
        ax.fill_between(x, p, 0, color=c, alpha=0.08)
        label(ax, v * t, peak(t) / norm + 0.05, nm, color=c, fs=8.5)
    # 1/e width at t_d
    t = 1.0; pk = peak(t) / norm; w = 4 * np.sqrt(D * t)
    ax.plot([1 - w / 2, 1 + w / 2], [pk / np.e] * 2, color=INK, lw=1.0)
    ax.plot([1 - w / 2] * 2, [pk / np.e - 0.03, pk / np.e + 0.03], color=INK, lw=1.0); ax.plot([1 + w / 2] * 2, [pk / np.e - 0.03, pk / np.e + 0.03], color=INK, lw=1.0)
    label(ax, 1 + w / 2 + 0.03, pk / np.e, r"$\Delta w=4(Dt_d)^{1/2}$" "\n" r"(width at $1/e$)", ha="left", fs=8.5)
    # drift arrow
    arrow(ax, 0.02, 1.0, 0.98, 1.0, color=INK, lw=1.0)
    label(ax, 0.5, 1.07, r"drift: centre at $x=v_dt$, $v_d=\mu\mathcal{E}$", fs=8.5)
    label(ax, 0.11, 0.62, "spreads\n(diffusion)", fs=8.5, color=MUTED)
    label(ax, 1.17, 0.62, "area shrinks\n(recombination)", fs=8.5, color=MUTED)
    save(fig, "05_haynes")


if __name__ == "__main__":
    drift_bands(); graded(); profiles(); light(); haynes()
