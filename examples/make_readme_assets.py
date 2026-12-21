"""Generate the README assets: the unsteady-state banner and the static-state gallery.

    python examples/make_readme_assets.py          # writes assets/banner.gif, assets/stationary_states.png

This is a line-by-line Python port of the MATLAB model in src/ (the O(N) right-hand
side of swarmalator_rhs.m, the deterministic conformist/contrarian split of
sample_couplings.m and the perturbed fixed point of polarized_ic.m), integrated with
an adaptive Dormand-Prince scheme (scipy RK45, the same method as ode45) at the
tolerances simulate.m uses.  Parameters are those of Figs. 1 and 5 of
Hao, Zhong & O'Keeffe, Phys. Rev. E 108, 064214 (2023).  Random initial conditions
come from numpy, so individual snapshots differ from the MATLAB runs; the states do not.

Requires numpy, scipy, matplotlib and Pillow.
"""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image
from scipy.integrate import solve_ivp

TWO_PI = 2 * np.pi
CONF_COLOR = "#1f4fd8"     # conformists, K = Kp > 0   (blue, as in plot_x_theta.m)
CONTR_COLOR = "#d62a1e"    # contrarians, K = Kn < 0   (red)
CONF_MARKER, CONTR_MARKER = "o", "^"

# (title, p, Kp, Kn, T) -- Fig. 1 / fig01_stationary_states.m
STATIC = [
    ("Static sync",       1.0, 0.5, -0.5,  100),
    ("Polarized",         0.8, 0.5, -0.5, 1000),
    ("Static phase wave", 0.2, 0.5, -0.5,  100),
    ("Static async",      0.1, 0.5, -3.0,  100),
]
# (title, p, Kp, Kn, eps, window) -- Fig. 5 / fig05_unsteady_states.m; eps > 0 starts from
# polarized_ic.  Each state is animated over the last `window` time units of a T = 1000 run:
# the breathing period is about 4.6, so its window is six periods (a near-seamless loop),
# while the swirling and active-band motions need a few hundred time units to show.
# The breathing state is a centre, so its orbit size is set by the random clump displacement
# alone (eps = 0.5 as in Fig. 5); seed 4 gives orbits of 0.2-0.6 rad that are visible at
# banner size while the four clumps stay apart.  For display only, the breathing run is
# translated in x and theta (a symmetry of the model) so that no clump sits on the edge of
# the periodic square.
T_DYNAMIC = 1000.0
DYNAMIC = [   # title, p, Kp, Kn, eps, window, seed
    ("Breathing polarized", 0.75, 0.1, -0.7, 0.5,  27.7, 4),
    ("Swirling",            0.60, 1.0, -0.5, 0.0, 300.0, 1),
    ("Active bands",        0.50, 2.0, -0.1, 0.0, 300.0, 1),
]


# ----------------------------------------------------------------------------- model
def rhs(t, y, J, K):
    """O(N) form of Eqs. (1)-(2), as in swarmalator_rhs.m (nu = omega = 0)."""
    N = y.size // 2
    xi, eta = y[:N] + y[N:], y[:N] - y[N:]
    Wp, Wm = np.mean(np.exp(1j * xi)), np.mean(np.exp(1j * eta))
    a = np.imag(Wp * np.exp(-1j * xi))
    b = np.imag(Wm * np.exp(-1j * eta))
    return np.concatenate([J / 2 * (a + b), K / 2 * (a - b)])


def couplings(N, p, Kp, Kn):
    """First floor(pN) swarmalators are conformists, as in sample_couplings.m."""
    n_p = int(np.floor(p * N))
    conf = np.arange(N) < n_p
    return np.where(conf, Kp, Kn), conf


def polarized_ic(N, p, eps, rng):
    """Polarized fixed point with each of the four clumps displaced by eps * N(0,1)."""
    n_p = int(np.floor(p * N)); n_q = N - n_p
    h1, h2 = n_p // 2, n_q // 2
    x0 = np.zeros(N)
    x0[h1:n_p] = np.pi
    x0[n_p:n_p + h2] = np.pi / 2
    x0[n_p + h2:] = 3 * np.pi / 2
    th0 = x0.copy()
    for idx in (slice(0, h1), slice(h1, n_p), slice(n_p, n_p + h2), slice(n_p + h2, N)):
        x0[idx] += eps * rng.standard_normal()
        th0[idx] += eps * rng.standard_normal()
    return np.concatenate([x0, th0])


N_DEFAULT = 500


def simulate(p, Kp, Kn, N=N_DEFAULT, T=1000, dt=0.25, seed=1, eps=0.0, J=1.0, t_out=None):
    rng = np.random.default_rng(seed)
    K, conf = couplings(N, p, Kp, Kn)
    y0 = polarized_ic(N, p, eps, rng) if eps > 0 else TWO_PI * rng.random(2 * N)
    t = np.arange(0, T + 1e-9, dt) if t_out is None else np.asarray(t_out)
    sol = solve_ivp(rhs, (0, T), y0, t_eval=t, args=(J, K), method="RK45", rtol=1e-6, atol=1e-8)
    return dict(t=sol.t, x=np.mod(sol.y[:N], TWO_PI), th=np.mod(sol.y[N:], TWO_PI), conf=conf)


def order_parameters(x, th):
    """S_max, S_min = max/min(|W+|, |W-|) along the last axis' columns."""
    Wp = np.abs(np.mean(np.exp(1j * (x + th)), axis=0))
    Wm = np.abs(np.mean(np.exp(1j * (x - th)), axis=0))
    return np.maximum(Wp, Wm), np.minimum(Wp, Wm)


# ----------------------------------------------------------------------------- styling
def _style():
    plt.rcParams.update({
        "font.size": 11, "axes.titlesize": 11, "axes.labelsize": 11,
        "xtick.labelsize": 9, "ytick.labelsize": 9, "legend.fontsize": 10,
        "axes.titlelocation": "left", "legend.frameon": False,
        "axes.spines.top": False, "axes.spines.right": False,
        "savefig.facecolor": "white", "figure.facecolor": "white",
    })


def _fmt(v):
    return f"{v:g}".replace("-", "\u2212")


def _params(p, Kp, Kn, show_kp=True):
    return f"p={_fmt(p)}, Kp={_fmt(Kp)}, Kn={_fmt(Kn)}" if show_kp else f"p={_fmt(p)}, Kn={_fmt(Kn)}"


def _torus_axes(ax, labels=True):
    ax.set_xlim(-0.15, TWO_PI + 0.15); ax.set_ylim(-0.15, TWO_PI + 0.15)
    ax.set_xticks([0, np.pi, TWO_PI]); ax.set_yticks([0, np.pi, TWO_PI])
    ax.set_xticklabels(["0", "π", "2π"]); ax.set_yticklabels(["0", "π", "2π"] if labels else [])
    ax.set_xlabel("position x")
    if labels:
        ax.set_ylabel("phase θ")
    ax.set_aspect("equal")


def _scatter_groups(ax, x, th, conf, s=7):
    b = ax.scatter(x[~conf], th[~conf], s=s + 2, c=CONTR_COLOR, marker=CONTR_MARKER, lw=0, zorder=2)
    a = ax.scatter(x[conf], th[conf], s=s, c=CONF_COLOR, marker=CONF_MARKER, lw=0, zorder=3)
    return a, b


def _group_legend(fig, y=0.0, note=None):
    h = [Line2D([], [], ls="", marker=CONF_MARKER, color=CONF_COLOR, ms=6, label="conformists (K = Kp > 0)"),
         Line2D([], [], ls="", marker=CONTR_MARKER, color=CONTR_COLOR, ms=6, label="contrarians (K = Kn < 0)")]
    if note:
        h.append(Line2D([], [], ls="", label=note))
    fig.legend(handles=h, loc="upper center", ncol=len(h), bbox_to_anchor=(0.5, y), handletextpad=0.3,
               columnspacing=2, handlelength=1.0)


# ----------------------------------------------------------------------------- gallery
def gallery(path, runs=None):
    """Four static states: ring coloured by phase (cyclic map) above the (x, theta) plane."""
    _style()
    runs = runs or {name: simulate(p, Kp, Kn, T=T, dt=0.5) for name, p, Kp, Kn, T in STATIC}
    fig, axs = plt.subplots(2, 4, figsize=(9.0, 4.8), gridspec_kw=dict(height_ratios=[1, 1], hspace=0.28, wspace=0.16))
    cmap = plt.get_cmap("twilight")
    for j, (name, p, Kp, Kn, T) in enumerate(STATIC):
        r = runs[name]; x, th, conf = r["x"][:, -1], r["th"][:, -1], r["conf"]
        ax = axs[0, j]
        s = np.linspace(0, TWO_PI, 400)
        ax.plot(np.cos(s), np.sin(s), color="0.75", lw=0.8, zorder=0)
        sc = ax.scatter(np.cos(x), np.sin(x), c=th, cmap=cmap, vmin=0, vmax=TWO_PI, s=22, lw=0)
        ax.set_aspect("equal"); ax.set_xlim(-1.2, 1.2); ax.set_ylim(-1.2, 1.2); ax.axis("off")
        ax.set_title(f"{name}\n{_params(p, Kp, Kn, show_kp=False)}", fontsize=10)
        _scatter_groups(axs[1, j], x, th, conf)
        _torus_axes(axs[1, j], labels=(j == 0))
    cax = fig.add_axes([0.915, 0.58, 0.012, 0.25])
    cb = fig.colorbar(sc, cax=cax, ticks=[0, np.pi, TWO_PI])
    cb.ax.set_yticklabels(["0", "π", "2π"]); cb.set_label("phase θ", fontsize=10); cb.outline.set_visible(False)
    _group_legend(fig, y=0.0, note=f"Kp = {_fmt(STATIC[0][2])}, N = {N_DEFAULT}")
    fig.savefig(path, dpi=200, bbox_inches="tight")
    return fig


# ----------------------------------------------------------------------------- banner
def banner_runs(n_frames=200):
    """One run per unsteady state, sampled at exactly the animation's frame times."""
    runs = {}
    for name, p, Kp, Kn, eps, win, seed in DYNAMIC:
        r = simulate(p, Kp, Kn, T=T_DYNAMIC, eps=eps, seed=seed,
                     t_out=np.linspace(T_DYNAMIC - win, T_DYNAMIC, n_frames))
        if eps > 0:   # display translation: first clump's mean position -> (pi/4, pi/4)
            n0 = max(1, int(np.floor(p * r["conf"].size)) // 2)
            sx = np.angle(np.mean(np.exp(1j * r["x"][:n0])))
            sy = np.angle(np.mean(np.exp(1j * r["th"][:n0])))
            r["x"] = np.mod(r["x"] - sx + np.pi / 4, TWO_PI)
            r["th"] = np.mod(r["th"] - sy + np.pi / 4, TWO_PI)
        runs[name] = r
    return runs


def banner(path, runs=None, n_frames=200, fps=20):
    """Three unsteady states animated in the (x, theta) plane, S_max/S_min traced below."""
    _style()
    runs = runs or banner_runs(n_frames)
    fig, axs = plt.subplots(2, 3, figsize=(9.0, 5.2), dpi=100,
                            gridspec_kw=dict(height_ratios=[2.2, 1], hspace=0.45, wspace=0.18))
    fig.subplots_adjust(left=0.09, right=0.985, top=0.9, bottom=0.17)
    artists = []
    for j, (name, p, Kp, Kn, eps, win, seed) in enumerate(DYNAMIC):
        r = runs[name]; t = r["t"]
        k = np.arange(t.size)
        frames = np.linspace(0, t.size - 1, n_frames).round().astype(int)
        Smax, Smin = order_parameters(r["x"], r["th"])
        ax = axs[0, j]
        if eps > 0:   # breathing: trace one member of each clump so the orbits show
            n_p = int(np.floor(p * r["conf"].size)); n_q = r["conf"].size - n_p
            for i in (0, n_p // 2, n_p, n_p + n_q // 2):
                xs, ys = r["x"][i].copy(), r["th"][i].copy()
                jump = np.r_[False, (np.abs(np.diff(xs)) > np.pi) | (np.abs(np.diff(ys)) > np.pi)]
                xs[jump] = np.nan; ys[jump] = np.nan
                ax.plot(xs, ys, color="0.7", lw=0.8, zorder=1)
        a, b = _scatter_groups(ax, r["x"][:, frames[0]], r["th"][:, frames[0]], r["conf"], s=9)
        _torus_axes(ax, labels=(j == 0))
        ax.set_title(f"{name}\n{_params(p, Kp, Kn)}", fontsize=10)
        bx = axs[1, j]
        bx.plot(t[k], Smax, color="black", lw=1.1, label="S_max")
        bx.plot(t[k], Smin, color="0.45", lw=1.1, ls=(0, (3, 1.5)), label="S_min")
        bx.set_ylim(0, 1.05); bx.set_xlim(t[0], t[-1]); bx.set_yticks([0, 0.5, 1])
        if j > 0:
            bx.set_yticklabels([])
        bx.set_xlabel("time t")
        cur = bx.axvline(t[frames[0]], color="#6B6B6B", lw=0.8)
        artists.append((a, b, cur, frames, r))
    axs[1, 0].set_ylabel("order\nparameter")
    axs[1, 2].legend(loc="lower right", ncol=2, fontsize=9, borderaxespad=0.1, handlelength=1.8)
    _group_legend(fig, y=0.065, note=f"N = {N_DEFAULT}")
    images = []
    for f in range(n_frames):
        for a, b, cur, frames, r in artists:
            i = frames[f]; conf = r["conf"]
            a.set_offsets(np.c_[r["x"][conf, i], r["th"][conf, i]])
            b.set_offsets(np.c_[r["x"][~conf, i], r["th"][~conf, i]])
            cur.set_xdata([r["t"][i], r["t"][i]])
        fig.canvas.draw()
        images.append(Image.frombuffer("RGBA", fig.canvas.get_width_height(), fig.canvas.buffer_rgba()).convert("RGB"))
    palette = images[0].quantize(colors=64, method=Image.Quantize.MEDIANCUT)
    frames_p = [im.quantize(palette=palette, dither=Image.Dither.NONE) for im in images]
    frames_p[0].save(path, save_all=True, append_images=frames_p[1:], duration=int(1000 / fps), loop=0, optimize=True)
    return fig, images


if __name__ == "__main__":
    out = Path(__file__).resolve().parents[1] / "assets"
    out.mkdir(exist_ok=True)
    gallery(out / "stationary_states.png")
    banner(out / "banner.gif")
    print("wrote", out / "stationary_states.png", "and", out / "banner.gif")
