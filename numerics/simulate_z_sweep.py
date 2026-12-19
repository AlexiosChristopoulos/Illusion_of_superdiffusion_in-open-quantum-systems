"""Microscopic Fourier-grid transport sweep: 400-unit windows at uniform 0.1% relative variance error."""

import numpy as np
from scipy.special import j0, roots_legendre
from scipy.integrate import trapezoid, cumulative_simpson, simpson, cumulative_trapezoid
from scipy.stats import levy_stable
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.fft import next_fast_len
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from pathlib import Path
import csv, sys
import argparse

base = Path(__file__).resolve().parent
out = base / "results"
J = 1.0
gd = 1.0
eps = 0.001


def h(t):
    return t + np.expm1(-t)


def window(r, z):
    """Find the late maximum in log time and its two equal-error boundaries. The factor 2 cancels in the logarithmic slope."""

    def V(t):
        return h(r * t) / r**2 + h(t)

    def ex(t):
        return t * (-np.expm1(-r * t) / r - np.expm1(-t)) / V(t)

    def R(y):
        return np.log(V(np.exp(y))) - 2 / z * y

    grid = np.linspace(-7, 25, 500)
    vals = [ex(np.exp(y)) - 2 / z for y in grid]
    roots = [
        brentq(lambda y: ex(np.exp(y)) - 2 / z, a, b)
        for a, b, fa, fb in zip(grid[:-1], grid[1:], vals[:-1], vals[1:])
        if fa * fb < 0
    ]
    # Select the last crossing when the target slope occurs more than once.
    y0 = roots[-1]
    M = R(y0)
    cut = M + np.log((1 - eps) / (1 + eps))
    left = y0
    right = y0
    while R(left) > cut:
        left -= 0.02
    while R(right) > cut:
        right += 0.02
    lo = brentq(lambda y: R(y) - cut, left, y0)
    hi = brentq(lambda y: R(y) - cut, y0, right)
    return np.exp(lo), np.exp(hi), 2 * (1 - eps) * np.exp(M), len(roots)


def shifted_sine(a, g, t, dt):
    """Evaluate the damped sine kernel, using decaying exponentials for imaginary frequencies."""
    b2 = a * a - g * g
    b = np.sqrt(abs(b2))
    z = b[:, None] * dt[None, :]
    result = np.empty_like(z)
    osc = b2 >= 0
    result[osc] = np.exp(-g * t) * dt[None, :] * np.sinc(z[osc] / np.pi)
    hyp = ~osc
    result[hyp] = (np.exp(-g * t + z[hyp]) - np.exp(-g * t - z[hyp])) / (
        2 * b[hyp, None]
    )
    return result


def direct(a, g, t, n=None):
    """Integrate the Bessel convolution by Gauss–Legendre quadrature (Eq. S12)."""
    if t == 0:
        return np.ones_like(a)
    if n is None:
        n = max(64, int(1.25 * np.max(a) * t + 64))
    u, w = roots_legendre(n)
    u = (u + 1) / 2
    w = w / 2
    s = shifted_sine(a, g, t, t * (1 - u))
    return (
        np.exp(-g * t) * j0(a * t)
        + g * shifted_sine(a, g, t, np.array([t]))[:, 0]
        + g * g * t * np.sum(j0(a[:, None] * t * u[None, :]) * s * w[None, :], axis=1)
    )


def weak(a, g, ts, dt=0.125):
    """Reuse cumulative sine and cosine integrals over time. Process momenta in blocks to bound memory."""
    t = np.arange(round(ts[-1] / dt) + 1) * dt
    idx = np.rint(ts / dt).astype(int)
    G = np.empty((len(ts), len(a)))
    osc = np.flatnonzero(a > g + 1e-12)
    for batch in np.array_split(osc, max(1, int(np.ceil(len(osc) / 64)))):
        aa = a[batch, None]
        b = np.sqrt(aa**2 - g * g)
        kernel = j0(aa * t[None, :])
        phase = b * t[None, :]
        Ic = cumulative_simpson(kernel * np.cos(phase), dx=dt, axis=1, initial=0)[
            :, idx
        ]
        Is = cumulative_simpson(kernel * np.sin(phase), dx=dt, axis=1, initial=0)[
            :, idx
        ]
        ph = phase[:, idx]
        G[:, batch] = (
            np.exp(-g * ts)[None, :]
            * (
                kernel[:, idx]
                + g * np.sin(ph) / b
                + g * g * (np.sin(ph) * Ic - np.cos(ph) * Is) / b
            )
        ).T
    hyp = np.flatnonzero(a <= g + 1e-12)
    for j, tt in enumerate(ts):
        G[j, hyp] = direct(a[hyp], g, tt)
    G[:, 0] = 1.0
    return G


def strong(a, g, ts):
    """After 40 decay times retain the slow pole. Fast transients are exponentially small."""
    G = []
    for t in ts:
        if t <= 40:
            v = direct(a, g, t)
        else:
            v = np.zeros_like(a)
            mask = a < g
            c = np.sqrt(g * g - a[mask] ** 2)
            v[mask] = g / c * np.exp(-a[mask] ** 2 * t / (g + c))
        v[0] = 1.0
        G.append(v)
    return np.asarray(G)


table = np.array(
    [
        list(map(float, l.split()))
        for l in open(base / "gy-deriv.txt")
        if len(l.split()) >= 4
    ]
)
xx = table[:, 0]
f = table[:, 3] / 4
sigma2 = simpson(f * xx**2, x=xx)
interp = PchipInterpolator(xx, np.log(f), extrapolate=False)
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.titlesize": 12,
        "axes.labelsize": 11,
        "font.family": "DejaVu Sans",
    }
)
colors = ["#2d4f9e", "#2782b8", "#26998b", "#de9e2f", "#bf4d37"]


def run(z, reuse=False):
    """Tune the rate ratio for this target exponent, then evolve both spin propagators."""
    r = brentq(
        lambda r: window(r, z)[1] - window(r, z)[0] - 400, 0.00001, 0.1, xtol=1e-15
    )
    lo, hi, amp, nroots = window(r, z)
    g = r * gd
    tmax = int(np.ceil((hi + 5) / 50) * 50)
    # Allow room for both fronts at ±2Jt and an extra margin before FFT wraparound.
    L = next_fast_len(4 * tmax + 256)
    if L % 2:
        L = next_fast_len(L + 1)
    x = np.arange(-L // 2, L // 2)
    samples = np.rint(np.linspace(lo + 3, hi - 3, 5)).astype(int)
    ts = np.unique(np.r_[np.arange(0, tmax + 1, 25), samples, tmax])
    # The lattice dispersion uses sin(q/2). Replacing it by q/2 would change the fronts.
    q = 2 * np.pi * np.fft.rfftfreq(L)
    a = 4 * J * np.sin(q / 2)
    name = f"z_{z:.1f}".replace(".", "p")
    folder = out / name
    folder.mkdir(exist_ok=True)
    print("START", z, r, lo, hi, "L", L, "samples", samples, flush=True)
    if (folder / "data.npz").exists() and reuse:
        p = np.load(folder / "data.npz")
        x = p["x"]
        ts = p["t"]
        L = len(x)
        conn = p["connected"]
        var = p["variance"]
        exact = p["variance_exact"]
        spins = p["spin_samples"]
        maxcheck = float(p["max_fourier_check"])
    else:
        Gu = weak(a, g, ts)
        Gd = strong(a, gd, ts)
        # Direct high-order quadrature spot-check, q's sampling low and high momenta.
        iq = np.unique(np.r_[np.arange(8), np.linspace(8, len(a) - 1, 25).astype(int)])
        j = np.where(ts == samples[2])[0][0]
        maxcheck = max(
            np.max(abs(G[j, iq] - direct(a[iq], gg, ts[j])))
            for gg, G in [(g, Gu), (gd, Gd)]
        )
        up = np.fft.fftshift(np.fft.irfft(Gu, n=L, axis=1), axes=1)
        down = np.fft.fftshift(np.fft.irfft(Gd, n=L, axis=1), axes=1)
        # Each half-filled spin has susceptibility 1/4. Multiply the correlation by 2 to normalize the density.
        conn = (up + down) / 4
        var = 2 * conn @ (x * x)
        exact = 2 * (h(g * ts) / g**2 + h(gd * ts) / gd**2)
        spins = np.stack(
            [up[np.searchsorted(ts, samples)], down[np.searchsorted(ts, samples)]]
        )
        del up, down, Gu, Gd
    mass = np.max(abs(2 * conn.sum(1) - 1))
    verr = np.max(abs(var - exact))
    print("CHECK", z, "mass", mass, "variance", verr, "Fourier", maxcheck, flush=True)
    # Match KPZ by its second moment. Use the median for the stable law because its variance diverges.
    scaleK = np.sqrt(amp / sigma2)

    def kpz(y):
        return np.nan_to_num(0.5 / scaleK * np.exp(interp(y / scaleK)), nan=0.0)

    mid = samples[2]
    i = np.where(ts == mid)[0][0]
    s = mid ** (1 / z)
    y = x / s
    v = s * conn[i]
    pos = y >= 0
    # Half of the central 50% lies on the positive axis, so its integrated weight is 0.5/4.
    median = np.interp(0.125, cumulative_trapezoid(v[pos], y[pos], initial=0), y[pos])
    scaleL = median / levy_stable.ppf(0.75, z, 0)
    kappa = scaleL**z
    lim = max(5.0, 2 * hi ** (1 - 1 / z) * 1.22, 5 * np.sqrt(amp))
    # A sufficiently wide domain to integrate all microscopic mass.
    Y = max(lim, 1.05 * max(abs(x)) / samples[0] ** (1 / z), 8.65 * scaleK)
    yp = np.r_[0, np.geomspace(1e-5, max(Y / scaleL * 1.001, 1), 700)]
    lp = 0.5 / scaleL * levy_stable.pdf(yp, z, 0)
    loglev = PchipInterpolator(yp, np.log(lp))

    def lev(y):
        return np.exp(loglev(abs(y) / scaleL))

    ys = np.linspace(-Y, Y, 40001)
    kref = kpz(ys)
    lref = lev(ys)
    # Tail mass outside [-Y,Y]: finite microscopic grid is already contained.
    tailL = 1 - levy_stable.cdf(Y / scaleL, z, 0)
    rows = []
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 5.1), layout="constrained")
    for t, c in zip(samples, colors):
        j = np.where(ts == t)[0][0]
        s = t ** (1 / z)
        y = x / s
        v = s * conn[j]
        mask = abs(y) <= lim
        axs[0].plot(y[mask], v[mask], lw=1.5, color=c, label=f"t = {t}")
        axs[1].plot(y[mask], np.maximum(v[mask], 1e-10), lw=1.5, color=c)
        vgrid = np.interp(ys, y, v, left=0, right=0)
        # Divide each absolute distance by the susceptibility. Include the missing stable tails.
        l1k = trapezoid(abs(vgrid - kref), ys) / 0.5
        l1l = (trapezoid(abs(vgrid - lref), ys) + tailL) / 0.5
        center = v[x == 0][0]
        ev = abs(amp - var[j] / t ** (2 / z)) / (var[j] / t ** (2 / z))
        rows.append([t, var[j] / t ** (2 / z), ev, center, l1k, l1l])
    refy = np.linspace(-lim, lim, 2001)
    label = "KPZ (variance-matched shape)" if z != 1.5 else "KPZ (Prähofer–Spohn)"
    for ax in axs:
        ax.plot(refy, kpz(refy), "k--", lw=2, label=label, zorder=10)
        ax.plot(
            refy,
            lev(refy),
            color="#777777",
            ls="--",
            lw=2,
            label=f"Fractional diffusion (kappa = {kappa:.3g})",
            zorder=9,
        )
        ax.set(
            xlabel=rf"$i/t^{{1/{z:.1f}}}$",
            ylabel=rf"$t^{{1/{z:.1f}}} S_c^{{\mathrm{{conn}}}}(i,t)$",
        )
        ax.grid(alpha=0.15)
    axs[0].set(
        title="Rescaled profiles (linear scale)", xlim=(-lim, lim), ylim=(0, None)
    )
    axs[1].set(
        title="Rescaled tails (log scale)",
        xlim=(-lim, lim),
        ylim=(1e-7, max(0.1, 1.5 * max(row[3] for row in rows))),
        yscale="log",
    )
    fig.legend(
        handles=axs[0].get_legend_handles_labels()[0],
        loc="outside lower center",
        ncols=4,
        frameon=False,
        fontsize=9,
    )
    fig.suptitle(
        f"Dynamical scaling z = {z:.1f} — r = {r:.7f}, J = 1, gamma_down = 1\n0.1% variance window: {lo:.2f} to {hi:.2f}",
        fontsize=14,
    )
    fig.savefig(folder / "collapse.png", dpi=150)
    plt.close(fig)
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 5.6), layout="constrained")
    keep = abs(x) <= 2 * tmax + 30
    im = axs[0].pcolormesh(
        x[keep],
        ts,
        np.maximum(conn[:, keep], 1e-16),
        shading="nearest",
        cmap="magma",
        norm=LogNorm(1e-7, 0.5),
        rasterized=True,
    )
    fig.colorbar(
        im,
        ax=axs[0],
        pad=0.025,
        shrink=0.86,
        extend="min",
        label=r"$S_c^{\mathrm{conn}}(i,t)$",
    )
    axs[0].plot(
        np.sqrt(exact),
        ts,
        "--",
        lw=1.25,
        color="cyan",
        label=r"$\pm\sqrt{\mathrm{Var}_c(t)}$",
    )
    axs[0].plot(-np.sqrt(exact), ts, "--", lw=1.25, color="cyan")
    axs[0].set(
        xlabel="Lattice site $i$",
        ylabel="Time $t$",
        title="Connected charge correlation",
        ylim=(0, tmax),
    )
    axs[0].legend(loc="upper left", fontsize=9, facecolor="#201e2b", labelcolor="white")
    for t in [lo, hi]:
        axs[0].axhline(t, color="white", ls=":", lw=1)
    mask = ts > 0
    tline = np.geomspace(lo, hi, 200)
    axs[1].loglog(ts[mask], var[mask], color="#287bb5", label="Microscopic variance")
    axs[1].loglog(
        tline, amp * tline ** (2 / z), "k--", lw=2, label=rf"$A t^{{{2/z:.3f}}}$"
    )
    axs[1].axvspan(lo, hi, color="#6caf8a", alpha=0.2, label="0.1% window")
    axs[1].set(
        xlabel="Time $t$",
        ylabel=r"$\mathrm{Var}_c(t)$",
        title="Variance and the 400-unit window",
    )
    axs[1].legend(frameon=False)
    axs[1].grid(alpha=0.15, which="both")
    fig.suptitle(
        f"Extended microscopic calculation — z = {z:.1f}, r = {r:.7f}, L = {L}",
        fontsize=14,
    )
    fig.savefig(folder / "spacetime.png", dpi=150)
    plt.close(fig)
    np.savez_compressed(
        folder / "data.npz",
        x=x,
        t=ts,
        connected=conn,
        spin_samples=spins,
        samples=samples,
        variance=var,
        variance_exact=exact,
        r=r,
        J=J,
        gamma_down=gd,
        window=np.array([lo, hi]),
        variance_amplitude=amp,
        fractional_kappa=kappa,
        comparison=np.array(rows),
        max_fourier_check=maxcheck,
    )
    np.savetxt(
        folder / "comparison.csv",
        rows,
        delimiter=",",
        header="t,scaled_variance,relative_variance_error,scaled_center,relative_L1_KPZ_shape,relative_L1_fractional",
        comments="",
    )
    stats = [
        z,
        r,
        lo,
        hi,
        hi - lo,
        np.log10(hi / lo),
        L,
        tmax,
        amp,
        kappa,
        max(row[2] for row in rows),
        np.mean([row[4] for row in rows]),
        np.mean([row[5] for row in rows]),
        verr,
        maxcheck,
        mass,
        nroots,
    ]
    print("DONE", stats, flush=True)
    return stats


if __name__ == "__main__":
    # Repeatable individual runs; invoke with --reuse to rebuild all figures from stored data.
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "targets",
        nargs="*",
        type=float,
        help="One or more exponents from 1.1 to 1.9 in steps of 0.1. Default: all nine.",
    )
    parser.add_argument(
        "--reuse",
        action="store_true",
        help="Use saved data when available and recompute missing cases.",
    )
    args = parser.parse_args()
    allowed = list(np.arange(11, 20) / 10)
    selected = sorted(set(args.targets)) or allowed
    if any(z not in allowed for z in selected):
        parser.error("Use 1.1, 1.2, ..., 1.9.")
    out.mkdir(parents=True, exist_ok=True)
    stats = [run(z, args.reuse) for z in selected]
    with open(
        out / ("summary.csv" if len(selected) == 9 else "selected_summary.csv"), "w"
    ) as f:
        w = csv.writer(f)
        w.writerow(
            [
                "z",
                "r",
                "t_minus",
                "t_plus",
                "duration",
                "decades",
                "L",
                "tmax",
                "variance_amp",
                "fractional_kappa",
                "max_sample_variance_fit_error",
                "mean_L1_KPZ_shape",
                "mean_L1_fractional",
                "max_variance_numeric_error",
                "max_Fourier_check",
                "mass_error",
                "n_slope_crossings",
            ]
        )
        w.writerows(stats)
