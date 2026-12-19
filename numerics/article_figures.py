"""Recreate article figures 1–4 using the z=1.5 run and the analytic variance."""

import matplotlib

matplotlib.use("Agg")
from pathlib import Path

out = Path(__file__).resolve().parent / "results"
if not (out / "z_1p5/data.npz").is_file():
    raise SystemExit("Run python simulate_z_sweep.py 1.5 first.")
# Figure 1 uses the exact logarithmic derivatives. Chain insets are schematic.
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch

plt.rcParams.update(
    {
        "font.size": 11,
        "mathtext.fontset": "stix",
        "axes.spines.right": False,
        "axes.spines.top": False,
    }
)
blue, red = "#19568c", "#b54820"
r = 0.002048525286697033
h = lambda u: u + np.expm1(-u)
V = lambda t: 2 * (h(t) + h(r * t) / r**2)
lo = 1561.7149020778
hi = lo + 400
t = np.geomspace(0.01, 1e5, 900)
f, a = plt.subplots(figsize=(10, 3.8), layout="constrained")
for l, u, c, lab in [
    (0.01, 1, "#f8e8d8", "Both ballistic"),
    (1, 1 / r, "#e1f1ec", "Mixed transport"),
    (1 / r, 1e5, "#e0ebf8", "Approach to diffusion"),
]:
    a.axvspan(l, u, color=c)
    a.text(np.sqrt(l * u), 2.13, lab, ha="center", fontsize=10)
for g, c, lab in [(r, red, "Spin up"), (1, blue, "Spin down")]:
    a.semilogx(t, -g * t * np.expm1(-g * t) / h(g * t), color=c, label=lab, lw=2.3)
a.semilogx(
    t,
    2 * t * (-np.expm1(-t) - np.expm1(-r * t) / r) / V(t),
    "k--",
    lw=1.6,
    label="Total charge",
)
a.axvspan(lo, hi, color="#58388a", alpha=0.29, label="Fit interval")
a.set(
    xlim=(0.01, 1e5),
    ylim=(0.95, 2.25),
    xlabel=r"$T=\gamma_\downarrow t$",
    ylabel=r"$d\ln V/d\ln T$",
    yticks=[1, 1.25, 1.5, 1.75, 2],
)
a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.20), ncol=4, frameon=False)


def schematic(rect, kinds):
    ax = a.inset_axes(rect)
    ax.set(xlim=(-5.8, 5.1), ylim=(-0.14, 2.32))
    ax.axis("off")
    x = np.linspace(-4, 4, 11)
    xx = np.linspace(-4.5, 4.5, 300)
    for i, (kind, colour, spin, rate) in enumerate(
        zip(
            kinds,
            [red, blue],
            [r"$\uparrow$", r"$\downarrow$"],
            [r"$\gamma_\uparrow$", r"$\gamma_\downarrow$"],
        )
    ):
        y = 1.55 - i * 1.1
        # The chain sites and centre are common to both channels.
        ax.plot([-4.4, 4.4], [y, y], color="#7b838a", lw=0.8, zorder=1)
        ax.scatter(
            x,
            np.full_like(x, y),
            facecolors="white",
            edgecolors="#6e7780",
            lw=0.65,
            s=11,
            zorder=3,
        )
        ax.scatter([0], [y], c=colour, s=18, zorder=4)
        if kind == "ballistic":

            def p(v):
                return 0.21 + 0.79 * (
                    np.exp(-(((v - 3.5) / 0.67) ** 2))
                    + np.exp(-(((v + 3.5) / 0.67) ** 2))
                )

            lab = "ballistic"
        else:
            w = 2.35 if i == 0 else 1.15

            def p(v):
                return np.exp(-0.5 * (v / w) ** 2)

            lab = "diffusive"
        # Envelopes encode the qualitative spreading probability.
        ax.fill_between(xx, y, y + 0.40 * p(xx), color=colour, alpha=0.20)
        ax.plot(xx, y + 0.40 * p(xx), color=colour, lw=1.15)
        ax.scatter(
            x,
            np.full_like(x, y),
            s=53 * p(x),
            c=colour,
            alpha=0.62,
            linewidths=0,
            zorder=2,
        )
        ax.text(
            -5.4,
            y,
            spin,
            ha="center",
            va="center",
            color=colour,
            fontsize=11,
            weight="bold",
        )
        # Monitoring rates: one common symbol above the initial site.
        ax.annotate(
            "",
            xy=(0, y + 0.045),
            xytext=(0, y + 0.50),
            arrowprops=dict(
                arrowstyle="-|>",
                lw=0.72,
                color="#515b62",
                linestyle="dotted",
                mutation_scale=7,
            ),
        )
        ax.text(0.22, y + 0.50, rate, fontsize=7.7, color="#515b62", va="center")
        ax.text(0, y - 0.20, lab, ha="center", va="center", color=colour, fontsize=8)


schematic([0.027, 0.13, 0.226, 0.47], ("ballistic", "ballistic"))
schematic([0.388, 0.29, 0.238, 0.39], ("ballistic", "diffusive"))
schematic([0.736, 0.40, 0.248, 0.42], ("diffusive", "diffusive"))
f.savefig(out / "regimes.png", dpi=220)
plt.close(f)
# Figure 2 evaluates the same analytic variance and its fitted power law.
A = 59.151129316687275


def save(f, name):
    f.savefig(out / (name + ".png"), dpi=200)
    plt.close(f)


f, (a, b) = plt.subplots(1, 2, figsize=(10, 3.55), layout="constrained")
for ax, t0, title in [(a, 0, "(a)  Full evolution"), (b, lo, "(b)  Fitted interval")]:
    u = np.linspace(t0, hi, 801)
    v = np.linspace(lo, hi, 14)
    ax.axvspan(lo, hi, color="#e5eff6")
    ax.plot(u, V(u) / 1e6, color=blue, lw=2.3, label="Exact variance")
    ax.plot(
        v,
        A * v ** (4 / 3) / 1e6,
        "o",
        mfc="white",
        mec=red,
        ms=4,
        label=r"$59.1511\,T^{4/3}$",
    )
    ax.set(xlim=(t0, hi), xlabel="Time $T$", ylabel=r"$V(T)\,/\,10^6$", title=title)
    ax.legend(frameon=False, loc="upper left")
    ax.grid(alpha=0.15)
save(f, "variance_fit")

# Figure 3 resolves the residual and local slope.
plt.rcParams.update(
    {
        "font.size": 11,
        "mathtext.fontset": "stix",
        "axes.spines.right": False,
        "axes.spines.top": False,
        "axes.titlelocation": "left",
        "axes.titleweight": "bold",
    }
)
blue, red, green = "#19568c", "#b54820", "#007666"
r = 0.002048525286697033
h = lambda u: u + np.expm1(-u)
V = lambda t: 2 * (h(t) + h(r * t) / r**2)
z = lambda t: V(t) / (t * (-np.expm1(-t) - np.expm1(-r * t) / r))
lo = 1561.7149020778
t = np.geomspace(0.04, 1e5, 1300)
s = np.linspace(lo, lo + 400, 501)


def fig():
    return plt.subplots(1, 2, figsize=(10, 3.55), layout="constrained")


def save(f, name):
    for a in f.axes:
        a.grid(alpha=0.15)
    f.savefig(out / (name + ".png"), dpi=200)
    plt.close(f)


f, (a, b) = fig()
a.semilogx(t, z(t), color=blue, lw=2)
for u, l in [(1, "down"), (1 / r, "up")]:
    a.axvline(u, color="0.5", ls=":")
    a.text(u * 1.12, 1.94, l, fontsize=10)
a.axvspan(lo, lo + 400, color=red, alpha=0.3)
a.set(
    xlabel="Time $T$",
    ylabel=r"$z_{\rm eff}=2/(d\ln V/d\ln T)$",
    title="(a)  Instantaneous exponent",
    ylim=(0.96, 2.06),
)
b.plot(s, 100 * (59.151129316687275 * s ** (4 / 3) / V(s) - 1), color=red, lw=2)
for u in [-0.1, 0.1]:
    b.axhline(u, color="0.4", ls="--")
b.set(
    xlabel="Time $T$",
    ylabel="Relative error (%)",
    title="(b)  Residual of the $T^{4/3}$ fit",
    ylim=(-0.12, 0.12),
)
save(f, "crossover")
print(z(s[[0, -1]]))

# Figure 4 reads the unit spin propagators from the selected run.
p = np.load(out / "z_1p5/data.npz")
ts = p["samples"]
x = p["x"]
up, down = p["spin_samples"]
n = (up + down) / 2
i = len(x) // 2
print(
    "Peak exponent, up fraction of peak, up fraction of variance:",
    -np.polyfit(np.log(ts), np.log(n[:, i]), 1)[0],
    up[2, i] / (2 * n[2, i]),
    up[2] @ (x * x) / (2 * V(ts[2])),
)
f, (a, b) = fig()
for y, col, l in [
    (up[2] / 2, red, "Spin up"),
    (down[2] / 2, blue, "Spin down"),
    (n[2], "#232930", "Total"),
]:
    a.semilogy(
        x,
        np.maximum(y, 1e-12),
        color=col,
        label=l,
        lw=1.35,
        ls="--" if l == "Total" else "-",
    )
a.set(
    xlim=(-3900, 3900),
    ylim=(1e-7, 0.02),
    title="(a)  Spin contributions at $T=1762$",
    xlabel="Site $x$",
    ylabel="Density",
)
a.legend(ncol=3, fontsize=8, frameon=False, loc="lower center")
for j, col in zip([0, 2, 4], [blue, green, red]):
    scale = ts[j] ** (2 / 3)
    b.semilogy(
        x / scale,
        np.maximum(scale * n[j] / 2, 1e-10),
        color=col,
        lw=1,
        label=f"{ts[j]}",
    )
b.set(
    xlim=(-27, 27),
    ylim=(1e-5, 0.38),
    xlabel=r"$x/T^{2/3}$",
    ylabel=r"$T^{2/3} S_c^{\rm conn}$",
    title="(b)  Rescaled charge correlations",
)
b.legend(frameon=False, ncol=3, fontsize=9, loc="lower center", title="Time $T$")
save(f, "profiles")
