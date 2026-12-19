from simulate_z_sweep import *
import matplotlib.lines as mlines

# This layout requires the full sweep, not just a single exponent.
if not (out / "summary.csv").exists():
    raise SystemExit("Run python simulate_z_sweep.py for all nine exponents first.")
s = np.genfromtxt(out / "summary.csv", delimiter=",", names=True)
figs = [plt.subplots(3, 3, figsize=(12, 10), layout="constrained") for _ in range(2)]
errs = []
for j, row in enumerate(s):
    z = row["z"]
    r = row["r"]
    amp = row["variance_amp"]
    lo = row["t_minus"]
    hi = row["t_plus"]
    p = np.load(out / f"z_{z:.1f}".replace(".", "p") / "data.npz")
    x = p["x"]
    ts = p["t"]
    ss = p["samples"]
    C = p["connected"]
    lim = max(5.0, 2 * hi ** (1 - 1 / z) * 1.12, 2.7 * np.sqrt(amp))
    kscale = np.sqrt(amp / sigma2)
    lscale = float(p["fractional_kappa"]) ** (1 / z)
    yy = np.linspace(-lim, lim, 2001)
    kp = np.nan_to_num(0.5 / kscale * np.exp(interp(yy / kscale)), nan=0.0)
    u = np.r_[0, np.geomspace(1e-5, lim / lscale * 1.001, 350)]
    v = 0.5 / lscale * levy_stable.pdf(u, z, 0)
    frac = np.exp(PchipInterpolator(u, np.log(v))(abs(yy) / lscale))
    yall = np.linspace(
        -max(abs(x)) / ss[0] ** (1 / z), max(abs(x)) / ss[0] ** (1 / z), 50001
    )
    # Interpolate all five profiles to a common scaled grid before comparing them.
    curves = []
    for t in ss:
        yi = x / t ** (1 / z)
        f = t ** (1 / z) * C[np.searchsorted(ts, t)]
        curves.append(np.interp(yall, yi, f, left=0, right=0))
    # The middle time is the reference and contributes zero to the five-time average.
    errs.append(
        [
            z,
            np.mean([trapezoid(abs(q - curves[2]), yall) / 0.5 for q in curves]),
            max(trapezoid(abs(q - curves[2]), yall) / 0.5 for q in curves),
        ]
    )
    for k, (fig, axs) in enumerate(figs):
        ax = axs.flat[j]
        mx = max(max(kp), max(frac))
        for t, col in zip(ss, colors):
            yi = x / t ** (1 / z)
            f = t ** (1 / z) * C[np.searchsorted(ts, t)]
            keep = abs(yi) <= lim
            mx = max(mx, max(f))
            ax.plot(
                yi[keep],
                np.maximum(f[keep], 1e-12) if k else f[keep],
                color=col,
                lw=1.25,
            )
        ax.plot(yy, kp if not k else np.maximum(kp, 1e-12), "k--", lw=1.5)
        ax.plot(yy, frac, color="#777777", ls="--", lw=1.7)
        ax.set(
            xlim=(-lim, lim),
            title=rf"$z={z:.1f}$   |   $r={r:.5g}$",
            ylim=(1e-7, mx * 1.4) if k else (0, mx * 1.05),
        )
        if k:
            ax.set_yscale("log")
        if j % 3 == 0:
            ax.set_ylabel(r"$T^{1/z} S_c^{\rm conn}$")
        if j >= 6:
            ax.set_xlabel(r"$i/T^{1/z}$")
        ax.grid(alpha=0.15)
handles = [
    mlines.Line2D([], [], color=col, label=l, lw=2)
    for col, l in zip(colors, ["First", "25%", "Middle", "75%", "Last"])
] + [
    mlines.Line2D([], [], color="black", ls="--", label="KPZ shape"),
    mlines.Line2D([], [], color="#777777", ls="--", label="Fractional diffusion"),
]
for k, (fig, axs) in enumerate(figs):
    fig.suptitle(
        "Nine effective dynamical exponents | 0.1% variance tolerance, 400 time units\n"
        + ("Logarithmic vertical scale" if k else "Linear vertical scale"),
        fontsize=15,
    )
    fig.legend(
        handles=handles, loc="outside lower center", ncols=7, frameon=False, fontsize=9
    )
    fig.savefig(
        out / ("z_sweep_collapse_log.png" if k else "z_sweep_collapse.png"), dpi=160
    )
    plt.close(fig)
np.savetxt(
    out / "collapse_errors.csv",
    errs,
    delimiter=",",
    header="z,mean_L1_between_times,max_L1_between_times",
    comments="",
)
fig, axs = plt.subplots(1, 2, figsize=(10, 4.2), layout="constrained")
axs[0].semilogy(s["z"], s["r"], "o-", color="#287bb5")
axs[0].set(
    xlabel="Target z",
    ylabel=r"$r=\gamma_\uparrow/\gamma_\downarrow$",
    title="Rate required for 400-unit window",
)
axs[1].plot(
    s["z"], 100 * s["mean_L1_KPZ_shape"], "o--", color="black", label="KPZ shape"
)
axs[1].plot(
    s["z"],
    100 * s["mean_L1_fractional"],
    "o--",
    color="#777777",
    label="Fractional diffusion",
)
axs[1].plot(
    s["z"],
    100 * np.array(errs)[:, 1],
    "o-",
    color="#287bb5",
    label="Between times (mean)",
)
axs[1].set(
    xlabel="Target z",
    ylabel="Mean normalized L1 discrepancy (%)",
    title="Profile shape and collapse",
)
axs[1].legend(frameon=False, fontsize=9)
for ax in axs:
    ax.grid(alpha=0.2)
fig.savefig(out / "z_sweep_summary.png", dpi=180)
plt.close(fig)
