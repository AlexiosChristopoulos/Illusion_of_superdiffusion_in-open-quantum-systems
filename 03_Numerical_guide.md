# Numerical guide | From a localized particle to a transport exponent

[Main article](01_Walkthrough.pdf) · [Derivations](02_Derivations.pdf) · [Commented solver](numerics/simulate_z_sweep.py)

The experiment starts with one particle at the origin and equal probabilities for its two spin states. We ask whether its width and central density give the same dynamical exponent. Start with the example below. It reproduces the example in Figs. 1–4 before moving to the nine-panel comparison.

## 1. Set up a working copy

Clone the repository or extract its ZIP. Open Terminal in the folder containing this guide. Use Python 3.11 or 3.12. On macOS or Linux run

```bash
cd numerics
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python simulate_z_sweep.py --help
```

The dependency versions match the tested numerical environment. Keep the supplied gy-deriv.txt next to the scripts. It contains the [Prähofer–Spohn table](https://github.com/patperry/kpztable/blob/master/table/gy-deriv.txt) used to draw the KPZ reference. After setup the calculations run offline. Figures are written to disk without opening a window. All following commands assume the numerics directory.

## 2. First run

The first run computes the profiles locally. On subsequent runs, the reuse flag loads the saved arrays.

```bash
python simulate_z_sweep.py 1.5 --reuse
python article_figures.py
```

Open [the charge profiles](figures/profiles.png). The red up component reaches large distances. The blue down component produces most of the peak. The right panel shows the same dynamics as a rescaled connected correlation. These curves come from the same propagators, so agreement between the density and equilibrium response is a normalization check.

To compute the example from scratch, omit the reuse flag.

```bash
python simulate_z_sweep.py 1.5
python article_figures.py
```

A fresh test took about 14 seconds on the development Mac. Timings depend on the machine. The program overwrites results for the selected cases. Keep an untouched copy of the archive if you change the physics. Reuse loads existing arrays without checking whether you changed the parameters, and computes missing cases.

| Quantity | Expected for the example |
|---|---:|
| Dephasing ratio | 0.0020485253 |
| Window | 1561.71 to 1961.71 |
| Amplitude | 59.1511 |
| Fourier grid size | 8316 |
| Sample times | 1565, 1663, 1762, 1860, 1959 |
| Peak exponent | 0.50283 |

## 3. Read the calculation from top to bottom

1. **Choose the target.** The input 1.5 prescribes a variance proportional to $T^{4/3}$. The script finds a rate ratio that mimics this law. The exponent is an input to this test.
2. **Construct the window.** The function `window` searches in logarithmic time for the last local maximum of $V/T^{2/z}$. It finds the nearest equal-error endpoints. The outer root search in `run` changes the ratio until the endpoints differ by 400. See Eqs. (S18)–(S19). The 0.1% bound concerns the whole analytical interval. The CSV also records the error on five interior samples.
3. **Evolve each spin.** Translation invariance lets us solve for a density mode at each lattice momentum. The functions `weak` and `direct` evaluate the inverse Laplace transform in Eq. (S12). The first reuses integrals on a time mesh with spacing 0.125. The second uses Gauss–Legendre quadrature near zero momentum and at selected check points. For the down spin, `strong` retains only the slow pole after 40 decay times. This approximation neglects rapidly decaying transients.
4. **Return to real space.** The inverse FFT places the origin at the centre of the array. Each spin propagator has unit mass. Their half-sum gives the normalized release density. Their quarter-sum gives the infinite-temperature connected correlation at half filling. The variance uses the normalized density.
5. **Compare shapes.** Multiplication by $T^{1/z}$ compensates the horizontal compression by the same factor. The KPZ shape is matched by variance and the stable density by median absolute displacement. For $z<2$ the latter has no finite variance. KPZ is a shape reference away from $z=1.5$. The integrated absolute discrepancy is divided by the correlation mass 0.5. Multiply CSV fractions by 100 for percentages.

## 4. Rebuild all nine cases

```bash
python simulate_z_sweep.py --reuse
python make_sweep_summary.py
```

Remove `--reuse` to recompute all nine. A subset such as `python simulate_z_sweep.py 1.2 1.8` updates only those cases and selected_summary.csv. After a subset run, repeat the two commands above to refresh the full summary. Supported targets are 1.1 through 1.9 in steps of 0.1.

| Script | Outputs under results/ |
|---|---|
| [simulate_z_sweep.py](numerics/simulate_z_sweep.py) | Per-case data.npz, comparison.csv, collapse.png and spacetime.png. A full run writes `summary.csv`. |
| [article_figures.py](numerics/article_figures.py) | Figs. 1–4 for the fixed 1.5 example. The chains in Fig. 1 are qualitative sketches. |
| [make_sweep_summary.py](numerics/make_sweep_summary.py) | Figs. 5–6, a summary plot and `collapse_errors.csv`. |

The report reads its own figures directory, so rerunning a plot leaves the report unchanged. The model uses $J=\gamma_\downarrow=1$. The time cutoff, grid, search brackets and plot labels assume this setup. If changing units, rates or tolerances, review those choices and disable reuse.

## 5. Inspect a saved packet

Run this in Python from the numerics directory. The stored time array includes the five selected times in addition to the regular output grid. Use the actual time array to locate a snapshot.

```python
import numpy as np

with np.load("results/z_1p5/data.npz") as data:
    x = data["x"]                              # lattice coordinates
    t = data["samples"][2]                     # middle of the five samples
    j = np.flatnonzero(data["t"] == t)[0]
    density = 2 * data["connected"][j]         # unit mass
    up, down = data["spin_samples"][:, 2, :]   # two unit propagators
    np.testing.assert_allclose(density, (up + down) / 2, atol=1e-12)
    np.testing.assert_allclose(density.sum(), 1, atol=1e-12, rtol=0)
    variance = np.sum(x**2 * density)           # symmetric release
    print(t, variance, data["variance_exact"][j])
    print("Up fraction of variance", np.sum(x**2 * up) / (2 * variance))
    print("Up fraction of peak", up[x == 0][0] / (2 * density[x == 0][0]))
```

At $T=1762$ the fractions are about 0.9972 and 0.0446. The same population can dominate the variance while contributing very little at the origin.

## 6. Check a run

The CHECK line gives the mass error, maximum absolute variance error and a Fourier-mode spot check. The fresh 1.5 run gave approximately $2.2\times10^{-16}$, $1.7\times10^{-7}$ and $7.6\times10^{-10}$ respectively. These numerical errors are distinct from the chosen power-law tolerance. The Fourier comparison samples modes at one time. For a convergence study, halve the integration step and increase the FFT grid separately, then compare the observables. If fronts reach the edges, increase the grid before interpreting the variance. Tiny negative tail values can result from roundoff.

The simulation writes the arrays locally under `numerics/results/`. The plotting scripts retain the original normalizations. The guide and comments describe the implementation used here.
