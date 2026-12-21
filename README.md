# Apparent superdiffusion in a monitored quantum chain with spin degrees of freedom

## Abstract

We study the spreading of a local charge perturbation in a one-dimensional gas of spin-$1/2$ fermions. The particles are subject to independent monitoring with rates that depend on the spin degree of freedom ($\gamma_\sigma$). This can be interpreted as monitoring over two channels via which particle density can travel. The monitoring induces diffusive transport in the respective channels at $\gamma_\sigma t \gg 1$ and ballistic transport at $\gamma_\sigma t \ll 1$. The total density transport is a combined effect of the two channels. At short times both channels contribute ballistically; at intermediate times one channel contributes diffusively while the other contributes ballistically; and finally, at the longest times, both channels contribute diffusively. These regimes are summarised in Fig. 1. It is through the interplay of ballistic and diffusive transport that the illusion of superdiffusion arises. By studying the scaling of the variance with time, one can extract a dynamical exponent characteristic of superdiffusion. However, we simultaneously show that no space-fractional diffusion equation emerges and that the connected correlations do not follow the corresponding scaling functions. More specifically, as shown in Fig. 4, the connected correlation has a clear ballistic and diffusive part from each channel, with the ballistic part dominating at length scales of $\sqrt{2 D_\uparrow t }$ and the diffusive part dominating at longer distances up to $2Jt$.  Our results demonstrate that apparent superdiffusion can arise when the environment couples differently to the internal degrees of freedom. This suggests that studying transport in systems with hidden internal degrees of freedom may lead to a misinterpretation of their transport properties when only certain observables are considered.

## Conclusion

We tested an open quanstum system with dephasing (or else monitoring), which has an internal spin degree of freedom to which the environemnt couples differently creating two different channels for the density to spread through. At small $r$ or else at weak dephasing to the one channel, we observe large time windows at later time at  which the variance creates the illusion of superdiffusion whereas the density $n_c$ and its connected correlations $S_c^{\rm conn}$ do not follow some fractional derivative equation or the KPZ scaling function. This can be considered as a toy model for the study of transport in systems with hidden internal degrees of freedom via which channels with fast dynamics can be achieved. It shows that one can misinterpret the transport properties of a system if one only looks at certain observables and ignores the internal degrees of freedom.

## Repository contents

| File or directory | Purpose |
| --- | --- |
| [01_Walkthrough.pdf](01_Walkthrough.pdf) | Introduces the monitored chain, derives the kinetic description and compares variance and charge correlations for nine target exponents. |
| [02_Derivations.pdf](02_Derivations.pdf) | Gives the lattice propagator, its small-wave-number expansion, the fractional diffusion comparison and the fitting criterion. |
| [03_Numerical_guide.md](03_Numerical_guide.md) | Explains installation, the numerical method, output files and checks against the analytical variance. |
| [figures/](figures/) | Contains the transport regimes in Fig. 1, the variance fits and the spin-resolved and rescaled density profiles. |
| [simulate_z_sweep.py](numerics/simulate_z_sweep.py) | Selects the dephasing ratio for each target exponent and computes the density propagators and connected correlations. |
| [article_figures.py](numerics/article_figures.py) | Recreates Figs. 1–4 using the analytical variance and the run for $z=1.5$. |
| [make_sweep_summary.py](numerics/make_sweep_summary.py) | Recreates Figs. 5–6 and compares the rescaled profiles across all nine runs. |
| [requirements.txt](numerics/requirements.txt) | Lists the tested Python dependencies. |
| [gy-deriv.txt](numerics/gy-deriv.txt) | Provides the [Prähofer–Spohn numerical table](https://github.com/patperry/kpztable/blob/master/table/gy-deriv.txt) for the stationary KPZ reference curve. |

## Reproduce the example

Follow the [setup instructions](03_Numerical_guide.md) first. From the repository root, with the environment activated, run

```bash
cd numerics
python simulate_z_sweep.py 1.5
python article_figures.py
```

The scripts write to `numerics/results/`. The [numerical guide](03_Numerical_guide.md) also explains how to run all nine exponents and inspect a saved packet.
