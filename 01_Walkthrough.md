# Apparent superdiffusion in a monitored quantum chain with spin degrees of freedom

**Abstract.** We study the spreading of a local charge perturbation in a one-dimensional gas of spin-$1/2$ fermions. The particles are subject to independent monitoring with rates that depend on the spin degree of freedom ($\gamma_\sigma$). This can be interpreted as monitoring over two channels via which particle density can travel. The monitoring induces diffusive transport in the respective channels at $\gamma_\sigma t \gg 1$ and ballistic transport at $\gamma_\sigma t \ll 1$. The total density transport is a combined effect of the two channels. At short times both channels contribute ballistically, at intermediate times one channel contributes diffusively while the other contributes ballistically, and finally, at the longest times, both channels contribute diffusively. These regimes are summarised in Fig. 1. It is through the interplay of ballistic and diffusive transport that the illusion of superdiffusion arises. By studying the scaling of the variance with time, one can extract a dynamical exponent characteristic of superdiffusion. However, we simultaneously show that no space-fractional diffusion equation emerges and that the connected correlations do not follow the corresponding scaling functions. Our results demonstrate that apparent superdiffusion can arise when the environment couples differently to the internal degrees of freedom. This suggests that studying transport in systems with hidden internal degrees of freedom may lead to a misinterpretation of their transport properties when only certain observables are considered.

The results were produced by the [numerical script](numerics/simulate_z_sweep.py) which comes with its own documentaion [Numerical guide](03_Numerical_guide.md).
## I. Introduction

Consider a localized density perturbation in a one-dimensional conductor. How much can we infer about transport from its width? For a normalized, symmetric density profile governed by a single length scale, one expects

$$
n_c(x,t)=t^{-1/z}F(x/t^{1/z}),\qquad
V(t)=\sum_x x^2n_c(x,t)\propto t^{2/z}.
\tag{1}
$$
One can recover these scaling functions from the fractional derivative equation as shown in [the derivations, Sec. 4, Eq. (S15e)](02_Derivations.md#fractional) for the symmetric stable family [5]. This construction gives the fractional profile in Eq. (8). Its second moment diverges for $1<z<2$, so the variance law in Eq. (1) requires a separate assumption.
The second relation assumes that the rescaled second moment converges. Ballistic motion gives $z=1$ and diffusion gives $z=2$. An intermediate exponent raises a question familiar from studies of noisy quantum chains [1,2]. How can we distinguish asymptotic superdiffusion from a crossover?

The distinction depends on the microscopic noise. In the model of Wang, Fang and Ren [3], the scattering rate vanishes at particular momenta. Modes arbitrarily close to these nodes can propagate for arbitrarily long times. Here we consider a simpler situation. Each spin species has a momentum-independent, strictly positive scattering rate. We ask what an observer measuring only the total charge would infer.

## II. Open quantum chain

We take the noninteracting limit of the Hubbard chain, with lattice spacing and $\hbar$ set to unity,

$$
H_0=J\sum_{j,\sigma}(c^\dagger_{j\sigma}c_{j+1,\sigma}+\mathrm{h.c.}),
\qquad L_{j\sigma}=\sqrt{\gamma_\sigma}\,\hat n_{j\sigma}.
\tag{2}
$$

The Lindblad operators describe independent local measurements of the occupation $\hat n_{j\sigma}=c^\dagger_{j\sigma}c_{j\sigma}$, which cause dephasing with different rates at each spin channel. They conserve both spin populations. The loss of coherence between neighbouring sites nevertheless affects the current flowing between them.

To see this explicitly, introduce $C^\sigma_{ij}=\langle c^\dagger_{j\sigma}c_{i\sigma}\rangle$. Its diagonal gives the density and its nearest off-diagonal entries determine the particle current. The equation of motion closes exactly,

$$
\partial_t C^\sigma_{ij}=-iJ(C^\sigma_{i+1,j}+C^\sigma_{i-1,j}
-C^\sigma_{i,j+1}-C^\sigma_{i,j-1})
-\gamma_\sigma(1-\delta_{ij})C^\sigma_{ij}.
\tag{3}
$$

The factor $1-\delta_{ij}$ makes the effect of monitoring explicit. The environment damps coherences directly. Occupations change through hopping.

## III. Kinetic description and hydrodynamics

Fourier transformation in the separation $i-j$ assigns a momentum $k$ to each centre coordinate $x=(i+j)/2$. The resulting Wigner function $w_\sigma$ has momentum average $n_\sigma=\int_{-\pi}^{\pi}w_\sigma\,dk/(2\pi)$. To leading order in spatial gradients( hydrodynamic limit where the wigner function varies slowely over a lattice constant scale), Eq. (3) gives the relaxation equation [4]

$$
\begin{aligned}
(\partial_t+v_k\partial_x)w_\uparrow&=-\gamma_\uparrow(w_\uparrow-n_\uparrow),\\
(\partial_t+v_k\partial_x)w_\downarrow&=-\gamma_\downarrow(w_\downarrow-n_\downarrow),
\end{aligned}
\qquad v_k=-2J\sin k .
\tag{4}
$$
The proof for this equation can be found in [the derivations, Sec. 2, Eqs. (S5)–(S7)](02_Derivations.md#kinetic).
As we expceted the equations of  wigner function for each spin decouples and as in [M. Coppola’s kinetic treatment, Ref. 4](https://arxiv.org/abs/2501.12155v2) they represent balistic trnaport at $t\gamma_{\uparrow,\downarrow} \ll 1$ and diffusive transport at $t\gamma_{\uparrow,\downarrow} \gg 1$. The dephasong leads to the right part of the equation which represents momentum scattering events for the particles.

Let $w_c=w_\uparrow+w_\downarrow$ and $w_z=w_\uparrow-w_\downarrow$, with corresponding densities $n_c,n_z$. Writing $\gamma_\pm=(\gamma_\uparrow\pm\gamma_\downarrow)/2$, we obtain

$$
(\partial_t+v_k\partial_x)w_c
=-\gamma_+(w_c-n_c)-\gamma_-(w_z-n_z).
\tag{5}
$$

The change of basis and the complementary equation for the longitudinal spin imbalance read

$$
\begin{pmatrix}w_c\\w_z\end{pmatrix}
=\begin{pmatrix}1&1\\1&-1\end{pmatrix}
\begin{pmatrix}w_\uparrow\\w_\downarrow\end{pmatrix},
\qquad n_{c,z}=\int_{-\pi}^{\pi}\frac{dk}{2\pi}\,w_{c,z}.
\tag{5a}
$$

$$
(\partial_t+v_k\partial_x)w_z
=-\gamma_-(w_c-n_c)-\gamma_+(w_z-n_z).
\tag{5b}
$$

Thus the total density obeys a continuity equation, $\partial_t n_c+\partial_x j_c=0$, but the evolution of $w_c$ still depends on the spin imbalance, but both  evolutions of $w_c$ and $w_z$  close upon each other.  Two packets with identical charge profiles and different spin compositions need not spread at the same rate. By performing a Fourier and Laplace transofrom for $n_c(x,t)$ we show  in [the derivations, Secs. 3–4, Eqs. (S11) and (S15e)–(S15g)](02_Derivations.md#resolvent) that the long wavelentgh description is not  a fractional derivative one ensuring that at the level of scaling functions for the density and the corroelations we do not have a superdiffusion described by a fractional derivative equation.
At late times each current obeys Fick's law, $j_\sigma\simeq-D_\sigma\partial_xn_\sigma$, with $D_\sigma=2J^2/\gamma_\sigma$. The charge is then a sum of two diffusive profiles. Both widths grow as $\sqrt t$, even when their ratio is large.

## IV. Spreading of a localized charge

We prepare an incoherent mixture of the two spins at the origin, $n_\sigma(x,0)=\delta_{x0}/2$. In terms of $T=\gamma_\downarrow t$ and $r=\gamma_\uparrow/\gamma_\downarrow$, the exact lattice variance is

$$
V(T)=2\left(\frac{J}{\gamma_\downarrow}\right)^2
\left[\frac{h(rT)}{r^2}+h(T)\right],\qquad h(u)=u+e^{-u}-1 .
\tag{6}
$$
The proof can be found in [the derivations, Sec. 4, Eqs. (S14)–(S15)](02_Derivations.md#variance).
For $r\ll1$, the down component becomes diffusive around $T=1$, while the up component retains nearly ballistic motion until $T$ approaches $1/r$. The latter contributes strongly to $V$ because each site is weighted by $x^2$ and thus can create this intermediate behaviour which seems like superdiffusive.

![Spin-resolved and total logarithmic slopes](figures/regimes.png)

**Figure 1. Three transport regimes.** The logarithmic slope of each variance evolves continuously from 2 (ballistic) to 1 (diffusive). The shaded regions indicate the limiting behaviours on either side of $T=1$ and $T=1/r$, rather than sharp phase boundaries. The dashed curve is the slope of the total variance, a variance-weighted average of the two slopes. The schematics show the up (red) and down (blue) transport channels on the same lattice. Each starts at the central site and is monitored at its respective rate. Coloured envelopes illustrate ballistic fronts or diffusive spreading in each regime. The schematics are qualitative and do not share a calibrated spatial scale. The purple band marks the fit in Fig. 2. Here and in Figs. 2–4, $J=\gamma_\downarrow=1$ and $r=0.0020485253$.

### Identifying an apparent power law

We quantify how closely the analytical variance (6) can imitate the scaling law $V(T)\propto T^{2/z}$. For a prescribed target exponent $z$, we seek a dephasing ratio $r$, an amplitude $A$ and a time interval $[T_-,T_+]$ satisfying

$$
\max_{T\in[T_-,T_+]}
\left|\frac{V(T)-AT^{2/z}}{V(T)}\right|
\leq \epsilon,\qquad
\epsilon=10^{-3},\qquad T_+-T_-=400 .
\tag{6a}
$$

To construct this interval we examine the rescaled variance $R_z(T)=V(T)/T^{2/z}$. For a given $r$, we locate the late-time maximum of $R_z$, where the instantaneous logarithmic slope of the variance is $2/z$. We then choose $A$ to minimize the maximum relative deviation and find the neighbouring times at which the error reaches $0.1\%$. Finally, we vary $r$ until the interval has the desired duration. This procedure is detailed in Sec. 6 of the [supplement](02_Derivations.md).

For $z=3/2$, the resulting parameters are $r\simeq0.0020485253$, $A\simeq59.1511$ and $[T_-,T_+]\simeq[1561.71,1961.71]$, with $J=\gamma_\downarrow=1$. The tolerance applies uniformly to the variance throughout this interval. In particular, it does not constrain the instantaneous exponent itself to within $0.1\%$. We repeat the same procedure for the other target exponents in Sec. VI.

![Full variance evolution and magnification of the fit](figures/variance_fit.png)

**Figure 2. How the apparent exponent is measured.** (a) The solid line gives Eq. (6) from the release up to $T=1961.71$. Open circles show the fitted law $AT^{4/3}$ only over the shaded interval $1561.71\le T\le1961.71$. (b) The same interval on enlarged axes. The fit uses $A\simeq59.1511$. The symbols are evaluations of the fit, not independent data.

![Instantaneous exponent and variance residual](figures/crossover.png)

**Figure 3. Accuracy of the fit.** (a) The instantaneous exponent $z_{\rm eff}=2/(d\ln V/d\ln T)$ passes through $3/2$. (b) The signed relative error $100(AT^{4/3}/V-1)$ remains between $-0.1$ and $+0.1$ percent.

Fitting the final 400 units of this record gives $z\simeq1.5$. The full record in Fig. 2(a) places that inference in context. The fitted interval spans only 0.099 decades, and $z_{\rm eff}$ rises from 1.461 to 1.540 within it. In this example $rT$ ranges from 3.20 to 4.02. The weakly monitored spin has already begun to cross over to diffusion, while the strongly monitored spin is deep in its diffusive regime.

## V. Charge correlations and the shape of the packet

The transport  can be also studied by other observables like the connected density correlations and as we show below they actually doesnt seem to obey the proper scaling function of superdiffusion  coming from either the  fractional derivative or the KPZ class.

 Define the connected correlation by subtracting the stationary background,

$$
S_c^{\rm conn}(x,t)=\langle\hat n_c(x,t)\hat n_c(0,0)\rangle
-\langle\hat n_c\rangle^2 .
\tag{7}
$$

At infinite temperature and half filling in the grand-canonical ensemble, each spin orbital has occupation variance $1/4$. The two spin contributions add, giving $S_c^{\rm conn}=n_c^{\rm release}/2$. We can therefore compare the spreading of a unit packet directly with the propagation of an equilibrium fluctuation.

![Spin-resolved density and connected charge correlations](figures/profiles.png)

**Figure 4. Spin-resolved spreading.** (a) At $T=1762$, the weakly monitored up channel spreads faster because it retains longer its balistic regime and thus it spreads correlations to longer distances. The maximum group velocity $2|J|$ is the same for both spins. (b) Rescaling the connected correlation at three times reveals a narrow central peak and moving outer fronts, visible on the logarithmic scale.

At this time the up component carries half the particles, accounts for **99.72% of the variance** and contributes only **4.46% of the density at the origin**. The centre and the width thus probe different parts of the same packet.

## VI. Finite-time scaling across nine exponents

We adjust $r$ separately for each $z=1.1,1.2,\ldots,1.9$, keeping the variance tolerance at 0.1% and the duration at $\Delta T=400$. Each panel below tests whether profiles at five times collapse onto a common function of $y=x/T^{1/z}$. We compare two predictions for its shape.

**Space-fractional diffusion.** For a unit point source the symmetric fractional equation [5] gives
$$
\partial_T n=-\kappa_z(-\partial_x^2)^{z/2}n,\qquad
F_z^{\rm frac}(y)=\frac{1}{\pi}\int_0^\infty e^{-\kappa_z k^z}\cos(ky)\,dk .
\tag{8}
$$
This profile has infinite variance for $1<z<2$. We therefore fix its scale by matching the median absolute displacement at the middle sampled time.

**Stationary KPZ scaling.** The stationary Kardar–Parisi–Zhang density correlation has dynamical exponent $3/2$. We rescale the tabulated Prähofer–Spohn function [6] to match the fitted variance amplitude $A$. At other exponents it serves only as a shape reference. Both unit-area reference functions are multiplied by the susceptibility $\chi=1/2$ to compare with Eq. (7). As we see below, the correlations tell a different story with especially strong deviations at small $z$.

![Five times and both reference functions on linear axes](figures/z_sweep_collapse.png)

**Figure 5. Central profiles.** Coloured curves show $T^{1/z}S_c^{\rm conn}$ at five times in each interval. Grey dashed curves give Eq. (8) and black dashed curves give the KPZ shape. The microscopic peak is narrower than the variance-matched KPZ prediction, including at $z=3/2$.

![Five times and both reference functions on logarithmic axes](figures/z_sweep_collapse_log.png)

**Figure 6. Wings of the same profiles.** The logarithmic scale resolves the moving fronts near $|x|\simeq2|J|t$. The fractional kernel extends beyond them with algebraic tails. The differences are particularly visible at small target $z$.




## VII. Conclusion

We tested an open quanstum system with dephasing (or else monitoring), which has an internal spin degree of freedom to which the environemnt couples differently creating two different channels for the density to spread through. At small $r$ or else at weak dephasing to the one channel, we observe large time windows at later time at  which the variance creates the illusion of superdiffusion whereas the density $n_c$ and its connected correlations $S_c^{\rm conn}$ do not follow some fractional derivative equation or the KPZ scaling function. This can be considered as a toy model for the study of transport in systems with hidden internal degrees of freedom via which channels with fast dynamics can be achieved. It shows that one can misinterpret the transport properties of a system if one only looks at certain observables and ignores the internal degrees of freedom.

## References

[1] V. Eisler, [Crossover between ballistic and diffusive transport: The Quantum Exclusion Process](https://arxiv.org/abs/1104.4050), arXiv:1104.4050 (2011).

[2] J. M. Bhat and M. Žnidarič, [Transfer matrix approach to quantum systems subject to certain Lindblad evolution](https://arxiv.org/abs/2501.13560v2), arXiv:2501.13560v2 (2025), Eqs. (15), (40)–(43).

[3] Y.-P. Wang, C. Fang and J. Ren, [Superdiffusive transport in quasi-particle dephasing models](https://doi.org/10.21468/SciPostPhys.17.6.150), SciPost Phys. **17**, 150 (2024), Eq. (13) and Sec. 3.

[4] M. Coppola, [Exact solution to a Bhatnagar–Gross–Krook-type equation for quantum lattice gases with dephasing noise](https://arxiv.org/abs/2501.12155v2), arXiv:2501.12155v2 (2025), Secs. II–VI.


[5] F. Mainardi, P. Paradisi and R. Gorenflo, [Probability distributions generated by fractional diffusion equations](https://arxiv.org/abs/0704.0320), arXiv:0704.0320 (2007).

[6] M. Prähofer and H. Spohn, [Exact scaling functions for one-dimensional stationary KPZ growth](https://arxiv.org/abs/cond-mat/0212519), J. Stat. Phys. **115**, 255–279 (2004). [Numerical table](numerics/gy-deriv.txt).

