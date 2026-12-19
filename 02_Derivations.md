# Supplementary material | Spin-resolved charge transport under local dephasing

Companion to [Apparent superdiffusion in a free fermion chain with spin-dependent dephasing](01_Walkthrough.md).

We derive the spin-resolved propagator and its second moment, then specify the finite-time fitting procedure. Equations (S1)–(S6) describe the microscopic dynamics. The gradient expansion enters only in Eq. (S7).

We work on an infinite one-dimensional lattice with spacing and $\hbar$ set to one. The Fourier calculations use the translation-invariant bulk. The sign of the hopping is $+J$. The spin index labels physical fermion species. We use $t$ for physical time and $T=\gamma_\downarrow t$ for dimensionless time.

## 1. Microscopic dynamics and exact closure

The free Hubbard Hamiltonian and independent local monitoring operators are

$$
H_0=J\sum_{i,\sigma}(c^\dagger_{i\sigma}c_{i+1,\sigma}+\mathrm{h.c.}),
\qquad L_{i\sigma}=\sqrt{\gamma_\sigma}\,\hat n_{i\sigma},
\qquad \hat n_{i\sigma}=c^\dagger_{i\sigma}c_{i\sigma}.
\tag{S1}
$$

Since each jump is Hermitian, $L\rho L-\{L^2,\rho\}/2=-[L,[L,\rho]]/2$. Hence

$$
\dot\rho=-i[H_0,\rho]-\frac12\sum_{i,\sigma}\gamma_\sigma
[\hat n_{i\sigma},[\hat n_{i\sigma},\rho]].
\tag{S2}
$$

Write $a=(i,\sigma)$, $b=(j,\sigma')$, $C_{ab}=\langle c_b^\dagger c_a\rangle$. The adjoint dissipator acts twice with the same commutator,

$$
[\hat n_\ell,c_b^\dagger c_a]=(\delta_{\ell b}-\delta_{\ell a})c_b^\dagger c_a.
\tag{S3}
$$

Squaring this coefficient and summing over $\ell$ gives zero for $a=b$ and $\gamma_a+\gamma_b$ otherwise. The hopping contribution is $-i[h,C]$ with $h$ the one-particle hopping matrix. Thus, suppressing the spin labels on the right,

$$
\begin{aligned}
\dot C_{ij}^{\sigma\sigma'}={}&-iJ(C_{i+1,j}+C_{i-1,j}-C_{i,j+1}-C_{i,j-1})\\
&-\frac{\gamma_\sigma+\gamma_{\sigma'}}2
(1-\delta_{ij}\delta_{\sigma\sigma'})C_{ij}.
\end{aligned}
\tag{S4}
$$

This closure is exact for any initial state. No Gaussian factorization is needed. The two diagonal spin blocks evolve independently. Summing their diagonal entries separately verifies conservation of each species. In the release experiment $C_{ij}^{\sigma\sigma'}(0)=\delta_{\sigma\sigma'}\delta_{i0}\delta_{j0}/2$.

<a id="kinetic"></a>

## 2. Exact lattice equation and the Wigner limit

Take $c_k=L^{-1/2}\sum_j e^{-ikj}c_j$ and define the spatial Fourier component of the Wigner function by

$$
W_\sigma(q,k)=L\langle c^\dagger_{k-q/2,\sigma}c_{k+q/2,\sigma}\rangle,
\quad \widetilde n_\sigma(q)=\int_{-\pi}^{\pi}\frac{dk}{2\pi}W_\sigma(q,k).
\tag{S5}
$$

Here $q$ is conjugate to position with Fourier kernel $e^{-iqx}$, and $k$ is the mean momentum. The integral denotes the thermodynamic limit. In real space the transform weights $C_{ij}$ by $e^{-iq(i+j)/2-ik(i-j)}$. This retains half-integer centres for odd separations.

For $\varepsilon(k)=2J\cos k$, the energy difference is $-4J\sin k\sin(q/2)$. The diagonal part restored by dephasing is independent of $k$. Consequently,

$$
\partial_t W_\sigma+i[\varepsilon(k+q/2)-\varepsilon(k-q/2)]W_\sigma
=-\gamma_\sigma(W_\sigma-\widetilde n_\sigma).
\tag{S6}
$$

This equation is exact. Keeping the term linear in $q$ gives the long-wavelength kinetic equation for each spin,

$$
(\partial_t+v\partial_x)w_\sigma=-\gamma_\sigma(w_\sigma-n_\sigma),
\quad v=-2J\sin k,\quad n_\sigma=\int\frac{dk}{2\pi}w_\sigma .
\tag{S7}
$$

### Charge and longitudinal spin

Set $w_c=w_\uparrow+w_\downarrow$, $w_z=w_\uparrow-w_\downarrow$, and use the same sums and differences for densities and currents. The subscript $z$ here denotes spin imbalance. Define $\gamma_\pm=(\gamma_\uparrow\pm\gamma_\downarrow)/2$. Adding and subtracting gives

$$
(\partial_t+v\partial_x)
\binom{w_c}{w_z}
=-\begin{pmatrix}\gamma_+&\gamma_-\\\gamma_-&\gamma_+\end{pmatrix}
\binom{w_c-n_c}{w_z-n_z}.
\tag{S8}
$$

The charge equation closes on $w_c$ alone for equal rates. For unequal rates an initially unpolarized packet generally develops local spin imbalance, even though its integrated imbalance stays zero.

Momentum integration gives $\partial_t n_a+\partial_x j_a=0$, with $j_a=\int v w_a\,dk/(2\pi)$ for $a=c,z$. Fourier and Laplace transformation gives $s\widehat n_a-\widetilde n_a(q,0)=-iq\widehat j_a$. To determine the current we need the momentum dependence.

For comparison, Eq. (13) of Wang, Fang and Ren [3] contains a momentum-dependent form factor. Setting its modulus to unity recovers the collision term of Eq. (S7) for each spin, after adjusting the dispersion convention. This removes the nodal mechanism. The remaining relaxation equation is the number-conserving kinetic model studied in [4].

### Hydrodynamics

For $\gamma_\sigma t\gg1$ and wavelengths much larger than $2|J|/\gamma_\sigma$, insert $w_\sigma=n_\sigma+\delta w_\sigma$ and keep the first spatial gradient. Then $\delta w_\sigma\simeq-v\partial_x n_\sigma/\gamma_\sigma$. Since $\langle v\rangle_k=0$ and $\langle v^2\rangle_k=2J^2$,

$$
j_\sigma\simeq-D_\sigma\partial_x n_\sigma,\qquad
D_\sigma=\frac{2J^2}{\gamma_\sigma},\qquad
\partial_t\binom{n_c}{n_z}\simeq
\begin{pmatrix}D_+&D_-\\D_-&D_+\end{pmatrix}
\partial_x^2\binom{n_c}{n_z},
\tag{S9}
$$

where $D_\pm=(D_\uparrow\pm D_\downarrow)/2$. For the balanced release the late-time charge mode is the half-sum of $e^{-D_\sigma q^2t}$. The density thus approaches a mixture of two Gaussians with a common scaling exponent $z=2$ and different widths.

<a id="resolvent"></a>

## 3. Fourier–Laplace Green function for a localized perturbation

Let $P_\sigma$ be a unit packet in one species. Its initial Wigner component equals one. With $a_q=4J\sin(q/2)$ and Laplace kernel $e^{-st}$, the lattice equation gives

$$
\widehat W=\frac{1+\gamma\widehat P}{s+\gamma-ia_q\sin k},\qquad
I=\int_{-\pi}^{\pi}\frac{dk}{2\pi}\frac1{s+\gamma-ia_q\sin k}
=\frac1{\sqrt{(s+\gamma)^2+a_q^2}}.
\tag{S10}
$$

Choose the branch positive for real $s>0$. Solving $\widehat P=I(1+\gamma\widehat P)$ yields

$$
\boxed{\widehat P_\gamma=\frac1{\sqrt{(s+\gamma)^2+a_q^2}-\gamma}},
\qquad
\widehat n_c=\tfrac12(\widehat P_{\gamma_\uparrow}+\widehat P_{\gamma_\downarrow}).
\tag{S11}
$$

The square-root structure agrees with the single-channel resolvent of Bhat and Žnidarič [2, Eqs. (15), (40)]. Their frequency is $8J_{\rm BZ}\sin(q/2)$ and their coherence decay rate is $4\gamma_{\rm BZ}$. Matching the absolute hopping and decay rates requires $|J|=2|J_{\rm BZ}|$ and $\gamma=4\gamma_{\rm BZ}$.

The kinetic result follows by replacing $a_q$ with $2Jq$. At $q=0$ the propagator is $1/s$. At $\gamma=0$ it inverts to $J_0(a_qt)$, with $J_0$ the Bessel function of order zero. At fixed nonzero $a_q$, the zero-frequency limit is $(\sqrt{\gamma^2+a_q^2}+\gamma)/a_q^2$. For positive $\gamma$ its small-$q$ divergence is $1/(D_\sigma q^2)$.

### Inversion and weak dephasing

Set $b^2=a_q^2-\gamma^2$ and $B(t)=\sin(bt)/b$. Rationalizing the denominator, separating the term $I$ and using the convolution theorem gives

$$
\widetilde P_\gamma(q,t)=e^{-\gamma t}
\left[J_0(a_qt)+\gamma B(t)+\gamma^2
\int_0^t J_0(a_qu)B(t-u)\,du\right].
\tag{S12}
$$

Use $B(t)=t$ at $b=0$ and $\sinh(|b|t)/|b|$ for imaginary $b$. With $u=a_qt$ the fixed-time expansion of the weak species is

$$
\widetilde P_\gamma=J_0(u)+\gamma t[\mathrm{sinc}(u)-J_0(u)]
+(\gamma t)^2\left[\frac{J_1(u)}u+\frac{J_0(u)}2-\mathrm{sinc}(u)\right]
+O((\gamma t)^3).
\tag{S13}
$$

Here $\mathrm{sinc}(u)=\sin(u)/u$. The convolution at zero rate follows from $\mathcal L^{-1}[(s^2+a_q^2)^{-3/2}]=tJ_1(a_qt)/a_q$. For $\gamma=\gamma_\uparrow$, the expansion parameter is $rT$. This series loses accuracy in the crossover, so the numerical profiles use the unexpanded propagator.

### Continuum packet profiles

In dimensionless variables let $\\lambda=\\gamma_\\sigma/\\gamma_\\downarrow$. Expanding the kinetic resolvent geometrically in $\\lambda/\\sqrt{(p+\\lambda)^2+4Q^2}$ gives a sum over the number $m$ of momentum resets. Inverting each term yields a Poisson mixture. With $u=(X+2T)/(4T)$ and $a_m=(m+1)/2$, the unit packet for $|X|<2T$ is

$$
P_\\lambda(X,T)=\\frac{e^{-\\lambda T}}{4T}
\\sum_{m=0}^\\infty\\frac{(\\lambda T)^m}{m!}
\\frac{[u(1-u)]^{a_m-1}}{\\mathrm B(a_m,a_m)} .
$$

Here $\\mathrm B$ is the beta function. Each conditional density integrates to one and vanishes outside the kinetic light cone. The term $m=0$ gives the arcsine profile. For large $m$ the beta densities concentrate near the centre. The formula can be evaluated using bin averages to integrate the singular fronts. The sketches in Fig. 1 of the companion article illustrate these limiting regimes qualitatively. Each spin propagator is normalized separately. The balanced release weights both by one half.

<a id="variance"></a>

## 4. Second moment and asymptotic regimes

Symmetry fixes the mean position at zero. Expand at fixed $s>0$,

$$
\widehat P_\gamma=\frac1s-\frac{2J^2q^2}{s^2(s+\gamma)}+O(q^4).
\tag{S14}
$$

The lattice and kinetic kernels agree through this order. Using $-\partial_q^2$ at zero and inverting $1/[s^2(s+\gamma)]$ gives the unit-packet variance $4J^2(\gamma t+e^{-\gamma t}-1)/\gamma^2$. The balanced result is

$$
\boxed{V(T)=2\left(\frac{J}{\gamma_\downarrow}\right)^2
\left[\frac{h(rT)}{r^2}+h(T)\right]},\qquad
h(u)=u+e^{-u}-1.
\tag{S15}
$$

At short times $V\simeq2J^2t^2$. For fixed positive rates, $V\simeq(D_\uparrow+D_\downarrow)t$ at late times. For $r=0$ the first term in brackets becomes $T^2/2$ and the packet retains a ballistic component. The limits of zero rate and long time do not commute.

### An independent check from the second moment

Inverting the $q^2$ coefficient in Eq. (S14) gives $V_\sigma''(t)=4J^2e^{-\gamma_\sigma t}$ with $V_\sigma(0)=V_\sigma'(0)=0$. Integrating once yields the instantaneous diffusivity

$$
\frac12 V_\sigma'(t)=\frac{2J^2}{\gamma_\sigma}(1-e^{-\gamma_\sigma t}).
\tag{S15a}
$$

The long-time value agrees with Eq. (S9). In the interval $1\ll T\ll 1/r$ the leading terms of the two species give $V\simeq (J/\gamma_\downarrow)^2(T^2+2T)$, with corrections of order $(J/\gamma_\downarrow)^2(1+rT^3)$. This approximation does not apply throughout the fitted windows. At $T=1762$ in Fig. 2, $rT\simeq3.61$ and the up component is already crossing over to diffusion.

### Small-$Q$ expansion through fourth order

We use $n_s\equiv n_c=n_\uparrow+n_\downarrow$ for the sum, reserving $n_z$ for the imbalance. Define $X=\gamma_\downarrow x/J$, $Q=Jq/\gamma_\downarrow$, and $T=\gamma_\downarrow t$, with $J>0$. The transform $\widetilde n_s(Q,T)$ is normalized to one at $Q=0$. Let $p$ denote the Laplace variable conjugate to $T$. In the kinetic limit of Eq. (S11), expansion at fixed $p>0$ gives

$$
\widehat n_s(Q,p)=\frac1p
-Q^2\sum_{\lambda\in\{r,1\}}\frac{1}{p^2(p+\lambda)}
+Q^4\sum_{\lambda\in\{r,1\}}\frac{3p+2\lambda}{p^3(p+\lambda)^3}
+O(Q^6).
\tag{S15b}
$$

The sums count both spin channels, also when the rates coincide. To invert the fourth-order term, set $v=p/\lambda$. Its dimensionless partial fractions are
$$
\frac{3v+2}{v^3(v+1)^3}
=\frac{2}{v^3}-\frac{3}{v^2}+\frac3v-\frac3{v+1}+\frac1{(v+1)^3}.
$$

Inverting each term yields the expression for the total density at fixed time,

$$
\boxed{\begin{aligned}
\widetilde n_s(Q,T)={}&1-Q^2\left[\frac{h(rT)}{r^2}+h(T)\right]\\
&+Q^4\left[\frac{g(rT)}{r^4}+g(T)\right]+O(Q^6),\\
h(u)={}&u+e^{-u}-1,\\
g(u)={}&u^2-3u+3+\left(\frac{u^2}{2}-3\right)e^{-u}.
\end{aligned}}
\tag{S15c}
$$

Write the two brackets as $H(T)$ and $G(T)$. The continuum moments are $\langle X^2\rangle=2H$ and $\langle X^4\rangle=24G$. The small-$u$ limits $h(u)\sim u^2/2$ and $g(u)\sim u^4/8$ give the continuous limit at $r=0$.

**Lattice correction.** The exact dispersion in Eq. (S11) replaces $Q$ by $Q_{\rm lat}=(2J/\gamma_\downarrow)\sin(\gamma_\downarrow Q/2J)$. Consequently

$$
\widetilde n_s^{\rm lat}=1-HQ^2+
\left[G+\frac{\gamma_\downarrow^2}{12J^2}H\right]Q^4+O(Q^6).
\tag{S15d}
$$

In lattice-site units, $\langle x^4\rangle_{\rm lat}=24(J/\gamma_\downarrow)^4G+\langle x^2\rangle$. The variance in Eq. (S15) is unchanged.

<a id="fractional"></a>

### Comparison with symmetric space-fractional diffusion

For a unit source on the infinite line, the fractional Laplacian has Fourier multiplier $|Q|^z$. In the $X,T$ units of this section,

$$
\begin{aligned}
\partial_T n &= -D_z(-\partial_X^2)^{z/2}n,\\
\widehat n_{\rm frac}(Q,p)&=\frac1{p+D_z|Q|^z},\\
\widetilde n_{\rm frac}(Q,T)
&=e^{-D_zT|Q|^z}
=1-D_zT|Q|^z+\frac{D_z^2T^2}{2}|Q|^{2z}
+O(|Q|^{3z}).
\end{aligned}
\tag{S15e}
$$

Here $D_z=\kappa_z$ for the numerical choice $J=\gamma_\downarrow=1$. At $z=3/2$, the first two corrections are $-D_{3/2}T|Q|^{3/2}$ and $D_{3/2}^2T^2|Q|^3/2$. For any $1<z<2$, $D_z>0$ and $T>0$, the following limit separates the two models without choosing a fitted amplitude,

$$
\lim_{Q\to0}\frac{1-\widetilde n(Q,T)}{|Q|^z}
=\begin{cases}
0 & \text{spin-resolved chain, total density},\\
D_zT & \text{symmetric space-fractional diffusion}.
\end{cases}
\tag{S15f}
$$

The ideal fractional law has a divergent second moment, so its exponent describes the growth of a characteristic width such as a quantile. The chain has finite variance at every finite time. This rules out the ideal fractional propagator as an exact finite-time description.

**Order of limits.** Analyticity at fixed time alone cannot exclude a nonanalytic scaling limit. For fixed $r>0$, Eq. (S11) also fixes the long-time limit. With $K=Q\sqrt T$ held fixed, the two slow poles give
$$
\lim_{T\to\infty}\widetilde n_s(K/\sqrt T,T)
=\tfrac12\left(e^{-2K^2/r}+e^{-2K^2}\right).
\tag{S15g}
$$
With $Q=K/T^{1/z}$ and $1<z<2$, both pole exponents instead tend to zero and the transform tends to one. The fractional law would give $e^{-D_z|K|^z}$. Hence the asymptotic scaling is diffusive for fixed positive rates. This argument concerns the space-fractional equation in Eq. (S15e). KPZ has a distinct scaling function with finite variance, so we test it through the shape and peak decay in Sec. 7.


## 5. From a release to an equilibrium correlation

The release is a single particle in an equal incoherent spin mixture. For the other experiment take the stationary grand-canonical infinite-temperature state with independent orbital occupations $p=1/2$. Define $\hat n_c=\hat n_\uparrow+\hat n_\downarrow$ and

$$
S_c^{\rm conn}(x,t)=\langle\hat n_c(x,t)\hat n_c(0,0)\rangle-\langle\hat n_c\rangle^2.
\tag{S16}
$$

At equal times, $\langle c_b^\dagger c_a\,\delta\hat n_{0\sigma}\rangle=p(1-p)\delta_{a,0\sigma}\delta_{b,0\sigma}$. The adjoint dynamics of the bilinear is linear, so its covariance with the initial fluctuation evolves by the very same matrix equation. Each spin therefore contributes its orbital variance times its unit propagator,

$$
S_c^{\rm conn}=\tfrac14(P_\uparrow+P_\downarrow),\qquad
\chi=\sum_x S_c^{\rm conn}=\tfrac12,\qquad
n_c^{\rm release}=S_c^{\rm conn}/\chi.
\tag{S17}
$$

The equilibrium mean density is one per site. The release has unit **integrated** density. This distinction matters for other ensembles, polarized preparations and finite canonical systems.

## 6. Uniform relative-error criterion for finite-time scaling

Take $J=\gamma_\downarrow=1$ and define $\alpha=2/z$, $R(T)=V(T)/T^\alpha$. For a fixed exponent we minimize the largest relative error $|1-A/R|$. If $R$ ranges from $m$ to $M$, equalizing the two extreme errors gives

$$
A=\frac{2mM}{m+M},\qquad \epsilon=\frac{M-m}{M+m}.
\tag{S18}
$$

Find the late local maximum $M$ by solving

$$
\frac{d\log V}{d\log T}=
\frac{T[(1-e^{-rT})/r+1-e^{-T}]}{h(rT)/r^2+h(T)}=\alpha.
\tag{S19}
$$

Find the nearest times on either side with $R=M(1-\epsilon)/(1+\epsilon)$. Then $A=(1-\epsilon)M$. Vary $r$ until the times differ by 400. We first explored 1% and then tightened the tolerance to 0.1% for the sweep below. For $z=1.1$ the slope has three crossings and we used the last. This prescription selects one window per target. The instantaneous $2/(d\log V/d\log T)$ can still drift inside it.

## 7. Numerical inversion and scaling diagnostics

The original sweep used the lattice inversion in section 3 and an inverse FFT. The spatial grids had 4,312 to 8,470 sites, with the nominal fronts $|x|\simeq2|J|t$ inside the grid. For the weakly dephased species the oscillatory integral used cumulative Simpson quadrature with step 0.125 and direct quadrature near zero momentum. For the strongly dephased species, after $T=40$ we retained the slow pole for $|a_q|<\gamma$,

$$
\frac{\gamma}{\sqrt{\gamma^2-a_q^2}}
\exp\left[(-\gamma+\sqrt{\gamma^2-a_q^2})t\right],
\tag{S20}
$$

and neglected fast transients. The stored checks gave absolute errors below $10^{-9}$ for selected Fourier modes against direct quadrature, below $4\times10^{-7}$ for the variance and below $5\times10^{-16}$ for total mass. These checks cover the sampled runs.

For each window we took five approximately equally spaced integer times, about three units inside each endpoint. Set $y=x/T^{1/z}$ and $F_T(y)=T^{1/z}n_c(x,T)$. A common profile with finite nonzero $F(0)$ and convergent rescaled second moment predicts both $V\propto T^{2/z}$ and $n_c(0,T)\propto T^{-1/z}$. We estimated $\beta$ from minus the slope of a five-point log-log fit to the central density.

All three discrepancy columns are percentages of normalized $L^1$ distance, $100\int|F-G|\,dy/\int F\,dy$, averaged over the five times. They can reach 200%.

- **Drift** compares each curve to the middle curve, including its zero self-distance. Microscopic oscillations contribute to this measure.
- **KPZ** uses the stationary Prähofer–Spohn shape $g''/4$ normalized to unit area and scaled to variance $A$. Only $z=1.5$ has the KPZ exponent.
- **Fractional** uses the symmetric stable law $\widehat F(Q)=e^{-\kappa|Q|^z}$. We match the median absolute displacement at the middle time because this law has infinite variance for $z<2$. The two reference errors depend on the chosen matching rules.

| $z$ | $r$ | Window in $T$ | $A$ | $\beta$ | Drift % | KPZ % | Fractional % |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1.1 | 0.000472652323 | 1076.47–1476.47 | 3.0342 | 0.49410 | 17.00 | 102.78 | 73.63 |
| 1.2 | 0.000756933550 | 1427.67–1827.67 | 8.1237 | 0.53265 | 9.73 | 98.22 | 74.59 |
| 1.3 | 0.00107273727 | 1581.44–1981.44 | 18.3712 | 0.51051 | 5.51 | 94.80 | 74.89 |
| 1.4 | 0.00147555086 | 1616.78–2016.78 | 35.5123 | 0.50259 | 3.00 | 92.02 | 74.71 |
| 1.5 | 0.00204852529 | 1561.71–1961.71 | 59.1511 | 0.50283 | 1.62 | 89.38 | 73.92 |
| 1.6 | 0.00297019328 | 1426.00–1826.00 | 84.4892 | 0.50122 | 0.93 | 86.36 | 72.13 |
| 1.7 | 0.00472415122 | 1210.82–1610.82 | 100.5523 | 0.50153 | 0.61 | 82.20 | 68.57 |
| 1.8 | 0.00905344361 | 919.24–1319.24 | 92.0958 | 0.50137 | 0.44 | 75.18 | 61.44 |
| 1.9 | 0.0269146680 | 560.61–960.61 | 51.2091 | 0.50114 | 0.28 | 59.71 | 45.47 |

The table summarizes the earlier microscopic runs. Rechecking the variance on a mesh with step 0.1 gives a maximum relative error of 0.1% to rounding for every row, using unrounded parameters. The displayed windows span 0.096–0.234 decades.

### What the $z=1.5$ case tells us

The variance mimics $T^{4/3}$ while the peak decays approximately as $T^{-0.503}$, well away from $T^{-2/3}$. Even a small mean drift of 1.62% can coexist with a large shape discrepancy. A narrow component dominates the peak while a broad component controls the second moment. At fixed positive rates the small-$q$ poles ultimately give diffusive scaling. The five-point peak fits are finite-window diagnostics, and resolving the two spin components separately would test the mechanism directly.

### Spin decomposition and a test of single-scale spreading

With both species centred at zero, the fractions of the variance and peak due to the weakly dephased spin are

$$
f_V=\frac{h(rT)}{h(rT)+r^2h(T)},\qquad
f_0=\frac{P_\uparrow(0,T)}{P_\uparrow(0,T)+P_\downarrow(0,T)} .
\tag{S21}
$$

![Spin-resolved packet and equilibrium response](figures/profiles.png)

**Figure S1.** Recalculation of Fig. 4 using 8,316 Fourier sites. At $T=1762$, Eq. (S21) gives $f_V=0.997205$ and $f_0=0.044561$. The five times $1565,1663,1762,1860,1959$ give $\beta=0.50283$. The largest absolute deviation of the numerical variance from Eq. (S15) is below $10^{-8}$ for these five samples.

For a normalized scaling function with a finite central value and a convergent second moment, the combination $B(T)=n_c(0,T)\sqrt{V(T)}$ approaches $F(0)\sqrt{\int y^2 F(y)\,dy}$. Over the fitted interval the separate power laws instead predict $B(T)\propto T^{1/z-\beta}\simeq T^{0.164}$. This finite-window slope quantifies the disagreement between the two observables. It is not an asymptotic exponent.

## Project figures and further reading

Figures in the companion article use Eq. (S15), a new inversion of Eq. (S12) for the representative case, and the sweep table in Sec. 7.

- [Connected correlations on linear axes](figures/z_sweep_collapse.png) and [logarithmic axes](figures/z_sweep_collapse_log.png).
- [Numerical guide](03_Numerical_guide.md) and [simulation script](numerics/simulate_z_sweep.py).
- Coppola, Landi and Karevski, [Wigner dynamics for quantum gases under inhomogeneous gain and loss processes with dephasing](https://arxiv.org/abs/2212.11029).
- Bhat and Žnidarič, [Transfer matrix approach to quantum systems subject to certain Lindblad evolution](https://arxiv.org/abs/2501.13560v2), pp. 4–6.
- [Numerical table used for the KPZ comparison](https://github.com/patperry/kpztable/blob/master/table/gy-deriv.txt).


## References

[1] V. Eisler, [Crossover between ballistic and diffusive transport: The Quantum Exclusion Process](https://arxiv.org/abs/1104.4050), arXiv:1104.4050 (2011).

[2] J. M. Bhat and M. Žnidarič, [Transfer matrix approach to quantum systems subject to certain Lindblad evolution](https://arxiv.org/abs/2501.13560v2), arXiv:2501.13560v2 (2025), Eqs. (15), (40)–(43).

[3] Y.-P. Wang, C. Fang and J. Ren, [Superdiffusive transport in quasi-particle dephasing models](https://doi.org/10.21468/SciPostPhys.17.6.150), SciPost Phys. **17**, 150 (2024), Eq. (13) and Sec. 3.

[4] M. Coppola, [Exact solution to a Bhatnagar–Gross–Krook-type equation for quantum lattice gases with dephasing noise](https://arxiv.org/abs/2501.12155v2), arXiv:2501.12155v2 (2025), Secs. II–VI.

