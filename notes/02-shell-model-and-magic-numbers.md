# Chapter 02 — The Nuclear Shell Model, Spin–Orbit Coupling & Magic Numbers

> **Primary References:** M. Goeppert Mayer, *Phys. Rev.* **75**, 1969 (1949); O. Haxel, J. H. D. Jensen & H. E. Suess, *Phys. Rev.* **75**, 1766 (1949); K. S. Krane, *Introductory Nuclear Physics*, Ch. 5; Xiting Lu (卢希庭), *Nuclear Physics* (《原子核物理》, Ch. 7).  
> **Code Verification:** [`nucdata/masses.py`](../nucdata/masses.py) (`MAGIC_NUMBERS`, `shell_residual_mev`)

---

## 2.1 Empirical Breakdown of the Smooth Liquid Drop

While the Bethe–Weizsäcker SEMF predicts bulk binding energies to $\sim 1\%$, plotting the **shell residual** $\Delta B(Z, A) = B_{\text{AME2020}}(Z, A) - B_{\text{SEMF}}(Z, A)$ reveals sharp positive spikes whenever the proton number $Z$ or neutron number $N$ equals one of the seven **nuclear magic numbers**:

$$Z, N \in \{2,\; 8,\; 20,\; 28,\; 50,\; 82,\; 126\}$$

![SEMF binding residuals showing sharp shell peaks at magic numbers](../assets/figures/01-semf-and-shell-residuals.svg)

Across the chart of nuclides, magic closures manifest across five independent nuclear engineering observables:

1. **Binding Energy Residuals:** Doubly-magic nuclei sit sharply above the smooth liquid-drop surface—most dramatically $^{132}\text{Sn}$ ($Z=50, N=82$, $\Delta B = +12.03\text{ MeV}$) and $^{208}\text{Pb}$ ($Z=82, N=126$, $\Delta B = +5.43\text{ MeV}$).
2. **Abrupt Drops in Separation Energy $S_n$ and $S_p$:** Removing a neutron from a closed shell (e.g., $^{16}\text{O}$: $S_n = 15.66\text{ MeV}$; $^{208}\text{Pb}$: $S_n = 7.37\text{ MeV}$) requires far more energy than removing the single valence neutron outside the closed core ($^{17}\text{O}$: $S_n = 4.14\text{ MeV}$; $^{209}\text{Pb}$: $S_n = 3.94\text{ MeV}$).
3. **Vanishing Thermal Neutron Capture Cross Sections:** Closed-shell nuclei possess sparse low-lying compound levels and very small $\sigma_\gamma(0.0253\text{ eV})$—explaining why **Zircaloy cladding** ($^{90}\text{Zr}$, $N=50$, $\sigma_\gamma = 0.011\text{ b}$), **oxygen** ($^{16}\text{O}$, $Z=8, N=8$, $\sigma_\gamma = 0.19\text{ mb}$), and **lead/bismuth fast-reactor coolant** ($^{208}\text{Pb}$, $^{209}\text{Bi}$, $N=126$) are nearly transparent to neutrons.
4. **Zero Electric Quadrupole Moment ($Q_0 = 0$):** Doubly-magic nuclei are strictly spherical, whereas mid-shell lanthanides and actinides ($^{235}\text{U}, ^{238}\text{U}$) exhibit permanent prolate quadrupole deformation ($\beta_2 \approx 0.26$), creating the negative mid-shell residual ($\Delta B \approx -9.7\text{ MeV}$).
5. **Asymmetric Fission Pinning:** The heavy fission fragment peak of $^{235}\text{U}$, $^{239}\text{Pu}$, and $^{252}\text{Cf}$ remains tightly pinned near $A_H \approx 138\text{--}140$ because scission preferentially forms a tightly bound spherical core near doubly-magic $^{132}\text{Sn}$ ($Z=50, N=82$).

![Chart of nuclides with magic closures and beta stability valley](../assets/figures/02-nuclide-stability-valley.svg)

---

## 2.2 Central Mean-Field Potentials: Harmonic Oscillator & Woods–Saxon

Despite the strong short-range nucleon–nucleon force, the **Pauli exclusion principle** suppresses interior nucleon–nucleon collisions because nearly all low-lying momentum states are occupied. Consequently, each nucleon moves with a long mean free path inside a smooth self-consistent central mean field $V(r)$.

### 3D Isotropic Harmonic Oscillator Baseline

Starting with $V_{\text{HO}}(r) = \frac{1}{2} m \omega^2 r^2$, the radial–angular eigenvalues depend only on the principal oscillator quantum number $\mathcal{N} = 2(n-1) + \ell$:

$$E_{\mathcal{N}} = \left(\mathcal{N} + \frac{3}{2}\right)\hbar\omega, \qquad \hbar\omega \approx 41\,A^{-1/3}\text{ MeV}$$

Accounting for spin degeneracy $2(2\ell+1)$, each major oscillator shell holds $D(\mathcal{N}) = (\mathcal{N}+1)(\mathcal{N}+2)$ identical nucleons, giving cumulative closures:

$$\sum_{\mathcal{N}=0}^{K} (\mathcal{N}+1)(\mathcal{N}+2) = 2,\; 8,\; 20,\; 40,\; 70,\; 112,\; 168$$

The harmonic oscillator reproduces the first three magic numbers ($2, 8, 20$), but **fails completely** for $28, 50, 82, 126$.

### Realistic Woods–Saxon Potential

A realistic finite-range nuclear potential flattens in the interior and falls smoothly across surface thickness $a \approx 0.55\text{ fm}$:

$$V_{\text{WS}}(r) = \frac{-V_0}{1 + \exp\!\bigl[(r - R)/a\bigr]}, \qquad V_0 \approx 50\text{ MeV},\quad R = 1.25\,A^{1/3}\text{ fm}$$

The Woods–Saxon well lifts the $\ell$-degeneracy within each oscillator shell—lowering high-$\ell$ states (which spend more time near the flattened outer rim where the Woods–Saxon well is deeper than a parabola)—yet still cannot reproduce $28, 50, 82, 126$ without spin–orbit coupling.

---

## 2.3 The Mayer–Jensen Spin–Orbit Interaction

In 1949, Maria Goeppert Mayer and J. Hans D. Jensen independently introduced a strong **attractive nuclear spin–orbit term** (opposite in sign and $\sim 10^2\times$ stronger relative to well depth than atomic fine structure):

$$H = -\frac{\hbar^2}{2m}\nabla^2 + V_{\text{WS}}(r) + V_{\text{so}}(r)\,\mathbf{L}\cdot\mathbf{S}, \qquad V_{\text{so}}(r) = -\lambda_{\text{so}}\,\frac{1}{r}\frac{dV_{\text{WS}}}{dr}$$

Because $\mathbf{J} = \mathbf{L} + \mathbf{S}$ satisfies $2\,\mathbf{L}\cdot\mathbf{S} = \mathbf{J}^2 - \mathbf{L}^2 - \mathbf{S}^2$, every orbital with $\ell \ge 1$ splits into two total-angular-momentum subshells $j = \ell \pm \frac{1}{2}$:

$$\langle \mathbf{L}\cdot\mathbf{S} \rangle = \frac{\hbar^2}{2}\begin{cases} +\ell & j = \ell + \frac{1}{2}\quad (\text{aligned, pushed DOWN in energy}) \\ -(\ell + 1) & j = \ell - \frac{1}{2}\quad (\text{anti-aligned, pushed UP in energy}) \end{cases}$$

The energy splitting between partners is proportional to $(2\ell + 1)$:

$$\Delta E_{\text{so}}(n, \ell) = E_{j=\ell-1/2} - E_{j=\ell+1/2} = \frac{2\ell+1}{2}\,\hbar^2\,\langle \lambda_{\text{so}} r^{-1} V'_{\text{WS}} \rangle \approx 20\,A^{-2/3}\,\frac{2\ell+1}{2}\text{ MeV}$$

For high-$\ell$ **intruder orbitals** ($1f_{7/2}$ with $\ell=3$, $1g_{9/2}$ with $\ell=4$, $1h_{11/2}$ with $\ell=5$, $1i_{13/2}$ with $\ell=6$), the downward shift is so large that the $j = \ell + \frac{1}{2}$ subshell drops completely into the next lower major oscillator shell, generating the exact experimental magic gaps!

| Major Shell | Subshells Included ($n\ell_j$) | Capacity $\sum (2j+1)$ | Cumulative Closure | Intruder Orbital Creating Gap |
| :---: | :--- | :---: | :---: | :--- |
| 1 | $1s_{1/2}$ | 2 | **2** | — |
| 2 | $1p_{3/2},\, 1p_{1/2}$ | 6 | **8** | — |
| 3 | $1d_{5/2},\, 2s_{1/2},\, 1d_{3/2}$ | 12 | **20** | — |
| 4 | $1f_{7/2}$ | 8 | **28** | $1f_{7/2}$ splits down from $\mathcal{N}=3$ |
| 5 | $2p_{3/2},\, 1f_{5/2},\, 2p_{1/2},\, 1g_{9/2}$ | 22 | **50** | $1g_{9/2}$ drops down from $\mathcal{N}=4$ |
| 6 | $1g_{7/2},\, 2d_{5/2},\, 2d_{3/2},\, 3s_{1/2},\, 1h_{11/2}$ | 32 | **82** | $1h_{11/2}$ drops down from $\mathcal{N}=5$ |
| 7 | $1h_{9/2},\, 2f_{7/2},\, 2f_{5/2},\, 3p_{3/2},\, 3p_{1/2},\, 1i_{13/2}$ | 44 | **126** | $1i_{13/2}$ drops down from $\mathcal{N}=6$ |

---

## 2.4 Ground-State Spin, Parity, and Reactor Material Implications

In the **extreme single-particle shell model**, pairs of identical nucleons in a subshell couple to $J^\pi = 0^+$, so:
- Every **even–even** nucleus has ground state $J^\pi = 0^+$ (giving statistical spin weight $g_J = \frac{2J+1}{2(2I+1)} = 1.0$ for $s$-wave neutron capture on $^{238}\text{U}$, as used in `nucdata.resonances.U238_RES_6P67EV`!).
- Every **odd-$A$** nucleus takes its spin and parity from the single unpaired nucleon: $J = j$, $\pi = (-1)^\ell$. For example, $^{17}\text{O}$ has 1 neutron beyond doubly-magic $^{16}\text{O}$ in $1d_{5/2}$, giving $J^\pi = \frac{5}{2}^+$ exactly matching experiment.
- The huge level spacing near magic closures directly determines nuclear engineering material selection: $^{90}\text{Zr}$ ($N=50$) forms the structural matrix of PWR fuel cladding, $^{208}\text{Pb}$ ($Z=82, N=126$) serves as high-$Z$ gamma shielding and heavy-liquid-metal coolant without severe $(n,\gamma)$ activation, and $^{132}\text{Sn}$ ($Z=50, N=82$) governs the entire fission product inventory distribution.
