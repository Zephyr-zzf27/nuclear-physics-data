# Chapter 01 — Nuclear Binding Energy & the Bethe–Weizsäcker Semi-Empirical Mass Formula

> **Primary References:** K. S. Krane, *Introductory Nuclear Physics*, Ch. 3 (Wiley, 1988); Xiting Lu (卢希庭), *Nuclear Physics* (《原子核物理》, Ch. 2); M. Wang et al., *The AME 2020 Atomic Mass Evaluation*, Chinese Physics C **45**, 030003 (2021).  
> **Code Verification:** [`nucdata/masses.py`](../nucdata/masses.py) · Verified in [`tests/test_nucdata.py`](../tests/test_nucdata.py)

---

## 1.1 Mass Defect, Atomic Mass Excess, and Nuclear Binding Energy

Every nuclear reaction—whether thermal fission of $^{235}\text{U}$, $\text{D–T}$ fusion, or radiative neutron capture in $^{238}\text{U}$—is governed by the exact rest-mass balance of neutral atoms. Because atomic masses are measured in Penning-trap mass spectrometers to relative precision $\sim 10^{-10}$, evaluated nuclear data libraries such as **AME2020** tabulate the **atomic mass excess** $\Delta(Z, A)$ rather than raw atomic mass:

$$\Delta(Z, A) \equiv \bigl[M_{\text{atom}}(Z, A) - A\,u\bigr]\,c^2, \qquad 1\,u\cdot c^2 = 931.494\,102\,42\text{ MeV}$$

where $u = \frac{1}{12} M(^{12}\text{C})$ defines $\Delta(^{12}\text{C}) \equiv 0\text{ MeV}$ identically. Using neutral atomic masses automatically cancels the electron rest-mass contribution $Z m_e c^2$ in binding energies (neglecting sub-keV atomic electron binding shifts):

$$B(Z, A) = \bigl[Z M(^{1}\text{H}) + N m_n - M_{\text{atom}}(Z, A)\bigr]\,c^2 = Z\Delta(^{1}\text{H}) + N\Delta(n) - \Delta(Z, A)$$

with CODATA 2018 / AME2020 fundamental constants $\Delta(^{1}\text{H}) = 7.288\,971\,064\text{ MeV}$ and $\Delta(n) = 8.071\,318\,1\text{ MeV}$ ($N = A - Z$).

The **mean binding energy per nucleon** $B(Z, A)/A$ is the central energetic metric of nuclear engineering:

- For light nuclides ($A < 56$), $B/A$ rises steeply from $1.112\text{ MeV}$ ($^{2}\text{H}$) to $7.074\text{ MeV}$ ($^{4}\text{He}$) and $7.976\text{ MeV}$ ($^{16}\text{O}$). Fusing light nuclei moves *up* the curve, releasing large energy per nucleon ($\text{D}+\text{T} \to {^{4}\text{He}} + n$, $Q = 17.589\text{ MeV}$, or $3.52\text{ MeV/nucleon}$).
- The curve peaks in the **iron–nickel region**, reaching a global maximum at $^{62}\text{Ni}$ ($8.7946\text{ MeV/nucleon}$), closely followed by $^{56}\text{Fe}$ ($8.7904\text{ MeV/nucleon}$).
- For heavy actinides, long-range Coulomb repulsion among protons gradually lowers $B/A$ to $7.5909\text{ MeV}$ ($^{235}\text{U}$) and $7.5701\text{ MeV}$ ($^{238}\text{U}$). Splitting a $^{235}\text{U}$ nucleus into two fragments near $A \approx 95$ and $A \approx 139$ ($B/A \approx 8.5\text{ MeV}$) converts $\sim 0.85\text{ MeV/nucleon} \times 235 \approx 200\text{ MeV}$ into kinetic, gamma, and beta decay energy.

![SEMF binding energy per nucleon vs AME2020 and shell residuals](../assets/figures/01-semf-and-shell-residuals.svg)

---

## 1.2 Derivation of the Bethe–Weizsäcker Semi-Empirical Mass Formula (SEMF)

Nuclear matter exhibits two macroscopic signatures of an **incompressible charged Fermi liquid drop**:

1. **Constant interior density:** Electron scattering gives nuclear charge radii $R(A) \approx r_0 A^{1/3}$ with $r_0 \approx 1.25\text{ fm}$, implying constant nucleon density $\rho_0 \approx 0.16\text{ fm}^{-3}$.
2. **Short-range saturation of the strong force:** Nucleons interact primarily with nearest neighbors ($\sim 1\text{--}2\text{ fm}$), so total binding energy scales linearly with $A$ rather than $A(A-1)/2$.

Summing five distinct physical contributions yields the **Bethe–Weizsäcker Semi-Empirical Mass Formula**:

$$B_{\text{SEMF}}(Z, A) = \underbrace{a_v A}_{\text{volume}} - \underbrace{a_s A^{2/3}}_{\text{surface}} - \underbrace{a_c \frac{Z(Z-1)}{A^{1/3}}}_{\text{Coulomb}} - \underbrace{a_a \frac{(A - 2Z)^2}{A}}_{\text{asymmetry}} + \underbrace{\delta(Z, A)}_{\text{pairing}}$$

Each term captures an exact physical mechanism:

| Term | Expression | Physical Origin | Coefficient in `nucdata.masses` |
| :--- | :--- | :--- | :---: |
| **Volume** | $+a_v A$ | Saturated short-range nearest-neighbor strong attraction | $a_v = 15.56\text{ MeV}$ |
| **Surface** | $-a_s A^{2/3}$ | Surface nucleons lack outer neighbors; area $\propto R^2 \propto A^{2/3}$ | $a_s = 17.23\text{ MeV}$ |
| **Coulomb** | $-a_c Z(Z-1)A^{-1/3}$ | Electrostatic energy of a uniformly charged sphere $\frac{3}{5}\frac{e^2}{4\pi\varepsilon_0 R}Z(Z-1)$ | $a_c = 0.700\text{ MeV}$ |
| **Asymmetry** | $-a_a (N-Z)^2 / A$ | Pauli exclusion + Fermi-gas kinetic penalty for $N \neq Z$ | $a_a = 23.285\text{ MeV}$ |
| **Pairing** | $\pm a_p A^{-1/2}$ or $0$ | Spin-singlet ($J^\pi = 0^+$) short-range nucleon pairing gap | $a_p = 12.0\text{ MeV}$ |

Specifically, the pairing term is:

$$\delta(Z, A) = \begin{cases} +a_p A^{-1/2} & \text{even-}Z,\;\text{even-}N \\ 0 & \text{odd-}A \\ -a_p A^{-1/2} & \text{odd-}Z,\;\text{odd-}N \end{cases}$$

### Pauli Exclusion Origin of the Asymmetry Term

Modeling protons and neutrons as two independent degenerate 3D Fermi gases inside volume $V = \frac{4}{3}\pi r_0^3 A$, the Fermi energy scales as $\varepsilon_F \propto (N_q / V)^{2/3}$. Expanding the total kinetic energy $E_K = \frac{3}{5}(Z \varepsilon_{F,p} + N \varepsilon_{F,n})$ around symmetric matter ($Z = N = A/2$) in terms of $\epsilon = (N - Z)/A$ yields:

$$\Delta E_K = \frac{1}{3}\,\varepsilon_{F0}\,\frac{(N-Z)^2}{A} + \mathcal{O}(\epsilon^4)$$

With $\varepsilon_{F0} \approx 37\text{ MeV}$, pure kinetic energy supplies $\sim 12.3\text{ MeV}$, while the isospin-dependent exchange potential of the nucleon–nucleon interaction contributes the remaining $\sim 11.0\text{ MeV}$, totaling $a_a \approx 23.3\text{ MeV}$.

---

## 1.3 Quantitative Comparison Against AME2020 Evaluated Benchmarks

Evaluating `nucdata.masses` against the curated 87-nuclide AME2020 table verifies both the remarkable global accuracy of the liquid-drop formula (better than $\sim 1\%$ across medium and heavy nuclei) and the systematic **microscopic shell residuals** $\Delta B = B_{\text{AME2020}} - B_{\text{SEMF}}$:

| Nuclide | $Z$ | $A$ | $B/A$ AME2020 (MeV) | $B/A$ SEMF (MeV) | Shell Residual $\Delta B$ (MeV) | Nuclear Significance |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| $^{4}\text{He}$ | 2 | 4 | 7.0739 | 5.9853 | **+4.354** | Doubly-magic ($Z=2, N=2$) $\alpha$-cluster |
| $^{16}\text{O}$ | 8 | 16 | 7.9762 | 7.9375 | **+0.620** | Doubly-magic ($Z=8, N=8$), $\text{H}_2\text{O}/\text{UO}_2$ |
| $^{56}\text{Fe}$ | 26 | 56 | 8.7904 | 8.8426 | $-2.924$ | Iron-peak RPV structural benchmark |
| $^{62}\text{Ni}$ | 28 | 62 | 8.7946 | 8.8566 | $-3.847$ | Global maximum of $B/A$ in nature |
| $^{132}\text{Sn}$ | 50 | 132 | 8.3549 | 8.2638 | **+12.026** | Doubly-magic ($Z=50, N=82$) fission anchor |
| $^{208}\text{Pb}$ | 82 | 208 | 7.8675 | 7.8414 | **+5.426** | Heaviest stable doubly-magic ($Z=82, N=126$) |
| $^{235}\text{U}$ | 92 | 235 | 7.5909 | 7.6301 | $-9.207$ | Primary PWR thermally fissile fuel |
| $^{238}\text{U}$ | 92 | 238 | 7.5701 | 7.6109 | $-9.704$ | Fertile fuel; deformed mid-shell actinide |

---

## 1.4 Analytical Valley of $\beta$-Stability & Isobar Mass Parabolas

Holding the mass number $A$ fixed, the neutral atomic mass $M(Z, A)c^2 = Z\Delta(^{1}\text{H}) + (A-Z)\Delta(n) - B_{\text{SEMF}}(Z, A) + A\,u c^2$ is a quadratic parabola in $Z$ (for odd $A$, a single parabola; for even $A$, two parabolas separated vertically by $2 a_p A^{-1/2}$ between even–even and odd–odd isobars). Minimizing $\partial M / \partial Z = 0$ gives the **valley of $\beta$-stability**:

$$Z_{\min}(A) = \frac{\dfrac{A}{2}\left(1 + \dfrac{\Delta(n) - \Delta(^{1}\text{H})}{4 a_a}\right)}{1 + \dfrac{a_c}{4 a_a}\,A^{2/3}} \approx \frac{0.5042\,A}{1 + 0.007\,516\,A^{2/3}}$$

- For light nuclei ($A \lesssim 40$), $0.0075\,A^{2/3} \ll 1$, so $Z_{\min} \approx A/2$ ($N/Z \approx 1.0$).
- For heavy nuclei ($A = 238$), Coulomb repulsion bends the valley to $Z_{\min}(238) = 92.9$ ($N/Z \approx 1.56$).
- Crucially, when $^{235}\text{U}$ ($N/Z = 1.55$) splits into $A \approx 92\text{--}141$ fragments (whose stable $N/Z$ is only $\sim 1.30\text{--}1.42$), the fragments are born **deeply neutron-rich**, initiating chains of 3–4 consecutive $\beta^-$ decays—the physical origin of both reactor **decay heat** and **delayed neutrons**.

---

## 1.5 Pairing Energy and Thermal Fissility of $^{235}\text{U}$ vs. $^{238}\text{U}$

The SEMF pairing term directly explains the single most important asymmetry in nuclear power engineering: why $^{235}\text{U}$ fissions with zero-energy thermal neutrons while $^{238}\text{U}$ requires fast neutrons above $\sim 1.2\text{ MeV}$. Computing the one-neutron separation energy $S_n(Z, A) = B(Z, A) - B(Z, A-1)$ from `nucdata.masses.neutron_separation_energy`:

- **$^{235}\text{U} + n \to {^{236}\text{U}}^*$ (even–odd $\to$ even–even):** Forming a paired neutron state releases $S_n(^{236}\text{U}) = 6.545\text{ MeV}$, exceeding the fission barrier $E_f \approx 5.7\text{ MeV}$ by $+0.85\text{ MeV}$. Thermal fission proceeds instantaneously without kinetic threshold.
- **$^{238}\text{U} + n \to {^{239}\text{U}}^*$ (even–even $\to$ even–odd):** Breaking pairing symmetry lowers the excitation energy to $S_n(^{239}\text{U}) = 4.806\text{ MeV}$, falling $1.4\text{ MeV}$ *below* the $^{239}\text{U}$ fission barrier $E_f \approx 6.2\text{ MeV}$. Only fast fission neutrons above $\sim 1.2\text{ MeV}$ overcome the barrier ($\sigma_f \approx 0.54\text{ b}$ plateau).
- **$^{239}\text{Pu} + n \to {^{240}\text{Pu}}^*$ (even–odd $\to$ even–even):** $S_n(^{240}\text{Pu}) = 6.534\text{ MeV} > E_f \approx 5.5\text{ MeV}$, confirming thermal fissility of bred plutonium.
