# Chapter 08 — Flux-Weighted Multi-Group Cross-Section Condensation & PWR Homogenization

> **Primary References:** J. J. Duderstadt & L. J. Hamilton, *Nuclear Reactor Analysis*, Ch. 10; Zhongsheng Xie (谢仲生), *Nuclear Reactor Physics Analysis* (《核反应堆物理分析》, Ch. 6–7); W. M. Stacey, *Nuclear Reactor Physics*, Ch. 4 & 10.  
> **Code Verification:** [`nucdata/condensation.py`](../nucdata/condensation.py) (`canonical_pwr_flux_spectrum`, `condense_two_group`, `condense_pwr_lattice_2g`)

---

## 8.1 Principle of Reaction-Rate Preservation

Continuous-energy neutron cross sections vary over more than **ten orders of magnitude** in energy ($10^{-4}\text{ eV}$ to $1.5 \times 10^7\text{ eV}$) and exhibit thousands of sharp resonant spikes. To perform full-core 2D/3D nodal diffusion calculations (Pillar 03 `reactor-physics-atlas`) or multiphysics transient simulations (Pillar 07), the energy domain is partitioned into $G$ discrete energy groups $[E_g, E_{g-1}]$ (with standard PWR 2-group boundary $E_{\text{cut}} = 0.625\text{ eV}$ separating Group 1 fast/epithermal neutrons from Group 2 thermal neutrons).

Integrating the continuous neutron balance equation over group $g$ dictates the **exact flux-weighted condensation rule** that strictly preserves every reaction rate $R_{x,g} = \bar{\Sigma}_{x,g}\Phi_g$:

$$\Phi_g \equiv \int_{E_g}^{E_{g-1}} \phi(E)\,dE, \qquad \bar{\sigma}_{x,g} \equiv \frac{\displaystyle\int_{E_g}^{E_{g-1}} \sigma_x(E)\,\phi(E)\,dE}{\displaystyle\int_{E_g}^{E_{g-1}} \phi(E)\,dE}$$

Two subtle physics requirements distinguish rigorous reactor condensation from naive averaging:

1. **Spatial–Energy Self-Shielding:** Inside a heterogeneous $\text{UO}_2$ fuel pin, the resonance flux is depressed by $\frac{\sigma_b}{\sigma_t(E,T)+\sigma_b}$, while thermal flux in the fuel pellet is depressed relative to the surrounding water moderator by the **thermal disadvantage factor** ($f_{\text{fuel}} \approx 0.86$, $f_{\text{mod}} \approx 1.04$).
2. **Inverse-Transport Weighting of Diffusion Coefficients:** Because Fick's law gives $J(E) = -D(E)\nabla\phi(E)$ with $D(E) = \frac{1}{3\Sigma_{\text{tr}}(E)}$, exact leakage preservation requires condensing $D(E)$ directly rather than inverting $\bar{\Sigma}_{\text{tr},g}$:

$$D_g = \frac{\displaystyle\int_{E_g}^{E_{g-1}} \frac{1}{3\Sigma_{\text{tr}}(E)}\,\phi(E)\,dE}{\displaystyle\int_{E_g}^{E_{g-1}} \phi(E)\,dE}, \qquad \Sigma_{\text{tr}}(E) = \Sigma_a(E) + \sum_i \bigl(1 - \bar{\mu}_{0,i}\bigr)\Sigma_{s,i}(E)$$

By Jensen's inequality ($1/x$ is convex), $\langle 1/(3\Sigma_{\text{tr}})\rangle_1 > 1/(3\langle\Sigma_{\text{tr}}\rangle_1)$: hydrogen scattering drops sharply from $20.4\text{ b}$ at $10\text{ keV}$ to $\sim 3\text{ b}$ at $2\text{ MeV}$, elevating PWR fast diffusion $D_1$ from $\sim 1.04\text{ cm}$ (naive inverse) to the physically accurate **$D_1 \approx 1.53\text{ cm}$**!

---

## 8.2 Three-Region PWR Neutron Flux Weighting Spectrum $\phi(E)$

In `nucdata.condensation.canonical_pwr_flux_spectrum`, the continuous PWR weighting spectrum joins three analytical physical regimes smoothly across 11 decades of energy:

1. **Hardened Thermal Maxwellian ($E \lesssim 0.4\text{ eV}$):** Absorption hardening shifts the effective neutron temperature $T_n \approx T_{\text{mod}} + 45\text{ K} \approx 625\text{ K}$:
   $$\phi_{\text{th}}(E) = \frac{E}{(k_B T_n)^2}\,\exp\!\left(-\frac{E}{k_B T_n}\right)$$
2. **Epithermal $1/E$ Slowing-Down Asymptote ($0.4\text{ eV} \lesssim E \lesssim 0.25\text{ MeV}$):** Elastic moderation in light water produces constant slowing-down density $q(E) = \xi \Sigma_s E \phi(E) = \text{const} \Rightarrow \phi_{\text{epi}}(E) \propto 1/E$ (flat plateau in lethargy coordinates $E\,\phi(E)$).
3. **Fast Watt Fission Peak ($0.25\text{ MeV} \lesssim E \lesssim 15\text{ MeV}$):** Directly driven by the normalized $^{235}\text{U}$ prompt fission spectrum $\chi_{\text{Watt}}(E)$.

The resulting fast-to-thermal flux ratio $\Phi_1 / \Phi_2 = 3.91$ matches commercial 17×17 PWR lattices ($\sim 3.5\text{--}4.5$).

![Three-region PWR spectrum weighting and condensed 2-group constants](../assets/figures/05-two-group-condensation.svg)

---

## 8.3 Fermi Slowing-Down Group-Transfer Cross Section $\Sigma_{1\to 2}$

Neutrons leave Group 1 and enter Group 2 by slowing down across the thermal cutoff boundary $E_{\text{cut}} = 0.625\text{ eV}$. Equating the two-group downscatter rate $\Sigma_{1\to 2}\Phi_1$ to the continuous **Fermi slowing-down density** $q(E_{\text{cut}})$ across $E_{\text{cut}}$ yields:

$$\Sigma_{1\to 2} = \frac{q(E_{\text{cut}})}{\Phi_1} = \frac{\bigl(\xi_{\text{H}}\Sigma_{s,\text{H}} + \xi_{\text{O}}\Sigma_{s,\text{O}}\bigr)\,E_{\text{cut}}\,\phi_{\text{epi}}(E_{\text{cut}})}{\Phi_1}$$

where the average logarithmic energy decrement per elastic collision is $\xi_i = 1 + \frac{\alpha_i}{1-\alpha_i}\ln\alpha_i$ ($\alpha_i = \bigl(\frac{A_i - 1}{A_i + 1}\bigr)^2$), giving $\xi_{\text{H}} = 1.000$ and $\xi_{\text{O}} = 0.120$. The total fast removal cross section is $\Sigma_{R1} = \Sigma_{a1} + \Sigma_{1\to 2}$, and the exact **two-group infinite multiplication factor** is:

$$k_\infty = \underbrace{\frac{\nu\Sigma_{f1}}{\Sigma_{R1}}}_{\text{fast fission}} + \underbrace{\left(\frac{\Sigma_{1\to 2}}{\Sigma_{R1}}\right)}_{p}\underbrace{\left(\frac{\nu\Sigma_{f2}}{\Sigma_{a2}}\right)}_{\eta f}$$

---

## 8.4 Verified Homogenized 2-Group PWR Constants (`nucdata.condensation`)

Evaluating `condense_pwr_lattice_2g` for a canonical 17×17 PWR assembly ($3.2\text{ wt\% } \text{UO}_2$, $T_{\text{mod}} = 580\text{ K}$, $\rho_{\text{H}_2\text{O}} = 0.712\text{ g/cm}^3$) reproduces classical IAEA-2D and Westinghouse PWR lattice constants directly from microscopic ENDF/B-VIII.0 data:

| Parameter | 0 ppm B ($900\text{ K}$) | **600 ppm B ($900\text{ K}$, HFP)** | 1200 ppm B ($900\text{ K}$) | IAEA-2D Benchmark Reference |
| :--- | :---: | :---: | :---: | :---: |
| $D_1$ (cm) | 1.529 | **1.528** | 1.528 | 1.50 |
| $D_2$ (cm) | 0.397 | **0.394** | 0.391 | 0.40 |
| $\Sigma_{a1}$ ($\text{cm}^{-1}$) | 0.00909 | **0.00925** | 0.00941 | 0.0100 |
| $\Sigma_{a2}$ ($\text{cm}^{-1}$) | 0.07874 | **0.08572** | 0.09270 | 0.0850 |
| $\Sigma_{1\to 2}$ ($\text{cm}^{-1}$) | 0.02113 | **0.02113** | 0.02113 | 0.0200 |
| $\Sigma_{R1}$ ($\text{cm}^{-1}$) | 0.03022 | **0.03038** | 0.03054 | 0.0300 |
| $\nu\Sigma_{f1}$ ($\text{cm}^{-1}$) | 0.00689 | **0.00689** | 0.00689 | — |
| $\nu\Sigma_{f2}$ ($\text{cm}^{-1}$) | 0.13147 | **0.13147** | 0.13147 | 0.1350 |
| **$k_\infty$** | **1.3955** | **1.2936** | **1.2070** | $\sim 1.20\text{--}1.32$ |

### End-to-End Emergent Safety Feedback Coefficients

Without tuning any macroscopic reactivity formula, simply varying the microscopic physics inputs inside `condense_pwr_lattice_2g` automatically produces the exact operational feedback coefficients of a pressurized water reactor:
- **Fuel Doppler Coefficient ($\alpha_D$):** Heating the fuel from $600\text{ K} \to 1200\text{ K}$ broadens the Voigt $^{238}\text{U}$ resonances, raising $\Sigma_{a1}$ and yielding **$\alpha_D = -1.65\text{ pcm/K}$** (strictly negative, inherent prompt stability).
- **Differential Boron Worth ($\partial\rho/\partial C_B$):** Increasing soluble boric acid from $600 \to 1200\text{ ppm}$ increases thermal $1/v$ capture in $^{10}\text{B}$, yielding **$-9.24\text{ pcm/ppm}$** (textbook PWR range: $-8$ to $-10\text{ pcm/ppm}$).

![Complete dataflow from microscopic ENDF models into reactor physics pillars](../assets/figures/06-endf-pipeline-architecture.svg)
