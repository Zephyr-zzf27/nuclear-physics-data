# Chapter 07 — Evaluated Nuclear Data Files (ENDF/B-VIII.0) & NJOY Processing Pipeline

> **Primary References:** D. A. Brown et al., *ENDF/B-VIII.0: The 8th Major Release of the Nuclear Reaction Data Library*, Nuclear Data Sheets **148**, 1–142 (2018); R. E. MacFarlane & A. C. Kahler, *Methods for Processing ENDF/B-VII with NJOY*, Nucl. Data Sheets **111**, 2739 (2010); A. Hébert, *Applied Reactor Physics*, Ch. 2.  
> **Code Verification:** [`nucdata/__init__.py`](../nucdata/__init__.py) · Pipeline diagram in `assets/figures/06-endf-pipeline-architecture.svg`

---

## 7.1 From Raw Experiments to Evaluated Nuclear Data Libraries

Raw nuclear physics experiments—time-of-flight (TOF) transmission at GELINA/n_TOF, Penning-trap mass measurements, and integral criticality benchmarks (ICSBEP)—produce noisy, fragmented datasets covering narrow energy windows. An **evaluated nuclear data library** (ENDF/B-VIII.0 in the United States, JEFF-3.3 in Europe, JENDL-5 in Japan, CENDL-3.2 in China) fuses experimental measurements with theoretical optical-model, R-matrix, and Hauser–Feshbach calculations into a single complete, physically self-consistent file per nuclide (`MAT`).

### Hierarchical Structure of the ENDF-6 Format (`MAT / MF / MT`)

Every record in an ENDF-6 tape is indexed by three integers:
- **`MAT` (Material number):** Identifies the nuclide (e.g., `9228` = $^{235}\text{U}$, `9237` = $^{238}\text{U}$, `125` = $^{1}\text{H}$, `825` = $^{16}\text{O}$).
- **`MF` (File number):** Identifies the *type* of physical data stored.
- **`MT` (Section number):** Identifies the *specific reaction channel* (e.g., `MT=1` total, `MT=2` elastic scattering, `MT=18` fission, `MT=102` radiative capture $(n,\gamma)$, `MT=103` $(n,p)$, `MT=107` $(n,\alpha)$).

| File (`MF`) | Data Stored | Physical Content & Corresponding `nucdata` Module |
| :---: | :--- | :--- |
| **MF = 1** | General info, $\bar{\nu}(E)$, delayed $\beta_i, \lambda_i$ | Prompt/delayed fission neutron yields (`nucdata.fission`) |
| **MF = 2** | Resonance parameters (`LRF = 1, 2, 3, 7`) | SLBW, MLBW, Reich–Moore & R-Matrix Limited widths (`nucdata.resonances`) |
| **MF = 3** | Pointwise 0 K background cross sections | Tabulated $(E, \sigma(E))$ with ENDF interpolation laws (`INT = 1..5`) |
| **MF = 4 / 6** | Angular & correlated energy–angle distributions | Legendre moments $P_\ell(\mu)$ governing transport $\bar{\mu}_0$ |
| **MF = 5** | Secondary neutron energy distributions | Prompt Watt spectrum $\chi(E)$ (`LF = 11`, `nucdata.fission`) |
| **MF = 7** | Thermal neutron scattering law $S(\alpha, \beta)$ | Bound-hydrogen vibrational/rotational scattering in $\text{H}_2\text{O}$ |
| **MF = 8** | Radioactive decay & fission product yields | Independent/cumulative $Y(A)$ & half-lives (`nucdata.masses`, `fission`) |

---

## 7.2 Why Raw ENDF Files Cannot Be Used Directly in Reactor Solvers

A core simulator (2-group diffusion or Monte Carlo transport) **cannot** directly consume raw ENDF-6 files for four physical and numerical reasons:

1. **Parametric Resonances:** `MF=2` stores compact resonance widths $(E_0, \Gamma_n, \Gamma_\gamma, \Gamma_f)$, not pointwise cross-section curves.
2. **Zero-Kelvin Reference:** `MF=2` and `MF=3` correspond to stationary nuclei at $T = 0\text{ K}$, whereas PWR fuel operates at $T_f \in [600, 1800]\text{ K}$.
3. **Unresolved Resonance Statistical Region:** Above $\sim 20\text{ keV}$ in $^{238}\text{U}$, experimental resolution blurs individual resonances together; self-shielding requires **probability tables** (Monte Carlo) or statistical Bondarenko factors (deterministic).
4. **Molecular Binding ($S(\alpha,\beta)$):** Below $\sim 4\text{ eV}$, hydrogen atoms are chemically bound inside $\text{H}_2\text{O}$ molecules, raising effective scattering from the $20.4\text{ b}$ free-proton plateau to $\sim 44\text{ b}$ at thermal energies and enabling thermal upscattering.

![Microscopic ENDF/AME2020 to Macroscopic Reactor Physics Dataflow](../assets/figures/06-endf-pipeline-architecture.svg)

---

## 7.3 The Canonical NJOY Processing Chain & Its `nucdata` Counterpart

In industrial nuclear engineering, **NJOY** (Los Alamos National Laboratory) or **FRENDY / NECP-Atlas** converts raw ENDF-6 tapes into ACE continuous-energy Monte Carlo libraries and MATXS/WIMS multigroup deterministic libraries through six sequential modules:

| Processing Stage | NJOY Module | Mathematical Operation | Implemented in `nucdata` |
| :---: | :--- | :--- | :--- |
| 1. Linearize & Reconstruct | **`RECONR`** | Reconstruct 0 K pointwise $\sigma(E, 0)$ from `MF=2` + `MF=3` onto an adaptive union energy grid to fractional tolerance $\varepsilon \sim 0.1\%$ | `slbw_cross_sections(..., T_k=0.0)` + `build_resonance_grid()` |
| 2. Doppler Broadening | **`BROADR`** | Exact Cullen–Weisbin kernel broadening (or exact Faddeeva Voigt convolution for isolated SLBW) from $0\text{ K} \to T_f$ | `voigt_psi_chi()` via `scipy.special.wofz` |
| 3. Unresolved Tables | **`UNRESR` / `PURR`** | Generate Bondarenko self-shielded unresolved cross sections and ladder probability tables for $E > E_{\text{RRR}}$ | `microscopic_u238_xs()` unresolved Doppler continuum |
| 4. Thermal Scattering | **`THERMR`** | Compute bound-moderator scattering kernel $\sigma_s(E \to E', \mu)$ from `MF=7` $S(\alpha, \beta)$ | Bound-$\text{H}_2\text{O}$ upshift in `microscopic_moderator_and_boron_xs()` |
| 5. Group Condensation | **`GROUPR`** | Flux-weight continuous cross sections across Bondarenko dilutions $\sigma_b$ into $G$-group matrices $\bar{\sigma}_{x,g}(T, \sigma_b)$ | `condense_two_group()` & `condense_pwr_lattice_2g()` |
| 6. Output Formatting | **`ACER` / `WIMSR`** | Format continuous ACE tables (OpenMC/MCNP) or homogenized macro-constants (diffusion solvers) | `TwoGroupCondensedConstants` $\to$ Pillars 03 & 04 |

---

## 7.4 Exact Cullen–Weisbin Kernel vs. Voigt Approximation

For arbitrary tabulated piecewise-linear 0 K cross sections $\sigma(E, 0)$, NJOY's `BROADR` evaluates the exact free-gas Doppler-broadening integral:

$$\sqrt{E}\,\sigma(E, T) = \frac{1}{\sqrt{\pi}\,\alpha}\int_0^\infty \sqrt{E'}\,\sigma(E', 0)\left[\exp\!\left(-\left(\frac{\sqrt{E} - \sqrt{E'}}{\alpha}\right)^2\right) - \exp\!\left(-\left(\frac{\sqrt{E} + \sqrt{E'}}{\alpha}\right)^2\right)\right]dE'$$

where $\alpha = \sqrt{k_B T / A_{\text{wr}}}$. For resonances with $E_0 \gg k_B T / A_{\text{wr}}$ (for $^{238}\text{U}$ at $6.674\text{ eV}$ and $1200\text{ K}$, $E_0 / \alpha^2 = 1.52 \times 10^4 \gg 1$), the second exponential vanishes to $< 10^{-100}$ and linearizing $\sqrt{E'} - \sqrt{E} \approx \frac{E' - E}{2\sqrt{E_0}}$ recovers the **exact Faddeeva/Voigt profile** $\psi(\xi, x)$ to better than $10^{-4}$ relative accuracy—validating why `nucdata.resonances` achieves NJOY-grade fidelity in pure Python/SciPy!

---

## 7.5 Traceable Handoff Across the 7-Pillar Ecosystem

By encapsulating this entire microscopic pipeline inside a tested Python package (`nucdata`), Pillar 02 guarantees **end-to-end physical traceability**:
- Every 2-group PWR constant ($D_1, D_2, \Sigma_{a1}, \Sigma_{a2}, \Sigma_{1\to 2}, \nu\Sigma_{f1}, \nu\Sigma_{f2}$) used in **Pillar 03 (`reactor-physics-atlas`)** originates from explicit ENDF/B-VIII.0 microscopic cross sections and Voigt-broadened $^{238}\text{U}$ resonances rather than opaque textbook lookup tables.
- Every prompt Watt spectrum $\chi(E)$ and delayed neutron group $(\beta_i, \lambda_i)$ used in **Pillar 04 (`neutron-montecarlo-lab`)** and **Pillar 07 (`reactor-multiphysics-control`)** is mathematically verified against AME2020 and ENDF/B-VIII.0 benchmarks.
