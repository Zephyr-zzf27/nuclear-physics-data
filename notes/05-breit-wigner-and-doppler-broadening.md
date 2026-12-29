# Chapter 05 — Single-Level Breit–Wigner Resonances, Exact Voigt Doppler Broadening & Negative Fuel Feedback

> **Primary References:** ENDF/B-VIII.0 (Brown et al., *Nuclear Data Sheets* **148**, 1–142, 2018); J. J. Duderstadt & L. J. Hamilton, *Nuclear Reactor Analysis*, Ch. 8; W. M. Stacey, *Nuclear Reactor Physics*, Ch. 18; Xiting Lu (卢希庭), *Nuclear Physics* (《原子核物理》, Ch. 8).  
> **Code Verification:** [`nucdata/resonances.py`](../nucdata/resonances.py) (`slbw_cross_sections`, `voigt_psi_chi`, `effective_resonance_integral_b`)

---

## 5.1 Single-Level Breit–Wigner (SLBW) Cross Sections at $T = 0\text{ K}$

Near an isolated $s$-wave compound-nucleus resonance at energy $E_0$ with total natural width $\Gamma = \Gamma_n + \Gamma_\gamma + \Gamma_f$ and statistical spin factor $g_J = \frac{2J+1}{2(2I+1)}$, R-matrix scattering theory yields the **0 K Single-Level Breit–Wigner (SLBW)** radiative capture and elastic scattering cross sections:

$$\sigma_\gamma(E, 0) = \sigma_{\gamma 0}\,\sqrt{\frac{E_0}{E}}\,\frac{1}{1 + x^2}, \qquad x \equiv \frac{2(E - E_0)}{\Gamma}$$

$$\sigma_s(E, 0) = \sigma_0\,\frac{\Gamma_n}{\Gamma}\,\frac{1}{1 + x^2} + \sigma_0\,\frac{2 R'}{\lambdabar_0}\,\frac{x}{1 + x^2} + 4\pi R'^2$$

where the peak total resonance amplitude is:

$$\sigma_0 = 4\pi \lambdabar_0^2\,g_J\,\frac{\Gamma_n}{\Gamma}, \qquad \sigma_{\gamma 0} = \sigma_0\,\frac{\Gamma_\gamma}{\Gamma}, \qquad \lambdabar_0^2 = \frac{\hbar^2}{2 m_n E_0}\left(\frac{A+1}{A}\right)^2$$

The three terms in $\sigma_s(E, 0)$ represent: (1) pure compound-elastic resonance scattering ($\propto \frac{1}{1+x^2}$), (2) **quantum interference** between resonant and hard-sphere potential scattering ($\propto \frac{x}{1+x^2}$, destructive for $E < E_0$ and constructive for $E > E_0$, producing the characteristic dip below $\sigma_p = 4\pi R'^2$ on the low-energy wing), and (3) hard-sphere potential scattering $\sigma_p = 4\pi R'^2$.

For the dominant **ENDF/B-VIII.0 $^{238}\text{U}$ first resonance** ($E_0 = 6.674\text{ eV}$, $I^\pi = 0^+ \Rightarrow g_J = 1.0$, $\Gamma_n = 1.493\text{ meV}$, $\Gamma_\gamma = 23.0\text{ meV}$, $\Gamma = 24.493\text{ meV}$, $R' = 9.48\text{ fm}$, $A_{\text{wr}} = 236.0058$), `nucdata.resonances` gives:
- $\sigma_0 = 23{,}984.4\text{ b}$, $\sigma_{\gamma 0} = 22{,}522.5\text{ b}$, and $\sigma_p = 11.29\text{ b}$.
- Exact theoretical capture area: $\int_{-\infty}^{\infty} \sigma_\gamma(E, 0)\,dE = \frac{\pi}{2}\,\sigma_{\gamma 0}\Gamma = 866.52\text{ b}\cdot\text{eV}$.

---

## 5.2 Exact Thermal Doppler Broadening via the Complex Faddeeva Function

Inside an operating PWR $\text{UO}_2$ fuel pellet ($T_f \approx 600\text{--}1800\text{ K}$), target $^{238}\text{U}$ nuclei execute thermal vibrational motion modeled by a Maxwell–Boltzmann free-gas velocity distribution (effective temperature $T_{\text{eff}} \approx T_f$ for $T_f \gg \Theta_{\text{Debye}}$). Because reaction rates depend on the relative velocity $|\mathbf{v} - \mathbf{V}|$, the effective cross section $\sigma_x(E, T)$ is obtained by convolving the 0 K Lorentzian with a Gaussian kernel of **Doppler width**:

$$\Delta(T) = \sqrt{\frac{4 E_0 k_B T}{A_{\text{wr}}}}, \qquad \xi \equiv \frac{\Gamma}{\Delta(T)}$$

Notice how rapidly $\Delta(T)$ dominates the natural width $\Gamma = 24.49\text{ meV}$ of the $6.674\text{ eV}$ $^{238}\text{U}$ resonance: even at room temperature ($300\text{ K}$), $\Delta = 54.08\text{ meV} > 2\Gamma$ ($\xi = 0.453$), and at $1200\text{ K}$, $\Delta = 108.15\text{ meV}$ ($\xi = 0.226$)!

Substituting the Gaussian convolution yields the **Doppler-broadened Voigt resonance functions** $\psi(\xi, x)$ and $\chi(\xi, x)$:

$$\psi(\xi, x) = \frac{\xi}{2\sqrt{\pi}}\int_{-\infty}^{\infty} \frac{\exp\!\bigl[-\frac{1}{4}\xi^2(x - y)^2\bigr]}{1 + y^2}\,dy, \qquad \chi(\xi, x) = \frac{\xi}{2\sqrt{\pi}}\int_{-\infty}^{\infty} \frac{y\,\exp\!\bigl[-\frac{1}{4}\xi^2(x - y)^2\bigr]}{1 + y^2}\,dy$$

Rather than evaluating these improper integrals numerically on each call, `nucdata.resonances.voigt_psi_chi` evaluates them to **15-digit machine precision** via the complex **Faddeeva function** $w(z) = e^{-z^2}\operatorname{erfc}(-iz)$ (`scipy.special.wofz`):

$$z = \frac{\xi}{2}(x + i) \quad\Longrightarrow\quad \psi(\xi, x) = \frac{\sqrt{\pi}\,\xi}{2}\,\operatorname{Re}\bigl[w(z)\bigr], \qquad \chi(\xi, x) = \frac{\sqrt{\pi}\,\xi}{2}\,\operatorname{Im}\bigl[w(z)\bigr]$$

In the $T \to 0\text{ K}$ limit ($\xi \to \infty$), asymptotic expansion $w(z) \sim \frac{i}{\sqrt{\pi} z}$ recovers $\psi \to \frac{1}{1+x^2}$ and $\chi \to \frac{x}{1+x^2}$ identically.

![U-238 6.674 eV exact Voigt Doppler broadening, area conservation, and I_eff vs sqrt(T)](../assets/figures/03-u238-doppler-broadening.svg)

---

## 5.3 Area Conservation Paradox & Self-Shielding Resolution ($\alpha_D < 0$)

Integrating the Voigt profile $\psi(\xi, x)$ over all energy reveals a profound mathematical theorem:

$$\int_{-\infty}^{\infty} \psi(\xi, x)\,dx = \pi \quad (\text{strictly independent of } \xi \text{ and } T)$$

Hence the total area under the radiative capture curve $\int \sigma_\gamma(E, T)\,dE = \frac{\pi}{2}\sigma_{\gamma 0}\Gamma$ is **strictly conserved** as fuel temperature rises! In an **infinitely dilute** medium ($\phi(E) \propto 1/E$ unperturbed across the resonance), raising $T$ would produce **zero** change in total capture rate ($I_\infty = 129.8\text{ b}$ invariant with $T$).

Why, then, does Doppler broadening deliver the single most critical **prompt inherent negative reactivity safety feedback** ($\alpha_D < 0$) in every commercial PWR?

Because a real $\text{UO}_2$ fuel pellet is **strongly self-shielded**! At the $6.674\text{ eV}$ resonance peak ($\sigma_t \sim 5{,}000\text{--}22{,}000\text{ b}$), the neutron mean free path inside the fuel pin drops to $\sim 5\text{ }\mu\text{m}$, causing a massive **energy self-shielding flux depression** inside the Narrow Resonance Approximation (NRA):

$$\phi_{\text{NRA}}(E) \propto \frac{1}{E}\,\frac{\sigma_b}{\sigma_t(E, T) + \sigma_b}$$

where $\sigma_b = \frac{\Sigma_p + \Sigma_e}{N_{238}} \approx 50\text{--}60\text{ b}$ is the **Bondarenko background dilution cross section** per $^{238}\text{U}$ atom. Substituting $\phi_{\text{NRA}}(E)$ defines the **effective resonance integral**:

$$I_{\text{eff}}(T, \sigma_b) = \int \sigma_\gamma(E, T)\,\frac{\sigma_b}{\sigma_t(E, T) + \sigma_b}\,\frac{dE}{E}$$

Because the function $g(\sigma) = \frac{\sigma\,\sigma_b}{\sigma + \sigma_b}$ is **strictly concave** in $\sigma$ ($g''(\sigma) < 0$), flattening a sharp peak into broader wings while preserving total area $\int \sigma\,dE = \text{const}$ **strictly increases** $\int g(\sigma)\,dE$ by **Jensen's inequality**! Physically, neutrons lost from the already-black saturated center are transferred into the less-shielded wings where flux is abundant, causing **net $^{238}\text{U}$ parasitic capture to increase** and resonance escape probability $p(T) = \exp\!\bigl(-\frac{N_{238}}{\xi\Sigma_s} I_{\text{eff}}(T)\bigr)$ to drop instantaneously with fuel temperature.

### Verified Numerical Sweep for $^{238}\text{U}$ $6.674\text{ eV}$ (`nucdata.resonances`, $\sigma_b = 50\text{ b}$)

| Fuel Temp $T_f$ (K) | $\Delta(T)$ (eV) | Peak $\sigma_\gamma(E_0, T)$ (b) | Capture Area $\int \sigma_\gamma dE$ ($\text{b}\cdot\text{eV}$) | $I_{\text{eff}}(T, 50\text{ b})$ (b) | $I_\infty(T)$ (b) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.0 | 0.00000 | 22,522.5 | 865.08 | 5.3489 | 129.788 |
| 300.0 | 0.05408 | 7,125.4 | 865.09 | 5.5189 | 129.796 |
| 600.0 | 0.07648 | 5,383.6 | 865.10 | 5.6869 | 129.804 |
| 900.0 | 0.09366 | 4,530.6 | 865.11 | 5.8500 | 129.812 |
| 1200.0 | 0.10815 | 3,996.1 | 865.12 | 6.0075 | 129.820 |
| 1500.0 | 0.12092 | 3,619.5 | 865.13 | 6.1593 | 129.828 |
| 1800.0 | 0.13246 | 3,335.2 | 865.15 | 6.3058 | 129.836 |

Across $300\text{ K} \to 1800\text{ K}$, peak capture falls by $53\%$, total area remains constant to **$< 0.01\%$**, infinite-dilution $I_\infty$ stays constant at $129.8\text{ b}$, and self-shielded $I_{\text{eff}}(T)$ rises monotonically by **$+14.3\%$** with linear correlation $R > 0.999$ against $\sqrt{T_f}$—reproducing the empirical **Hellstrand correlation** $I_{\text{eff}}(T) = I_0\bigl[1 + \beta_H(\sqrt{T} - \sqrt{T_0})\bigr]$ from pure quantum mechanics and statistical physics!
