# Chapter 06 — Fission Physics, Watt Prompt Spectrum, Bimodal Yields & Delayed Neutrons

> **Primary References:** N. Bohr & J. A. Wheeler, *Phys. Rev.* **56**, 426 (1939); G. R. Keepin, *Physics of Nuclear Kinetics* (Addison-Wesley, 1965); ENDF/B-VIII.0 (Brown et al., *Nucl. Data Sheets* **148**, 2018); K. S. Krane, Ch. 13; Xiting Lu (卢希庭), Ch. 9.  
> **Code Verification:** [`nucdata/fission.py`](../nucdata/fission.py) (`WATT_LIBRARY`, `watt_spectrum`, `fission_mass_yield`, `DELAYED_NEUTRON_LIBRARY`)

---

## 6.1 Bohr–Wheeler Liquid-Drop Fission Barrier & Fissility Parameter

Consider a uniformly charged spherical liquid-drop nucleus deformed by an axially symmetric quadrupole perturbation $R(\theta) = R_0\bigl[1 + \alpha_2 P_2(\cos\theta) - \frac{1}{5}\alpha_2^2\bigr]$ at constant volume. Surface area *increases* (resisting deformation), whereas electrostatic Coulomb repulsion *decreases* (favoring fission):

$$\Delta E(\alpha_2) = \Delta E_s + \Delta E_c = \left(\frac{2}{5} a_s A^{2/3} - \frac{1}{5} a_c \frac{Z^2}{A^{1/3}}\right)\alpha_2^2 + \mathcal{O}(\alpha_2^3)$$

The spherical nucleus loses stability against infinitesimal deformation when $\Delta E(\alpha_2) < 0$, defining the critical ratio $(Z^2/A)_{\text{crit}} = \frac{2 a_s}{a_c} \approx 49.44$ and the dimensionless **Bohr–Wheeler fissility parameter**:

$$x \equiv \frac{Z^2 / A}{(Z^2 / A)_{\text{crit}}}$$

- For $^{56}\text{Fe}$ ($x = 0.244$) and $^{208}\text{Pb}$ ($x = 0.654$), the fission barrier is tens of MeV.
- For $^{236}\text{U}^*$ ($x = 0.725$) and $^{240}\text{Pu}^*$ ($x = 0.745$), the saddle-point barrier drops to $E_f \approx 5.5\text{--}6.0\text{ MeV}$—easily surpassed by thermal neutron binding energy $S_n \approx 6.54\text{ MeV}$!
- Including Strutinsky shell corrections creates the famous **double-humped fission barrier** of actinides, responsible for spontaneously fissioning shape isomers and sub-threshold fission resonances.

---

## 6.2 Prompt Fission Energy Partition & the Normalized Watt Spectrum $\chi(E)$

A single thermal fission of $^{235}\text{U}$ releases $\sim 202.5\text{ MeV}$ of recoverable thermal energy (plus $\sim 8.8\text{ MeV}$ carried off by escaping antineutrinos):

| Energy Channel | Prompt / Delayed | Energy per $^{235}\text{U}$ Fission (MeV) | Spatial Deposition Scale |
| :--- | :---: | :---: | :--- |
| Fission fragment kinetic energy | Prompt | $169.1$ | $\sim 10\text{ }\mu\text{m}$ inside $\text{UO}_2$ fuel |
| Prompt fission neutrons ($\bar{\nu} = 2.437$) | Prompt | $4.8$ | Slowed down over $\sim 5\text{ cm}$ in $\text{H}_2\text{O}$ |
| Prompt fission $\gamma$-rays | Prompt | $7.0$ | Fuel, cladding & RPV (~10 cm) |
| Delayed $\beta^-$ kinetic energy | Delayed | $6.5$ | Local inside $\text{UO}_2$ fuel (decay heat) |
| Delayed $\gamma$-rays | Delayed | $6.3$ | Fuel & structures (decay heat) |
| Radiative capture $\gamma$ (in non-fuel) | Prompt | $8.8$ | Core-wide heating |
| **Total Recoverable Thermal Energy** | — | **$\approx 202.5$** | ($\sim 3.1 \times 10^{10}\text{ fissions/s per Watt}$) |

Because prompt neutrons evaporate isotropically with a Maxwellian temperature $T_{\text{evap}}$ in the moving frame of accelerated fission fragments (kinetic energy per nucleon $E_f$), transforming to the laboratory frame produces the exact **Watt prompt fission spectrum**:

$$\chi(E) = C\,e^{-a E}\,\sinh\!\bigl(\sqrt{b E}\bigr), \qquad C = 2\sqrt{\frac{a^3}{\pi b}}\,\exp\!\left(-\frac{b}{4a}\right)$$

Exact integration over $E \in [0, \infty)$ yields closed-form analytical normalization and moments implemented in `nucdata.fission.WattSpectrumParams`:

$$\int_0^\infty \chi(E)\,dE = 1, \qquad \bar{E} = \frac{3}{2a} + \frac{b}{4a^2}, \qquad \operatorname{Var}(E) = \frac{3}{2a^2} + \frac{b}{2a^3}$$

### ENDF/B-VIII.0 Watt Spectrum Parameters (`nucdata.fission.WATT_LIBRARY`)

| Fissioning Nuclide | $a$ ($\text{MeV}^{-1}$) | $b$ ($\text{MeV}^{-1}$) | $\bar{\nu}$ | Most Probable $E_p$ (MeV) | Mean $\bar{E}$ (MeV) | Tail $E > 10.25\text{ MeV}$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| $^{235}\text{U}(n_{\text{th}}, f)$ | 1.012 | 2.249 | 2.437 | 0.743 | **2.031** | $0.107\%$ |
| $^{239}\text{Pu}(n_{\text{th}}, f)$ | 1.036 | 2.889 | 2.883 | 0.812 | **2.121** | $0.126\%$ |
| $^{233}\text{U}(n_{\text{th}}, f)$ | 1.023 | 2.573 | 2.495 | 0.778 | **2.081** | $0.118\%$ |
| $^{252}\text{Cf}$ (SF) | 1.025 | 2.926 | 3.768 | 0.831 | **2.160** | $0.143\%$ |

![Watt prompt fission neutron spectrum and bimodal mass yield distribution](../assets/figures/04-watt-spectrum-and-yields.svg)

---

## 6.3 Asymmetric Bimodal Mass Yield $Y(A)$ & Shell Pinning

A pure liquid drop predicts **symmetric fission** ($A_L = A_H \approx 117$). Yet thermal fission of actinides is dramatically **asymmetric**—symmetric yields sit in a deep valley ($\sim 0.01\%$), more than $600\times$ lower than the dual peaks ($\sim 6.5\text{--}6.9\%$) near $A_L \approx 95$ and $A_H \approx 139$, normalized strictly to $\sum_A Y(A) = 2.00$ ($200\%$, two fragments per fission).

The decisive experimental proof of **shell-closure pinning** appears when comparing $^{235}\text{U}(n_{\text{th}}, f)$ ($A_{\text{CN}} = 236$) with $^{239}\text{Pu}(n_{\text{th}}, f)$ ($A_{\text{CN}} = 240$):
- The **heavy peak remains locked** near $A_H \approx 138\text{--}139$ because scission favors the extra $+12.0\text{ MeV}$ binding energy of doubly-magic $^{132}\text{Sn}$ ($Z=50, N=82$) plus a few valence nucleons.
- Consequently, all $+4$ extra nucleons of $^{240}\text{Pu}^*$ shift entirely into the **light peak**, moving $A_L$ from $\sim 95.5$ ($^{235}\text{U}$) up to $\sim 100.0$ ($^{239}\text{Pu}$)!

Key high-yield fission products shape reactor operation and safety: $^{135}\text{Xe}$ ($Y \approx 6.5\%$, $\sigma_a = 2.65\text{ Mb}$, transient xenon oscillations), $^{149}\text{Sm}$ ($Y \approx 1.08\%$, $\sigma_a = 40{,}140\text{ b}$, permanent reactivity penalty), $^{90}\text{Sr}$ & $^{137}\text{Cs}$ (30-year decay heat & radiological inventory), and $^{99}\text{Tc}$ (long-term repository radiotoxicity).

---

## 6.4 Delayed Neutrons: $^{235}\text{U}$ vs. $^{239}\text{Pu}$ Controllability

Roughly $0.2\text{--}1.5\%$ of fission neutrons are emitted *seconds to minutes* after scission when a neutron-rich fission fragment undergoes $\beta^-$ decay to an excited daughter state lying above the daughter's neutron separation energy $S_n$ (e.g., $^{87}\text{Br} \xrightarrow{\beta^-\;55.6\text{ s}} {^{87}\text{Kr}}^* \to {^{86}\text{Kr}} + n$, where $^{86}\text{Kr}$ has magic $N=50$!).

Although tiny in fraction, delayed neutrons stretch the effective neutron generation time from prompt $\Lambda \approx 2 \times 10^{-5}\text{ s}$ up to $\Lambda + \sum_i \frac{\beta_i}{\lambda_i} \approx 0.085\text{ s}$—an amplification of **$\sim 4{,}000\times$** that makes mechanical control of nuclear reactors physically possible!

Comparing canonical **Keepin / ENDF/B-VIII.0 6-group delayed neutron libraries** in `nucdata.fission.DELAYED_NEUTRON_LIBRARY`:

| Nuclide | Spectrum | Total $\beta$ | $\beta$ (pcm) | $\bar{\nu}_d$ | Mean Precursor Lifetime $\bar{\tau}_d$ (s) | Reactor Kinetics Implication |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **$^{235}\text{U}$** | Thermal | **0.00650** | 650 | 0.0158 | 13.05 | Wide prompt-critical margin ($1\$ = 650\text{ pcm}$) |
| **$^{239}\text{Pu}$** | Thermal | **0.00210** | 210 | 0.0061 | 15.38 | **$3.1\times$ smaller margin**; narrows $\beta_{\text{eff}}$ at end of PWR cycle & in MOX cores |
| **$^{233}\text{U}$** | Thermal | **0.00266** | 266 | 0.0066 | 18.42 | Thorium-cycle kinetics requires tighter reactivity limits |
| **$^{238}\text{U}$** | Fast | **0.01480** | 1480 | 0.0412 | 7.68 | Fast-fission bonus boosts effective $\beta_{\text{eff}}$ in LWRs |
