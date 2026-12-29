# Chapter 04 — Nuclear Reaction Kinematics, Cross Sections & Compound-Nucleus Theory

> **Primary References:** K. S. Krane, *Introductory Nuclear Physics*, Ch. 11–12; Xiting Lu (卢希庭), *Nuclear Physics* (《原子核物理》, Ch. 8); J. J. Duderstadt & L. J. Hamilton, *Nuclear Reactor Analysis*, Ch. 2.  
> **Code Verification:** [`nucdata/masses.py`](../nucdata/masses.py) (`reaction_q_value`, `threshold_energy_mev`, `canonical_reactions_summary`)

---

## 4.1 Reaction $Q$-Values & Exact Relativistic Thresholds

Consider a binary nuclear reaction $a + X \to b + Y$ (short-hand $X(a, b)Y$) in which a projectile $a$ of laboratory kinetic energy $T_a$ strikes a stationary target $X$. Conserving baryon number $A$, charge $Z$, and total relativistic four-momentum defines the reaction **$Q$-value**:

$$Q = \bigl(m_a + m_X - m_b - m_Y\bigr)c^2 = \Delta_a + \Delta_X - \Delta_b - \Delta_Y = T_b + T_Y - T_a$$

- **Exoergic reactions ($Q > 0$):** Proceed down to zero incident kinetic energy ($E_{\text{th}} = 0$), provided no Coulomb barrier inhibits charged projectiles. Thermal neutrons ($q = 0$) face no Coulomb barrier and react freely even at meV energies.
- **Endoergic reactions ($Q < 0$):** Because center-of-mass momentum cannot vanish in the laboratory frame, the incident projectile must supply *more* kinetic energy than $|Q|$. Equating the invariant Mandelstam variable $s = (p_a + p_X)^2 / c^2$ in the laboratory frame to the threshold rest-mass square $(m_b + m_Y)^2 c^2$:

$$(m_a c^2 + m_X c^2 + T_a)^2 - (T_a^2 + 2 m_a c^2 T_a) = (m_b c^2 + m_Y c^2)^2$$

Solving explicitly for $T_a = E_{\text{th}}$ yields the **exact relativistic threshold energy** implemented in `nucdata.masses.threshold_energy_mev`:

$$E_{\text{th}}^{\text{rel}} = -Q\,\frac{m_a + m_X + m_b + m_Y}{2 m_X} \xrightarrow{|Q| \ll m c^2} E_{\text{th}}^{\text{nonrel}} = -Q\,\frac{m_a + m_X}{m_X}$$

### Verified Canonical Reactor & Fusion Reactions (`nucdata.masses`)

| Reaction | Physical Role | $Q$ (MeV) | $E_{\text{th}}^{\text{rel}}$ (MeV) |
| :--- | :--- | :---: | :---: |
| $^{2}\text{H} + {^{3}\text{H}} \to {^{4}\text{He}} + n$ | D–T fusion energy source | **+17.589** | 0.000 |
| $^{10}\text{B}(n, \alpha)^{7}\text{Li}$ | PWR soluble boron & $\text{B}_4\text{C}$ absorber | **+2.790** | 0.000 |
| $^{6}\text{Li}(n, \alpha)^{3}\text{H}$ | Fusion blanket tritium breeding | **+4.783** | 0.000 |
| $^{16}\text{O}(n, p)^{16}\text{N}$ | PWR coolant activation ($6.13\text{ MeV}\;\gamma$) | **−9.638** | **10.249** |
| $^{235}\text{U}(n, \gamma)^{236}\text{U}$ | Compound excitation ($S_n > E_f$) | **+6.545** | 0.000 |
| $^{238}\text{U}(n, \gamma)^{239}\text{U}$ | Compound excitation ($S_n < E_f$) | **+4.806** | 0.000 |
| $^{235}\text{U} + n \to {^{141}\text{Ba}} + {^{92}\text{Kr}} + 3n$ | Prompt fission energy release | **+173.278** | 0.000 |
| $^{235}\text{U} + n \to {^{141}\text{Pr}} + {^{92}\text{Zr}} + 3n$ | Total fission + $7\beta^-$ decay chain | **+199.253** | 0.000 |

Notice the vital engineering consequence of $^{16}\text{O}(n,p)^{16}\text{N}$: although its threshold is $E_{\text{th}} = 10.249\text{ MeV}$, roughly $0.107\%$ of $^{235}\text{U}$ prompt Watt fission neutrons exceed $10.25\text{ MeV}$, activating primary coolant water into $7.13\text{ s}$ $^{16}\text{N}$ and dictating concrete shielding thickness around PWR steam generators.

---

## 4.2 Microscopic vs. Macroscopic Cross Sections & Reaction Rates

The **microscopic cross section** $\sigma_x(E)$ for reaction channel $x \in \{s, \gamma, f, \alpha, p, \dots\}$ quantifies the effective target area presented by a single nucleus to an incident neutron beam of flux $\phi = n v$, expressed in **barns** ($1\text{ b} \equiv 10^{-24}\text{ cm}^2 = 100\text{ fm}^2$). Channels partition additively:

$$\sigma_t(E) = \sigma_s(E) + \sigma_a(E) = \bigl[\sigma_{\text{el}}(E) + \sigma_{\text{inel}}(E)\bigr] + \bigl[\sigma_\gamma(E) + \sigma_f(E) + \sigma_{(n,\alpha)}(E) + \cdots\bigr]$$

Multiplying by atom number density $N_i = \frac{\rho_i N_A}{M_i}$ (atoms/$\text{cm}^3$) yields the **macroscopic cross section** $\Sigma_x = \sum_i N_i \sigma_{x,i}$ ($\text{cm}^{-1}$), which equals the probability of reaction $x$ per unit neutron path length. The volumetric reaction rate density is:

$$R_x = \int_0^\infty \Sigma_x(E)\,\phi(E)\,dE \quad [\text{reactions}\cdot\text{cm}^{-3}\cdot\text{s}^{-1}]$$

and the **mean free path** is $\lambda_t = 1 / \Sigma_t$.

---

## 4.3 Partial-Wave Scattering Theory & the Low-Energy $1/v$ Law

Expanding an incident neutron plane wave $e^{ikz}$ in Legendre polynomials $P_\ell(\cos\theta)$ decomposes scattering into orbital angular momentum **partial waves** $\ell = 0$ ($s$-wave), $\ell = 1$ ($p$-wave), $\ell = 2$ ($d$-wave). The centrifugal barrier $V_{\text{cf}}(r) = \frac{\ell(\ell+1)\hbar^2}{2\mu r^2}$ suppresses $\ell \ge 1$ reactions whenever $kR \ll 1$:

$$kR = \frac{\sqrt{2\mu E}}{\hbar}R \approx 2.197 \times 10^{-4}\,\sqrt{E\,[\text{eV}]}\,R\,[\text{fm}]$$

For a heavy actinide ($R \approx 9.5\text{ fm}$) at $E = 6.674\text{ eV}$, $kR \approx 5.4 \times 10^{-3} \ll 1$, proving that all low-energy thermal and resolved resonances below $\sim 1\text{ keV}$ are overwhelmingly **$s$-wave ($\ell = 0$)** and isotropic in the center-of-mass frame!

In terms of the complex scattering matrix element $\eta_\ell = e^{2i\delta_\ell}$ ($|\eta_\ell| \le 1$ by unitarity), the partial-wave elastic and reaction cross sections are:

$$\sigma_{\text{el},\ell} = \pi\lambdabar^2(2\ell+1)|1 - \eta_\ell|^2, \qquad \sigma_{r,\ell} = \pi\lambdabar^2(2\ell+1)\bigl(1 - |\eta_\ell|^2\bigr)$$

where $\lambdabar = 1/k = \hbar/\sqrt{2\mu E}$ is the center-of-mass reduced neutron wavelength.

### Rigorous Proof of the Thermal $1/v$ Absorption Law

For $s$-wave absorption far from resonance, the transmission probability into the nuclear interior scales linearly with the wavenumber ratio $k / K_{\text{in}}$ (where $K_{\text{in}} \approx 1\text{ fm}^{-1}$ is the interior neutron wavenumber inside the $\sim 40\text{ MeV}$ potential well):

$$1 - |\eta_0|^2 \approx \frac{4 k K_{\text{in}}}{(k + K_{\text{in}})^2} \approx \frac{4 k}{K_{\text{in}}} \propto v$$

Substituting into $\sigma_{r,0} = \pi \lambdabar^2 (1 - |\eta_0|^2) = \frac{\pi}{k^2}(1 - |\eta_0|^2)$ gives:

$$\sigma_a(E) \propto \frac{1}{k^2}\cdot k = \frac{1}{k} \propto \frac{1}{v} \propto \frac{1}{\sqrt{E}}$$

Consequently, the absorption reaction rate $R_a = N \sigma_a(v)\,n v = N \sigma_a(v_0) v_0 n$ for a pure $1/v$ absorber ($^{10}\text{B}$, $^{1}\text{H}$, $^{6}\text{Li}$) depends solely on **neutron number density** $n$, independent of the thermal spectrum shape—the foundational principle of Westcott $g$-factors and $1/v$ neutron flux detectors.

---

## 4.4 Niels Bohr's Compound-Nucleus Hypothesis

For slow neutrons ($E \lesssim 1\text{ MeV}$), the incident neutron shares its kinetic energy plus binding energy $S_n \approx 5\text{--}8\text{ MeV}$ rapidly among many target nucleons via successive collisions, forming an equilibrated **compound nucleus** $C^*$ of lifetime $\tau_C = \hbar / \Gamma \sim 10^{-15}\text{--}10^{-14}\text{ s}$ (millions of times longer than the direct nuclear transit time $2R/v \sim 10^{-21}\text{ s}$). Because $C^*$ loses all memory of its entrance channel (aside from conserved $E, J, \pi$), the cross section factorizes cleanly:

$$\sigma(a \to b) = \sigma_{\text{CN}}(a)\,\frac{\Gamma_b}{\Gamma}, \qquad \Gamma = \sum_c \Gamma_c = \Gamma_n + \Gamma_\gamma + \Gamma_f + \cdots$$

When the excitation energy $E^* = S_n + \frac{A}{A+1} E_{\text{lab}}$ coincides with a discrete quasi-bound level $E_0$ of $C^*$, $\sigma_{\text{CN}}(a)$ spikes by 3–4 orders of magnitude—producing the sharp **Breit–Wigner nuclear resonances** analyzed in Chapter 05.
