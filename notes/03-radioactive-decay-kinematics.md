# Chapter 03 — Radioactive Decay Kinematics, Tunneling & Bateman Chains

> **Primary References:** K. S. Krane, *Introductory Nuclear Physics*, Ch. 6, 8–10; Xiting Lu (卢希庭), *Nuclear Physics* (《原子核物理》, Ch. 4–6); H. Bateman, *Proc. Cambridge Philos. Soc.* **15**, 423 (1910).  
> **Code Verification:** [`nucdata/masses.py`](../nucdata/masses.py) (`alpha_decay_q_value`, `reaction_q_value`, `AME2020`)

---

## 3.1 Spontaneous Decay Energetics & Mass Excess Rules

A parent nuclide $(Z, A)$ can decay spontaneously into a set of final products only if the decay **$Q$-value** is strictly positive ($Q > 0$). Expressing nuclear masses via neutral atomic mass excesses $\Delta(Z, A)$ yields exact criteria for all four fundamental decay modes:

1. **Alpha ($\alpha$) Decay:** $(Z, A) \to (Z-2, A-4) + {^{4}\text{He}}$
   $$Q_\alpha = \Delta(Z, A) - \Delta(Z-2, A-4) - \Delta(^{4}\text{He}) > 0$$
2. **Negative Beta ($\beta^-$) Decay:** $(Z, A) \to (Z+1, A) + e^- + \bar{\nu}_e$
   $$Q_{\beta^-} = \Delta(Z, A) - \Delta(Z+1, A) > 0$$
   *(The emitted electron mass cancels identically with the extra atomic electron of the $(Z+1)$ neutral daughter atom.)*
3. **Positron ($\beta^+$) Decay:** $(Z, A) \to (Z-1, A) + e^+ + \nu_e$
   $$Q_{\beta^+} = \Delta(Z, A) - \Delta(Z-1, A) - 2 m_e c^2 > 0, \qquad 2 m_e c^2 = 1.022\,00\text{ MeV}$$
4. **Orbital Electron Capture (EC):** $(Z, A) + e^- \to (Z-1, A) + \nu_e$
   $$Q_{\text{EC}} = \Delta(Z, A) - \Delta(Z-1, A) - B_K > 0$$
   where $B_K$ is the $K$-shell electron binding energy (a few keV to $\sim 100\text{ keV}$).

![Nuclide chart showing alpha actinide region and beta-minus fission fragment chains](../assets/figures/02-nuclide-stability-valley.svg)

---

## 3.2 Alpha-Decay Kinematics & Gamow Quantum Tunneling

In two-body $\alpha$-decay of a stationary parent nucleus, exact conservation of momentum ($\mathbf{p}_\alpha + \mathbf{p}_D = 0$) partitions $Q_\alpha$ inversely with mass:

$$T_\alpha = Q_\alpha\,\frac{M_D}{M_D + M_\alpha} \approx Q_\alpha\,\frac{A - 4}{A}, \qquad T_D = Q_\alpha\,\frac{M_\alpha}{M_D + M_\alpha} \approx Q_\alpha\,\frac{4}{A}$$

Using `nucdata.masses.alpha_decay_q_value`, key actinide fuel-cycle $\alpha$-emitters obey:

| Parent $\to$ Daughter | $Q_\alpha$ (MeV) | $T_\alpha$ (MeV) | Daughter Recoil $T_D$ (keV) | Half-Life $T_{1/2}$ |
| :--- | :---: | :---: | :---: | :--- |
| $^{238}\text{U} \to {^{234}\text{Th}} + \alpha$ | 4.269 | 4.197 | 71.7 | $4.468 \times 10^9\text{ y}$ |
| $^{235}\text{U} \to {^{231}\text{Th}} + \alpha$ | 4.677 | 4.597 | 79.6 | $7.038 \times 10^8\text{ y}$ |
| $^{239}\text{Pu} \to {^{235}\text{U}} + \alpha$ | 5.244 | 5.157 | 87.8 | $2.411 \times 10^4\text{ y}$ |

Notice a remarkable physical fact: increasing $Q_\alpha$ by only $23\%$ (from $4.27\text{ MeV}$ in $^{238}\text{U}$ to $5.24\text{ MeV}$ in $^{239}\text{Pu}$) shrinks the half-life by **five orders of magnitude**! This extreme sensitivity arises from **WKB quantum tunneling** through the Coulomb barrier $V_C(r) = \frac{2 Z_D e^2}{4\pi\varepsilon_0 r}$ between nuclear radius $R$ and classical turning point $b = \frac{2 Z_D e^2}{4\pi\varepsilon_0 Q_\alpha} \approx 50\text{--}60\text{ fm}$:

$$\lambda_\alpha = f_{\text{hit}}\,P_{\text{tunnel}} \approx \frac{v_\alpha}{2R}\,\exp(-2G)$$

where the **Gamow factor** is:

$$2G = \frac{2}{\hbar}\int_R^b \sqrt{2\mu\bigl(V_C(r) - Q_\alpha\bigr)}\,dr = \frac{4\pi Z_D e^2}{4\pi\varepsilon_0 \hbar v_\alpha} - \frac{8}{\hbar}\sqrt{\frac{2\mu Z_D e^2 R}{4\pi\varepsilon_0}} \approx 3.975\,\frac{Z_D}{\sqrt{Q_\alpha\,[\text{MeV}]}} - 2.97\,\sqrt{Z_D R\,[\text{fm}]}$$

Taking the logarithm immediately reproduces the empirical **Geiger–Nuttall law**, $\log_{10} T_{1/2} = A(Z_D) + B(Z_D)\,Q_\alpha^{-1/2}$.

---

## 3.3 Beta Decay, Fermi Theory & Continuous Electron Spectra

Unlike discrete monoenergetic $\alpha$-lines, $\beta^-$ decay is a **three-body weak interaction** ($n \to p + e^- + \bar{\nu}_e$) mediated by the $W^-$ boson, producing a continuous electron kinetic energy spectrum from $0$ up to $Q_{\beta^-}$. By Fermi's Golden Rule, the differential decay rate is:

$$\frac{d\lambda}{dp_e} = \frac{G_F^2 |M_{fi}|^2}{2\pi^3 \hbar^7 c^3}\,F(Z_D, E_e)\,p_e^2\,(Q_{\beta^-} - T_e)^2$$

where $F(Z_D, E_e)$ is the relativistic **Fermi Coulomb distortion function** and $|M_{fi}|^2$ is the nuclear matrix element (Fermi $\Delta J = 0$, Gamow–Teller $\Delta J = 0, \pm 1$).

Integrating over momentum yields the **comparative half-life** $ft_{1/2}$:
- **Allowed transitions** ($\Delta\pi = +1$, $\Delta J = 0, 1$): $\log_{10}(ft) \approx 3.5\text{--}6.0$ (e.g., $^{135}\text{I} \to {^{135}\text{Xe}}$).
- **Forbidden transitions** ($\ell_\beta \ge 1$): suppressed by $(kR)^{2\ell_\beta}$, giving $\log_{10}(ft) > 7$ (e.g., $^{90}\text{Sr} \to {^{90}\text{Y}}$, $T_{1/2} = 28.91\text{ y}$).
- **Antineutrino energy loss:** Because $\bar{\nu}_e$ carries away roughly $\frac{2}{3} Q_{\beta^-}$ and escapes the reactor vessel without interacting, only $\sim 193\text{--}200\text{ MeV}$ of the total $\sim 210\text{ MeV}$ fission-chain release is **recoverable thermal energy** inside a PWR core.

---

## 3.4 Gamma Multipole Transitions & Internal Conversion

Daughter nuclei populated in excited states de-excite via electromagnetic multipole radiation ($E\lambda$ or $M\lambda$ of order $\lambda \ge 1$, since $0 \to 0$ single-photon transitions are forbidden by photon spin $s=1$) obeying parity selection rules:

$$\pi(E\lambda) = (-1)^\lambda, \qquad \pi(M\lambda) = (-1)^{\lambda+1}$$

In reactor shielding (Pillar 06 `radiation-shielding-kit`), three $\gamma$-emitters dominate dose budgets:
- **$^{16}\text{N}$** ($T_{1/2} = 7.13\text{ s}$, $6.129\text{ MeV}$ $E3$ $\gamma$): dominates online PWR primary-piping dose.
- **$^{60}\text{Co}$** ($T_{1/2} = 5.271\text{ y}$, $1.173\text{ & }1.332\text{ MeV}$ $E2$ cascade): dominates refueling-outage dose.
- **$^{137}\text{Cs} \to {^{137m}\text{Ba}}$** ($T_{1/2} = 30.08\text{ y}$, $661.7\text{ keV}$ $M4$ isomeric transition): dominates spent-fuel storage dose.

---

## 3.5 Bateman Serial Decay Equations & Reactor Applications

For a linear radioactive decay chain $N_1 \xrightarrow{\lambda_1} N_2 \xrightarrow{\lambda_2} \cdots \xrightarrow{\lambda_k} N_k$ governed by:

$$\frac{dN_1}{dt} = -\lambda_1 N_1, \qquad \frac{dN_k}{dt} = \lambda_{k-1} N_{k-1} - \lambda_k N_k \quad (k \ge 2)$$

with initial condition $N_1(0) = N_{10}$ and $N_k(0) = 0$ ($k \ge 2$), the exact **Bateman solution** is:

$$N_k(t) = N_{10}\left(\prod_{i=1}^{k-1} \lambda_i\right)\sum_{j=1}^{k}\frac{e^{-\lambda_j t}}{\displaystyle\prod_{m=1,\;m\neq j}^{k}(\lambda_m - \lambda_j)}$$

Two limiting equilibria recur throughout fuel-cycle and radiation-protection analysis:
- **Secular Equilibrium ($\lambda_1 \ll \lambda_2$):** For $^{90}\text{Sr}$ ($28.91\text{ y}$) $\to {^{90}\text{Y}}$ ($64.05\text{ h}$), after $\sim 7\,T_{1/2}(^{90}\text{Y}) \approx 19\text{ d}$, daughter activity locks identically to parent activity: $A_2(t) = \lambda_2 N_2(t) \approx \lambda_1 N_1(t)$.
- **Transient Equilibrium ($\lambda_1 < \lambda_2$):** For $^{140}\text{Ba}$ ($12.75\text{ d}$) $\to {^{140}\text{La}}$ ($40.28\text{ h}$), daughter activity exceeds parent activity by the factor $\frac{\lambda_2}{\lambda_2 - \lambda_1} = 1.151$.
- **Xenon-135 Iodine Pit:** Adding neutron burnup $\sigma_{a,\text{Xe}}\phi$ to $\lambda_{\text{Xe}}$ in the $^{135}\text{I}$ ($6.58\text{ h}$) $\to {^{135}\text{Xe}}$ ($9.14\text{ h}$) Bateman system produces the famous post-shutdown reactivity transient modeled in Pillar 03 (`reactor-physics-atlas`).
