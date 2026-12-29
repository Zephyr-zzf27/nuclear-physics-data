# Nuclear Physics & Evaluated Nuclear Data Processing (`nucdata`)

**[English](./README.md)** · **[简体中文](./README.zh-CN.md)** · **[Live Interactive Workbench ↗](https://zephyr-zzf27.github.io/nuclear-physics-data/?lang=en)** · **[Academic Portal ↗](https://zephyr-zzf27.github.io/?lang=en)**

> **Pillar 02** of the `Zephyr-zzf27` computational nuclear engineering ecosystem — bridging microscopic nuclear structure (**AME2020** atomic masses, Bethe–Weizsäcker SEMF, shell closures), exact **Faddeeva/Voigt** Doppler broadening of **ENDF/B-VIII.0** $^{238}\text{U}$ resonances, prompt **Watt** fission spectra & bimodal yields, and flux-weighted **2-group PWR cross-section condensation** directly into downstream reactor diffusion and Monte Carlo transport solvers.

---

## Key Verified Quantitative Benchmarks (`26/26` Unit Tests Passing)

Every curve, figure, and macroscopic reactor constant in this repository is computed directly from first principles in [`nucdata/`](./nucdata/) and verified by [`tests/test_nucdata.py`](./tests/test_nucdata.py):

| Physical Observable / Benchmark | Implemented Model | Verified Value | Canonical Reference |
| :--- | :--- | :---: | :--- |
| $^{4}\text{He}$ / $^{56}\text{Fe}$ / $^{62}\text{Ni}$ / $^{235}\text{U}$ $B/A$ | AME2020 mass excess table (87 nuclides) | `7.0739` / `8.7904` / `8.7946` / `7.5909 MeV` | AME2020 (Wang et al., 2021) |
| Doubly-magic shell residual $\Delta B$ | $B_{\text{AME2020}} - B_{\text{SEMF}}$ | $^{132}\text{Sn}$: `+12.03 MeV` · $^{208}\text{Pb}$: `+5.43 MeV` | Krane Ch. 3 & 5; 卢希庭 Ch. 2 & 7 |
| Pairing gap in separation energy $S_n$ | $S_n(^{236}\text{U})$ vs. $S_n(^{239}\text{U})$ | `6.545 MeV` ($> E_f$) vs. `4.806 MeV` ($< E_f$) | Thermal fissility of $^{235}\text{U}$ vs. $^{238}\text{U}$ |
| $^{235}\text{U}(n,f)$ total energy release | Prompt + $7\beta^-$ to $^{141}\text{Pr} + {^{92}\text{Zr}} + 3n$ | `199.253 MeV` (`173.28 MeV` prompt) | AME2020 exact mass balance |
| $^{16}\text{O}(n,p)^{16}\text{N}$ coolant activation | Exact relativistic threshold $E_{\text{th}}^{\text{rel}}$ | `Q = −9.638 MeV` · `E_th = 10.249 MeV` | PWR $6.13\text{ MeV}\;\gamma$ source |
| $^{238}\text{U}$ $6.674\text{ eV}$ Voigt Doppler peak | Exact Faddeeva $w(z)$ (`scipy.special.wofz`) | `22,523 b` (0 K) → `7,125 b` (300 K) → `3,996 b` (1200 K) | ENDF/B-VIII.0 SLBW parameters |
| Capture area conservation $\int\sigma_\gamma\,dE$ | $0\text{ K} \to 1800\text{ K}$ integral invariance | `865.08 – 865.15 b·eV` (`Δ < 0.01%`) | Analytical $\frac{\pi}{2}\sigma_{\gamma 0}\Gamma = 866.52\text{ b}\cdot\text{eV}$ |
| Self-shielded $I_{\text{eff}}(T, \sigma_b = 50\text{ b})$ | Narrow Resonance Approximation (NRA) | `5.519 b` (300 K) → `6.306 b` (1800 K), `+14.3%` ($R_{\sqrt{T}} > 0.999$) | Hellstrand law $\Rightarrow \alpha_D < 0$ |
| $^{235}\text{U}$ Watt prompt spectrum $\chi(E)$ | Analytical $C\,e^{-aE}\sinh\sqrt{bE}$ | $\int\chi dE = 1.000000$ · $\bar{E} = 2.031\text{ MeV}$ · $E_p = 0.743\text{ MeV}$ | ENDF/B-VIII.0 (`a=1.012, b=2.249`) |
| Bimodal mass yield $Y(A)$ & delayed $\beta$ | Shell-anchored $^{235}\text{U}$ vs. $^{239}\text{Pu}$ | $\sum Y(A) = 200.0\%$ · $\beta = 650\text{ vs. }210\text{ pcm}$ | Keepin (1965) / ENDF/B-VIII.0 |
| Homogenized 2-group PWR constants | 3.2 wt% $\text{UO}_2$, 600 ppm B, $T_f = 900\text{ K}$ | $D_1 = 1.528, D_2 = 0.394\text{ cm}$ · $k_\infty = 1.2936$ · $\alpha_D = -1.65\text{ pcm/K}$ | IAEA-2D / `reactor-physics-atlas` |

---

## Vector Figure Gallery (Generated Directly from `nucdata`)

| Exact Voigt Doppler Broadening & Area Conservation | SEMF Binding Curve & Magic Shell Residuals |
| :---: | :---: |
| ![U-238 Doppler Broadening](assets/figures/03-u238-doppler-broadening.svg) | ![SEMF and Shell Residuals](assets/figures/01-semf-and-shell-residuals.svg) |

| Watt Prompt Spectrum & Bimodal Mass Yields | Two-Group PWR Flux-Weighted Condensation |
| :---: | :---: |
| ![Watt Spectrum and Yields](assets/figures/04-watt-spectrum-and-yields.svg) | ![Two-Group Condensation](assets/figures/05-two-group-condensation.svg) |

![ENDF/AME2020 to Macroscopic Reactor Physics Pipeline](assets/figures/06-endf-pipeline-architecture.svg)

---

## Interactive Web Workbench & 8-Chapter Bilingual Monographs

Launch the offline-KaTeX bilingual workbench at **[zephyr-zzf27.github.io/nuclear-physics-data](https://zephyr-zzf27.github.io/nuclear-physics-data/?lang=en)**:
- **Tab 1 — Voigt Doppler Broadening Lab:** Real-time pure-JS Weideman $N=32$ Faddeeva $w(z)$ solver (verified to 12 digits against `scipy.special.wofz`) across $^{238}\text{U}$ $6.674 / 20.871 / 36.682\text{ eV}$ resonances with live $T_f \in [300, 1800]\text{ K}$, dilution $\sigma_b \in [10, 500]\text{ b}$, linear/log scaling, area conservation verification, and live $I_{\text{eff}}(\sqrt{T})$ plotting.
- **Tab 2 — SEMF, Watt Fission & 2-Group Condensation Lab:** Arbitrary $(Z, A)$ liquid-drop decomposer + 87-nuclide AME2020 residual inspector, interactive Watt high-energy threshold tail integrator, bimodal yield comparator, and live 2-group PWR lattice homogenizer.
- **Tab 3 — 8-Chapter Bilingual Monograph Reader:** Full EN ↔ 中文 switching across all 8 monographs with search, math-protected offline KaTeX, and click-to-zoom vector SVGs.

| Ch. | English Monograph (`notes/`) | 中文专著 (`notes-zh/`) |
| :---: | :--- | :--- |
| 01 | [Nuclear Binding Energy & SEMF](notes/01-nuclear-binding-and-semf.md) | [原子核结合能与半经验质量公式](notes-zh/01-nuclear-binding-and-semf.md) |
| 02 | [Shell Model & Magic Numbers](notes/02-shell-model-and-magic-numbers.md) | [原子核壳层模型、自旋–轨道耦合与幻数](notes-zh/02-shell-model-and-magic-numbers.md) |
| 03 | [Radioactive Decay Kinematics & Bateman](notes/03-radioactive-decay-kinematics.md) | [放射性衰变动力学、量子隧穿与贝特曼链](notes-zh/03-radioactive-decay-kinematics.md) |
| 04 | [Nuclear Reactions & Cross Sections](notes/04-nuclear-reactions-and-cross-sections.md) | [核反应运动学、反应截面与复合核理论](notes-zh/04-nuclear-reactions-and-cross-sections.md) |
| 05 | [Breit–Wigner & Voigt Doppler Broadening](notes/05-breit-wigner-and-doppler-broadening.md) | [单能级布莱特–维格纳与精确福格特多普勒展宽](notes-zh/05-breit-wigner-and-doppler-broadening.md) |
| 06 | [Fission Physics, Watt Spectrum & Yields](notes/06-fission-physics-and-watt-spectrum.md) | [核裂变物理、瓦特谱、双峰产额与缓发中子](notes-zh/06-fission-physics-and-watt-spectrum.md) |
| 07 | [ENDF/B-VIII.0 Evaluation & NJOY Processing](notes/07-endf-evaluation-and-njov-processing.md) | [评价核数据库（ENDF/B-VIII.0）与 NJOY 流程](notes-zh/07-endf-evaluation-and-njov-processing.md) |
| 08 | [Multi-Group Cross-Section Condensation](notes/08-multigroup-cross-section-condensation.md) | [通量权重多群截面归并与压水堆栅元均匀化](notes-zh/08-multigroup-cross-section-condensation.md) |

---

## Reproducible Local Execution

```bash
# 1. Run all 26 first-principles physics verification tests
python -m unittest discover -s tests -v

# 2. Regenerate all 6 vector SVG figures + AME2020 reference JSON
python scripts/generate_figures.py

# 3. Rebuild static bilingual workbench bundle in docs/
node build.mjs
node --check docs/app.js
```

---

## Primary Academic References

1. **卢希庭 (Xiting Lu)**, *《原子核物理》 (Nuclear Physics)*, 2nd Ed., Atomic Energy Press (原子能出版社).
2. **K. S. Krane**, *Introductory Nuclear Physics*, John Wiley & Sons (1988).
3. **M. Wang, W. J. Huang, F. G. Kondev, G. Audi & S. Naimi**, *The AME 2020 Atomic Mass Evaluation*, Chinese Physics C **45**, 030003 (2021).
4. **D. A. Brown et al.**, *ENDF/B-VIII.0: The 8th Major Release of the Nuclear Reaction Data Library*, Nuclear Data Sheets **148**, 1–142 (2018).
5. **谢仲生 (Zhongsheng Xie)**, *《核反应堆物理分析》 (Nuclear Reactor Physics Analysis)*, Xi'an Jiaotong University Press.
6. **J. J. Duderstadt & L. J. Hamilton**, *Nuclear Reactor Analysis*, John Wiley & Sons (1976); **W. M. Stacey**, *Nuclear Reactor Physics*, 3rd Ed. (2018).

---

## Computational Nuclear Engineering Ecosystem (`Zephyr-zzf27`)

### Seven Core Disciplines (Closed Loop `01 → 02 → 03 → 04 → 05 → 06 → 07`)

| Pillar | Repository | Domain & Quantitative Scope | Interactive Site |
| :---: | :--- | :--- | :---: |
| **01** | [`mathematical-physics-map`](https://github.com/Zephyr-zzf27/mathematical-physics-map) | Complex analysis, integral transforms & nuclear PDEs (44 bilingual nodes, 11 SciPy verifiers) | [Launch ↗](https://zephyr-zzf27.github.io/mathematical-physics-map/?lang=en) |
| **02** | **[`nuclear-physics-data`](https://github.com/Zephyr-zzf27/nuclear-physics-data)** *(this repo)* | **AME2020 masses, SEMF shell residuals, exact Voigt Doppler broadening, Watt fission & 2-group PWR condensation (26 tests)** | [Launch ↗](https://zephyr-zzf27.github.io/nuclear-physics-data/?lang=en) |
| **03** | [`reactor-physics-atlas`](https://github.com/Zephyr-zzf27/reactor-physics-atlas) | Multi-group diffusion, 6-group point kinetics & $^{135}\text{Xe}$ transients (18 bilingual chapters, 21 tests) | [Launch ↗](https://zephyr-zzf27.github.io/reactor-physics-atlas/?lang=en) |
| **04** | [`neutron-montecarlo-lab`](https://github.com/Zephyr-zzf27/neutron-montecarlo-lab) | Pure-Python CSG Monte Carlo $k_{\text{eff}}$, LA-13511 benchmark & variance reduction (19 tests) | [Launch ↗](https://zephyr-zzf27.github.io/neutron-montecarlo-lab/?lang=en) |
| **05** | [`pwr-thermohydraulics-sim`](https://github.com/Zephyr-zzf27/pwr-thermohydraulics-sim) | IAPWS-IF97 subchannel boiling, Tong W-3 DNBR & HPR1000 LOFA/SCRAM (21 tests) | [Launch ↗](https://zephyr-zzf27.github.io/pwr-thermohydraulics-sim/?lang=en) |
| **06** | [`radiation-shielding-kit`](https://github.com/Zephyr-zzf27/radiation-shielding-kit) | Multi-layer $\gamma/n$ shielding, NIST XCOM buildup, ICRP-74 & Cherenkov radiation (21 tests) | [Launch ↗](https://zephyr-zzf27.github.io/radiation-shielding-kit/?lang=en) |
| **07** | [`reactor-multiphysics-control`](https://github.com/Zephyr-zzf27/reactor-multiphysics-control) | 10-state stiff Radau RIA/SLB/LOFA transients, PID load-following & 54-month burnup (24 tests) | [Launch ↗](https://zephyr-zzf27.github.io/reactor-multiphysics-control/?lang=en) |

### Two Flagship Research & Engineering Works

| Flagship | Repository | Scope & Benchmark Verification | Interactive Site |
| :---: | :--- | :--- | :---: |
| **F1** | [`iaea-3d-benchmark-solver`](https://github.com/Zephyr-zzf27/iaea-3d-benchmark-solver) | ANL-7416 IAEA-2D (`+2.68 pcm`) & IAEA-3D (`+4.68 pcm`) diffusion + adjoint perturbation (`0.0004 pcm`) | [Launch ↗](https://zephyr-zzf27.github.io/iaea-3d-benchmark-solver/?lang=en) |
| **F2** | [`marine-smr-digital-twin`](https://github.com/Zephyr-zzf27/marine-smr-digital-twin) | HEU 200 MWth Marine Integral PWR ocean-rolling digital twin (`J₀(θ₀)`, crash astern MDNBR `2.72`, typhoon SBO) | [Launch ↗](https://zephyr-zzf27.github.io/marine-smr-digital-twin/?lang=en) |

---

*Author: Zefeng Zhang (张泽峰, `Zephyr-zzf27`), College of Nuclear Science and Technology, Harbin Engineering University · MIT License (2026).*
