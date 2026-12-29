/* Nuclear Physics & Evaluated Nuclear Data Workbench — Interactive Client Engine
 * Pillar 02 (nuclear-physics-data) · Zefeng Zhang (Zephyr-zzf27)
 *
 * Implements:
 *  1. Exact complex Faddeeva function w(z) via Weideman's N=32 rational expansion (~1e-12 accuracy)
 *     for live Voigt Doppler broadening & NRA self-shielding across U-238 resolved resonances.
 *  2. Interactive SEMF + 87-nuclide AME2020 inspector, ENDF/B-VIII.0 Watt spectrum, bimodal yields,
 *     and live flux-weighted 2-group PWR condensation calculator.
 *  3. 8-chapter 100% bilingual (EN / 中文) monograph reader with math-protected Marked + offline KaTeX
 *     and clickable vector SVG lightbox zoom.
 */

(function () {
  "use strict";

  const BUNDLE = window.NUCDATA_BUNDLE || { monographs: [], physicsReference: { ame2020: [], delayed_neutrons: {} } };

  // =========================================================================
  // 1. BILINGUAL I18N DICTIONARY (100% EN / 中文 PARITY)
  // =========================================================================
  const I18N = {
    en: {
      pageTitle: "Nuclear Physics & Evaluated Data Workbench — nucdata",
      "nav.portalHome": "Portal Home",
      "nav.repo": "GitHub Repo",
      "nav.themeDark": "Dark",
      "nav.themeLight": "Light",
      "brand.kicker": "ENDF/B-VIII.0 · AME2020 · nucdata",
      "brand.title": "Nuclear Physics & Evaluated Data Workbench",
      "tabs.doppler": "1. Voigt Doppler Broadening Lab",
      "tabs.semf": "2. SEMF, Watt Fission & 2-Group Lab",
      "tabs.reader": "3. 8-Chapter Bilingual Monographs",

      // Tab 1: Doppler
      "doppler.heading": "Exact Voigt Doppler Broadening & Resonance Self-Shielding Lab",
      "doppler.desc": "Compare 0 K Single-Level Breit–Wigner capture resonances against exact Faddeeva-function Voigt broadening across operating PWR fuel temperatures, proving area conservation and negative Doppler reactivity feedback.",
      "doppler.badge": "Faddeeva w(z) · NRA Self-Shielding",
      "doppler.controlsTitle": "Resonance & Fuel Parameters",
      "doppler.resLabel": "ENDF/B-VIII.0 ²³⁸U Resonance",
      "doppler.opt667": "6.674 eV (Γ_n = 1.493 meV, Γ_γ = 23.0 meV)",
      "doppler.opt2087": "20.871 eV (Γ_n = 10.09 meV, Γ_γ = 22.9 meV)",
      "doppler.opt3668": "36.682 eV (Γ_n = 33.55 meV, Γ_γ = 22.9 meV)",
      "doppler.tempLabel": "Fuel Temperature T_f",
      "doppler.sigmaBLabel": "Background Dilution σ_b",
      "doppler.scaleLabel": "Vertical Axis Scale",
      "doppler.linear": "Linear (Area)",
      "doppler.log": "Log (Wings)",
      "doppler.callout": "Total area ∫σ_γ(E,T)dE stays invariant with T, yet self-shielded I_eff(T) rises linearly with √T because broadened wings escape peak flux depression — driving prompt negative α_D < 0.",
      "doppler.paramsTableTitle": "Selected Resonance Constants",
      "doppler.paramE0": "Peak Energy E₀",
      "doppler.paramGamma": "Natural Width Γ",
      "doppler.paramSig0": "0 K Peak σ_γ0",
      "doppler.paramExactArea": "Exact Area (π/2)σ_γ0Γ",
      "doppler.kpiDelta": "Doppler Width Δ(T)",
      "doppler.kpiPeak": "Peak σ_γ(E₀, T)",
      "doppler.kpiArea": "Integrated Area ∫σ_γ dE",
      "doppler.kpiIeff": "Self-Shielded I_eff(T)",
      "doppler.kpiIinf": "Infinite Dilution I_∞",
      "doppler.chartMainTitle": "0 K Breit–Wigner vs. Doppler-Broadened Voigt Profile σ_γ(E, T)",
      "doppler.chartIeffTitle": "Effective Resonance Integral I_eff(T, σ_b) vs. √T_fuel",

      // Canvas strings (Tab 1)
      "canvas.energyEv": "Neutron Energy E (eV)",
      "canvas.sigmaG": "Capture Cross Section σ_γ (barns)",
      "canvas.sigmaGLog": "Capture σ_γ (barns, log₁₀)",
      "canvas.leg0K": "0 K Breit–Wigner",
      "canvas.leg300K": "300 K Reference",
      "canvas.legCurrT": "Current T_f",
      "canvas.legShield": "NRA Self-Shielded (×15 visual)",
      "canvas.sqrtT": "√T_fuel (K¹/²)",
      "canvas.ieffAxis": "Effective Resonance Integral I_eff (barns)",
      "canvas.ieffSlope": "dI_eff / dT > 0  ⇒  α_D < 0",

      // Tab 2: SEMF, Fission & Condensation
      "semf.heading": "SEMF Binding Energy, Shell Residuals, Watt Fission & 2-Group Condensation Lab",
      "semf.desc": "Inspect any (Z, A) nuclide against the 87-nuclide AME2020 table, analyze ENDF/B-VIII.0 Watt prompt fission spectra & bimodal yields, and condense continuous cross sections into 2-group PWR diffusion constants.",
      "semf.badge": "AME2020 · ENDF/B-VIII.0 · 2-Group PWR",
      "semf.cardA": "A. Interactive (Z, A) SEMF & AME2020 Shell Residual Inspector",
      "semf.presetLabel": "Evaluated AME2020 Quick Select",
      "semf.optHe4": "He-4 (Z=2, A=4 · Doubly-magic α)",
      "semf.optO16": "O-16 (Z=8, A=16 · Doubly-magic)",
      "semf.optFe56": "Fe-56 (Z=26, A=56 · Iron-peak steel)",
      "semf.optNi62": "Ni-62 (Z=28, A=62 · Global B/A max)",
      "semf.optZr90": "Zr-90 (Z=40, A=90 · Magic N=50 cladding)",
      "semf.optSn132": "Sn-132 (Z=50, A=132 · Doubly-magic fission anchor)",
      "semf.optXe135": "Xe-135 (Z=54, A=135 · 2.65 Mb thermal poison)",
      "semf.optPb208": "Pb-208 (Z=82, A=208 · Doubly-magic shield)",
      "semf.optU235": "U-235 (Z=92, A=235 · PWR fissile fuel)",
      "semf.optU238": "U-238 (Z=92, A=238 · Fertile Doppler fuel)",
      "semf.optPu239": "Pu-239 (Z=94, A=239 · Bred fissile fuel)",
      "semf.zLabel": "Proton Number Z",
      "semf.aLabel": "Mass Number A",
      "semf.rowVol": "Volume (+a_v A)",
      "semf.rowSurf": "Surface (−a_s A²/³)",
      "semf.rowCoul": "Coulomb (−a_c Z(Z−1)A⁻¹/³)",
      "semf.rowAsym": "Asymmetry (−a_a (N−Z)²/A)",
      "semf.rowPair": "Pairing δ(Z, A)",
      "semf.rowZmin": "β-Stability Valley Z_min(A)",
      "semf.kpiSelected": "Selected Nuclide",
      "semf.kpiSemfBA": "SEMF B/A (MeV)",
      "semf.kpiAmeBA": "AME2020 B/A (MeV)",
      "semf.kpiRes": "Shell Residual ΔB",
      "semf.notInSubset": "Not in curated 87-nuclide AME2020 subset — showing exact Bethe–Weizsäcker SEMF liquid-drop prediction.",
      "semf.magicBadge": "Magic closure",
      "semf.halfLife": "Half-life",
      "semf.decayMode": "Mode",
      "canvas.massA": "Mass Number A",
      "canvas.baAxis": "B(Z, A) / A (MeV/nucleon)",
      "canvas.semfCurve": "SEMF β-stability curve",
      "canvas.ameDots": "AME2020 (87 nuclides)",
      "canvas.selectedPoint": "Selected (Z, A)",

      "fission.cardB": "B. Watt Prompt Fission Spectrum χ(E), Bimodal Mass Yield Y(A) & Delayed Neutrons",
      "fission.nucLabel": "Fissioning Nuclide",
      "fission.optU235": "U-235 (thermal · a=1.012, b=2.249, β=650 pcm)",
      "fission.optPu239": "Pu-239 (thermal · a=1.036, b=2.889, β=210 pcm)",
      "fission.optU233": "U-233 (thermal · a=1.023, b=2.573, β=266 pcm)",
      "fission.optCf252": "Cf-252 (spontaneous · a=1.025, b=2.926)",
      "fission.ethLabel": "Threshold Tail Energy E_th",
      "fission.kpiEbar": "Mean Energy Ē",
      "fission.kpiEp": "Most Probable E_p",
      "fission.kpiTail": "Tail Fraction (E ≥ E_th)",
      "fission.kpiSumY": "Total Mass Yield ΣY(A)",
      "fission.kpiBetaU": "β (²³⁵U thermal)",
      "fission.kpiBetaPu": "β (²³⁹Pu thermal)",
      "canvas.wattE": "Prompt Neutron Energy E (MeV)",
      "canvas.wattChi": "χ(E) (MeV⁻¹)",
      "canvas.yieldA": "Fragment Mass Number A",
      "canvas.yieldY": "Mass Yield Y(A) (%, log)",
      "canvas.shellAnchor": "Sn-132 (Z=50, N=82)",

      "cond.cardC": "C. Interactive 2-Group PWR Cross-Section Condensation Calculator",
      "cond.sub": "Flux-weighted condensation across E_cut = 0.625 eV directly linking microscopic ENDF/B-VIII.0 models to 2-group PWR diffusion constants.",
      "cond.enrLabel": "²³⁵U Enrichment (wt%)",
      "cond.borLabel": "Soluble Boron C_B (ppm)",
      "cond.tfLabel": "Fuel Temperature T_f (K)",
      "cond.kpiD": "D₁ / D₂ (cm)",
      "cond.kpiSa": "Σ_a1 / Σ_a2 (cm⁻¹)",
      "cond.kpiS12": "Σ_1→2 / Σ_R1 (cm⁻¹)",
      "cond.kpiNsf": "νΣ_f1 / νΣ_f2 (cm⁻¹)",
      "cond.kpiKinf": "2-Group k_∞",
      "cond.kpiAlphaD": "Doppler α_D (pcm/K)",

      // Tab 3: Reader
      "reader.heading": "Eight-Chapter Bilingual Technical Monographs",
      "reader.desc": "Complete textbook-cited nuclear physics & evaluated data notes with offline KaTeX mathematics, clickable vector SVG figures, and instant EN ↔ 中文 switching.",
      "reader.badge": "8 Chapters · Offline KaTeX · 6 Vector SVGs",
      "reader.searchPlaceholder": "Filter chapters or formulas...",
      "reader.prev": "← Previous Chapter",
      "reader.next": "Next Chapter →",
      "reader.noMatch": "No matching chapters found.",
      "reader.closeZoom": "Close (Esc)",
      "footer.author": "Zefeng Zhang (Zephyr-zzf27) · College of Nuclear Science and Technology, Harbin Engineering University",
      "footer.refs": "Primary References: AME2020 · ENDF/B-VIII.0 · K. S. Krane · 卢希庭《原子核物理》 · 谢仲生《核反应堆物理分析》",
    },
    zh: {
      pageTitle: "原子核物理与评价核数据工作台 — nucdata",
      "nav.portalHome": "返回个人门户",
      "nav.repo": "GitHub 仓库",
      "nav.themeDark": "深色",
      "nav.themeLight": "浅色",
      "brand.kicker": "ENDF/B-VIII.0 · AME2020 · nucdata",
      "brand.title": "原子核物理与评价核数据处理工作台",
      "tabs.doppler": "1. 福格特多普勒展宽实验室",
      "tabs.semf": "2. SEMF 结合能、瓦特裂变谱与两群归并",
      "tabs.reader": "3. 八章双语核物理专著阅读器",

      // Tab 1
      "doppler.heading": "精确福格特多普勒展宽与共振自屏实验室",
      "doppler.desc": "基于复法捷耶娃函数 w(z) 对比 0 K 单能级布莱特–维格纳共振与压水堆运行温度下的多普勒展宽截面，直观验证俘获面积守恒与燃料负反应性反馈（α_D < 0）。",
      "doppler.badge": "法捷耶娃 w(z) · 窄共振自屏",
      "doppler.controlsTitle": "共振峰与燃料工况参数",
      "doppler.resLabel": "ENDF/B-VIII.0 ²³⁸U 分辨共振峰",
      "doppler.opt667": "6.674 eV（Γ_n = 1.493 meV, Γ_γ = 23.0 meV）",
      "doppler.opt2087": "20.871 eV（Γ_n = 10.09 meV, Γ_γ = 22.9 meV）",
      "doppler.opt3668": "36.682 eV（Γ_n = 33.55 meV, Γ_γ = 22.9 meV）",
      "doppler.tempLabel": "燃料温度 T_f",
      "doppler.sigmaBLabel": "邦达连科本底稀释截面 σ_b",
      "doppler.scaleLabel": "纵轴显示标度",
      "doppler.linear": "线性（观测面积守恒）",
      "doppler.log": "对数（观测共振翼展宽）",
      "doppler.callout": "辐射俘获积分面积 ∫σ_γ(E,T)dE 随温度严格守恒，但因共振双翼脱离峰心自屏凹陷，自屏有效共振积分 I_eff(T) 随 √T 线性上升——这正是压水堆瞬发负多普勒反馈 α_D < 0 的微观根源。",
      "doppler.paramsTableTitle": "当前共振峰核数据常数",
      "doppler.paramE0": "共振峰能 E₀",
      "doppler.paramGamma": "自然总宽度 Γ",
      "doppler.paramSig0": "0 K 俘获峰值 σ_γ0",
      "doppler.paramExactArea": "理论面积 (π/2)σ_γ0Γ",
      "doppler.kpiDelta": "多普勒宽度 Δ(T)",
      "doppler.kpiPeak": "展宽峰值 σ_γ(E₀, T)",
      "doppler.kpiArea": "数值积分面积 ∫σ_γ dE",
      "doppler.kpiIeff": "自屏有效共振积分 I_eff(T)",
      "doppler.kpiIinf": "无限稀释共振积分 I_∞",
      "doppler.chartMainTitle": "0 K 布莱特–维格纳与多普勒展宽福格特截面 σ_γ(E, T) 对比",
      "doppler.chartIeffTitle": "自屏有效共振积分 I_eff(T, σ_b) 随 √T_fuel 变化曲线",

      // Canvas strings (Tab 1)
      "canvas.energyEv": "中子能量 E (eV)",
      "canvas.sigmaG": "辐射俘获截面 σ_γ (b)",
      "canvas.sigmaGLog": "辐射俘获截面 σ_γ (b, log₁₀)",
      "canvas.leg0K": "0 K 布莱特–维格纳",
      "canvas.leg300K": "300 K 基准参考",
      "canvas.legCurrT": "当前燃料温度 T_f",
      "canvas.legShield": "自屏有效俘获（×15 示意）",
      "canvas.sqrtT": "燃料温度平方根 √T_fuel (K¹/²)",
      "canvas.ieffAxis": "有效共振积分 I_eff (b)",
      "canvas.ieffSlope": "dI_eff / dT > 0  ⇒  α_D < 0",

      // Tab 2
      "semf.heading": "SEMF 结合能、壳层残差、瓦特裂变谱与两群截面归并实验室",
      "semf.desc": "交互检视任意 (Z, A) 核素并与 87 种 AME2020 评价核素比对，分析 ENDF/B-VIII.0 瓦特瞬发裂变中子谱与双峰质量产额，实时计算压水堆两群均匀化扩散常数。",
      "semf.badge": "AME2020 · ENDF/B-VIII.0 · 压水堆两群",
      "semf.cardA": "A. 交互式 (Z, A) 半经验质量公式与 AME2020 壳层残差检视器",
      "semf.presetLabel": "AME2020 典型核素快速选择",
      "semf.optHe4": "He-4（Z=2, A=4 · 双幻 α 粒子）",
      "semf.optO16": "O-16（Z=8, A=16 · 双幻轻水氧核）",
      "semf.optFe56": "Fe-56（Z=26, A=56 · 铁峰结构钢）",
      "semf.optNi62": "Ni-62（Z=28, A=62 · 自然界比结合能最高）",
      "semf.optZr90": "Zr-90（Z=40, A=90 · N=50 幻数锆包壳）",
      "semf.optSn132": "Sn-132（Z=50, A=132 · 双幻裂变重峰锚点）",
      "semf.optXe135": "Xe-135（Z=54, A=135 · 2.65 Mb 最强热毒物）",
      "semf.optPb208": "Pb-208（Z=82, A=208 · 最重稳定双幻屏蔽核）",
      "semf.optU235": "U-235（Z=92, A=235 · 压水堆易裂变燃料）",
      "semf.optU238": "U-238（Z=92, A=238 · 可转换多普勒核素）",
      "semf.optPu239": "Pu-239（Z=94, A=239 · 增殖易裂变燃料）",
      "semf.zLabel": "质子数 Z",
      "semf.aLabel": "质量数 A",
      "semf.rowVol": "体积能项 (+a_v A)",
      "semf.rowSurf": "表面能项 (−a_s A²/³)",
      "semf.rowCoul": "库仑能项 (−a_c Z(Z−1)A⁻¹/³)",
      "semf.rowAsym": "对称能项 (−a_a (N−Z)²/A)",
      "semf.rowPair": "对能项 δ(Z, A)",
      "semf.rowZmin": "β-稳定谷最优质子数 Z_min(A)",
      "semf.kpiSelected": "当前选定核素",
      "semf.kpiSemfBA": "SEMF 比结合能 B/A (MeV)",
      "semf.kpiAmeBA": "AME2020 实验 B/A (MeV)",
      "semf.kpiRes": "微观壳层残差 ΔB",
      "semf.notInSubset": "该 (Z, A) 不在内置 87 种 AME2020 核工程核素表中，当前展示贝特–魏茨泽克液滴模型解析结果。",
      "semf.magicBadge": "幻数闭壳",
      "semf.halfLife": "半衰期",
      "semf.decayMode": "衰变方式",
      "canvas.massA": "质量数 A",
      "canvas.baAxis": "比结合能 B(Z, A) / A (MeV/核子)",
      "canvas.semfCurve": "SEMF β-稳定谷曲线",
      "canvas.ameDots": "AME2020（87 种评价核素）",
      "canvas.selectedPoint": "当前选定 (Z, A)",

      "fission.cardB": "B. 瓦特瞬发裂变中子谱 χ(E)、双峰质量产额 Y(A) 与缓发中子对比",
      "fission.nucLabel": "裂变核素",
      "fission.optU235": "U-235（热中子 · a=1.012, b=2.249, β=650 pcm）",
      "fission.optPu239": "Pu-239（热中子 · a=1.036, b=2.889, β=210 pcm）",
      "fission.optU233": "U-233（热中子 · a=1.023, b=2.573, β=266 pcm）",
      "fission.optCf252": "Cf-252（自发裂变 · a=1.025, b=2.926）",
      "fission.ethLabel": "高能阈能尾截面 E_th",
      "fission.kpiEbar": "平均中子能 Ē",
      "fission.kpiEp": "最概然能量 E_p",
      "fission.kpiTail": "超阈尾部份额 (E ≥ E_th)",
      "fission.kpiSumY": "质量产额总和 ΣY(A)",
      "fission.kpiBetaU": "缓发份额 β（²³⁵U 热谱）",
      "fission.kpiBetaPu": "缓发份额 β（²³⁹Pu 热谱）",
      "canvas.wattE": "瞬发中子能量 E (MeV)",
      "canvas.wattChi": "概率密度 χ(E) (MeV⁻¹)",
      "canvas.yieldA": "裂变碎片质量数 A",
      "canvas.yieldY": "质量产额 Y(A) (%, 对数)",
      "canvas.shellAnchor": "Sn-132 闭壳锚点 (Z=50, N=82)",

      "cond.cardC": "C. 交互式压水堆两群截面归并计算器",
      "cond.sub": "以 E_cut = 0.625 eV 为界执行通量权重归并，将微观 ENDF/B-VIII.0 核数据实时转化为压水堆两群扩散常数。",
      "cond.enrLabel": "²³⁵U 富集度 (wt%)",
      "cond.borLabel": "一回路可溶硼浓度 C_B (ppm)",
      "cond.tfLabel": "燃料温度 T_f (K)",
      "cond.kpiD": "扩散系数 D₁ / D₂ (cm)",
      "cond.kpiSa": "吸收截面 Σ_a1 / Σ_a2 (cm⁻¹)",
      "cond.kpiS12": "慢化/移出 Σ_1→2 / Σ_R1 (cm⁻¹)",
      "cond.kpiNsf": "裂变产生 νΣ_f1 / νΣ_f2 (cm⁻¹)",
      "cond.kpiKinf": "两群无限增殖因数 k_∞",
      "cond.kpiAlphaD": "多普勒反馈 α_D (pcm/K)",

      // Tab 3
      "reader.heading": "八章核物理与评价核数据双语专著",
      "reader.desc": "完整收录 8 章教材级定量推导专著，支持离线 KaTeX 公式渲染、矢量 SVG 图表点击放大与全站中英双语实时切换。",
      "reader.badge": "8 章专著 · 离线 KaTeX · 6 幅矢量 SVG",
      "reader.searchPlaceholder": "检索章节标题、物理概念或公式...",
      "reader.prev": "← 上一章",
      "reader.next": "下一章 →",
      "reader.noMatch": "未找到匹配的章节。",
      "reader.closeZoom": "关闭放大 (Esc)",
      "footer.author": "张泽峰（Zephyr-zzf27）· 哈尔滨工程大学核科学与技术学院",
      "footer.refs": "核心参考文献：AME2020 · ENDF/B-VIII.0 · K. S. Krane · 卢希庭《原子核物理》 · 谢仲生《核反应堆物理分析》",
    },
  };

  // =========================================================================
  // 2. EXACT PHYSICS ENGINE IN PURE JS (MATCHING nucdata PYTHON MODULES)
  // =========================================================================
  const KB_EV_K = 8.617333262145e-5;
  const PI_LAMBDA_SQ_EV_B = (Math.PI * 197.3269804 * 197.3269804 / (2.0 * 939.5654205)) * 1.0e4;
  const DELTA_N_MEV = 8.0713181;
  const DELTA_H1_MEV = 7.288971064;
  const SEMF_P = { a_v: 15.56, a_s: 17.23, a_c: 0.700, a_a: 23.285, a_p: 12.0 };
  const MAGIC = new Set([2, 8, 20, 28, 50, 82, 126]);

  const RESONANCES = [
    { nuclide: "U-238", E0: 6.674, gn: 1.493e-3, gg: 23.0e-3, gj: 1.0, Awr: 236.0058, Rprime: 9.48, hw: 0.35 },
    { nuclide: "U-238", E0: 20.871, gn: 10.09e-3, gg: 22.9e-3, gj: 1.0, Awr: 236.0058, Rprime: 9.48, hw: 0.65 },
    { nuclide: "U-238", E0: 36.682, gn: 33.55e-3, gg: 22.9e-3, gj: 1.0, Awr: 236.0058, Rprime: 9.48, hw: 0.90 },
    { nuclide: "U-238", E0: 66.032, gn: 24.60e-3, gg: 23.4e-3, gj: 1.0, Awr: 236.0058, Rprime: 9.48, hw: 1.20 },
    { nuclide: "U-238", E0: 102.56, gn: 71.70e-3, gg: 23.4e-3, gj: 1.0, Awr: 236.0058, Rprime: 9.48, hw: 1.60 },
  ].map((r) => {
    const gamma = r.gn + r.gg;
    const lbarSqB = (PI_LAMBDA_SQ_EV_B / (Math.PI * r.E0)) * Math.pow((r.Awr + 1.0) / r.Awr, 2);
    const lbar0Fm = Math.sqrt(lbarSqB * 100.0);
    const sigma0 = 4.0 * Math.PI * lbarSqB * r.gj * (r.gn / gamma);
    const sigmaG0 = sigma0 * (r.gg / gamma);
    const sigmaP = 4.0 * Math.PI * r.Rprime * r.Rprime * 1.0e-2;
    const intCoeff = sigma0 * (2.0 * r.Rprime / lbar0Fm);
    const exactArea = 0.5 * Math.PI * sigmaG0 * gamma;
    return Object.assign({}, r, { gamma, lbar0Fm, sigma0, sigmaG0, sigmaP, intCoeff, exactArea });
  });

  // Weideman (1994) N=32 Chebyshev rational approximation to complex Faddeeva w(z)
  // Verified to 12+ digits against scipy.special.wofz across Im(z) >= 0.
  const WEIDEMAN_N = 32;
  const WEIDEMAN_L = Math.sqrt(WEIDEMAN_N / Math.SQRT2);
  const WEIDEMAN_A = (function buildWeidemanCoeffs() {
    const N = WEIDEMAN_N;
    const L = WEIDEMAN_L;
    const a = new Float64Array(N);
    const Mq = 256;
    for (let n = 0; n < N; n++) {
      let s = 0.0;
      for (let k = 0; k < Mq; k++) {
        const th = -Math.PI + ((2 * k + 1) * Math.PI) / Mq;
        const t = L * Math.tan(0.5 * th);
        const f = Math.exp(-t * t) * (L * L + t * t);
        s += f * Math.cos((n + 1) * th);
      }
      a[n] = s / Mq;
    }
    return a;
  })();

  function wofz(x, y) {
    // Exact Faddeeva function w(x + i*y) for y >= 0 using Weideman (1994) N=32 rational expansion
    const L = WEIDEMAN_L;
    // L - i*z = (L + y) - i*x
    const dr = L + y;
    const di = -x;
    const d2 = dr * dr + di * di;
    // invD = 1 / (L - i*z)
    const invDr = dr / d2;
    const invDi = -di / d2;
    // Z = (L + i*z) / (L - i*z) = ((L - y) + i*x) * invD
    const nr = L - y;
    const ni = x;
    const zr = nr * invDr - ni * invDi;
    const zi = nr * invDi + ni * invDr;

    // Horner evaluation of P(Z) = sum_{n=0}^{N-1} a_n * Z^n
    let pr = WEIDEMAN_A[WEIDEMAN_N - 1];
    let pi = 0.0;
    for (let n = WEIDEMAN_N - 2; n >= 0; n--) {
      const tr = pr * zr - pi * zi + WEIDEMAN_A[n];
      const ti = pr * zi + pi * zr;
      pr = tr;
      pi = ti;
    }

    // invD^2 = (invDr + i*invDi)^2
    const invD2r = invDr * invDr - invDi * invDi;
    const invD2i = 2.0 * invDr * invDi;

    const invSqrtPi = 0.5641895835477563;
    const re = 2.0 * (pr * invD2r - pi * invD2i) + invSqrtPi * invDr;
    const im = 2.0 * (pr * invD2i + pi * invD2r) + invSqrtPi * invDi;
    return { re, im };
  }

  function dopplerWidthEv(E0, Tk, Awr) {
    return Tk <= 0 ? 0.0 : Math.sqrt(4.0 * E0 * KB_EV_K * Tk / Awr);
  }

  function voigtPsiChi(xi, x) {
    if (!Number.isFinite(xi) || xi > 1.0e5) {
      const d = 1.0 + x * x;
      return { psi: 1.0 / d, chi: x / d };
    }
    const w = wofz(0.5 * xi * x, 0.5 * xi);
    const pref = 0.5 * Math.sqrt(Math.PI) * xi;
    return { psi: pref * w.re, chi: pref * w.im };
  }

  function slbwPoint(E, res, Tk, includeOneOverV) {
    const x = 2.0 * (E - res.E0) / res.gamma;
    const delta = dopplerWidthEv(res.E0, Tk, res.Awr);
    const xi = delta === 0 ? Infinity : res.gamma / delta;
    const { psi, chi } = voigtPsiChi(xi, x);
    const vf = includeOneOverV ? Math.sqrt(res.E0 / E) : 1.0;
    const sg = res.sigmaG0 * vf * psi;
    const ss = Math.max(res.sigma0 * (res.gn / res.gamma) * psi + res.intCoeff * chi + res.sigmaP, 0.0);
    return { sg, ss, st: sg + ss, psi, chi, delta };
  }

  function buildResonanceGrid(res, halfWidth, nCore, nWing) {
    const eLo = Math.max(1e-3, res.E0 - halfWidth);
    const eHi = res.E0 + halfWidth;
    const coreHw = Math.max(0.35, 25.0 * res.gamma);
    const pts = [];
    const s45 = Math.sinh(4.5);
    for (let i = 0; i < nCore; i++) {
      const u = -1.0 + (2.0 * i) / (nCore - 1);
      pts.push(res.E0 + coreHw * Math.sinh(4.5 * u) / s45);
    }
    const nHalf = Math.floor(nWing / 2);
    const rLeft = Math.log((res.E0 - eLo) / coreHw);
    const rRight = Math.log((eHi - res.E0) / coreHw);
    for (let i = 0; i < nHalf; i++) {
      const f = i / nHalf;
      pts.push(res.E0 - coreHw * Math.exp(rLeft * (1.0 - f)));
      pts.push(res.E0 + coreHw * Math.exp(rRight * ((i + 1) / nHalf)));
    }
    pts.sort((a, b) => a - b);
    const out = [];
    for (let i = 0; i < pts.length; i++) {
      if (pts[i] >= eLo && pts[i] <= eHi && (out.length === 0 || pts[i] - out[out.length - 1] > 1e-12)) {
        out.push(pts[i]);
      }
    }
    return out;
  }

  function integrateResonanceMetrics(res, Tk, sigmaB) {
    const hw = Math.max(4.0, res.E0 * 0.25);
    const E = buildResonanceGrid(res, hw, 401, 140);
    let area = 0.0;
    let iEff = 0.0;
    let iInf = 0.0;
    let prev = slbwPoint(E[0], res, Tk, true);
    for (let i = 1; i < E.length; i++) {
      const curr = slbwPoint(E[i], res, Tk, true);
      const dE = E[i] - E[i - 1];
      area += 0.5 * (prev.sg + curr.sg) * dE;
      const w0 = sigmaB / (prev.st + sigmaB);
      const w1 = sigmaB / (curr.st + sigmaB);
      iEff += 0.5 * (prev.sg * w0 / E[i - 1] + curr.sg * w1 / E[i]) * dE;
      iInf += 0.5 * (prev.sg / E[i - 1] + curr.sg / E[i]) * dE;
      prev = curr;
    }
    const peak = slbwPoint(res.E0, res, Tk, true).sg;
    const delta = dopplerWidthEv(res.E0, Tk, res.Awr);
    return { delta, peak, area, iEff, iInf };
  }

  // SEMF functions
  function semfComponents(Z, A) {
    const N = A - Z;
    const vol = SEMF_P.a_v * A;
    const surf = -SEMF_P.a_s * Math.pow(A, 2.0 / 3.0);
    const coul = -SEMF_P.a_c * Z * (Z - 1) / Math.pow(A, 1.0 / 3.0);
    const asym = -SEMF_P.a_a * Math.pow(A - 2 * Z, 2) / A;
    let pair = 0.0;
    if (Z % 2 === 0 && N % 2 === 0) pair = SEMF_P.a_p / Math.sqrt(A);
    else if (Z % 2 === 1 && N % 2 === 1) pair = -SEMF_P.a_p / Math.sqrt(A);
    const total = A <= 1 ? 0.0 : vol + surf + coul + asym + pair;
    return { vol, surf, coul, asym, pair, total, perNucleon: total / A };
  }

  function valleyZmin(A) {
    const num = 0.5 * A * (1.0 + (DELTA_N_MEV - DELTA_H1_MEV) / (4.0 * SEMF_P.a_a));
    const den = 1.0 + (SEMF_P.a_c / (4.0 * SEMF_P.a_a)) * Math.pow(A, 2.0 / 3.0);
    return num / den;
  }

  // Watt spectrum & bimodal yields
  const WATT_LIB = {
    "U-235": { a: 1.012, b: 2.249, nu: 2.437 },
    "Pu-239": { a: 1.036, b: 2.889, nu: 2.883 },
    "U-233": { a: 1.023, b: 2.573, nu: 2.495 },
    "Cf-252": { a: 1.025, b: 2.926, nu: 3.768 },
  };

  function wattNormC(p) {
    return 2.0 * Math.sqrt(Math.pow(p.a, 3) / (Math.PI * p.b)) * Math.exp(-p.b / (4.0 * p.a));
  }

  function wattVal(E, nuc) {
    const p = WATT_LIB[nuc];
    if (E <= 0) return 0.0;
    const C = wattNormC(p);
    const s = Math.sqrt(p.b * E);
    return 0.5 * C * (Math.exp(-p.a * E + s) - Math.exp(-p.a * E - s));
  }

  function wattMoments(nuc) {
    const p = WATT_LIB[nuc];
    const eBar = 1.5 / p.a + p.b / (4.0 * p.a * p.a);
    // Bisection for most probable E_p solving tanh(sqrt(b E)) = sqrt(b) / (2 a sqrt(E))
    let lo = 1e-4, hi = 5.0;
    for (let i = 0; i < 60; i++) {
      const mid = 0.5 * (lo + hi);
      const val = Math.tanh(Math.sqrt(p.b * mid)) - Math.sqrt(p.b) / (2.0 * p.a * Math.sqrt(mid));
      if (val < 0) lo = mid; else hi = mid;
    }
    return { eBar, eP: 0.5 * (lo + hi) };
  }

  function wattTail(Eth, nuc) {
    const eMax = 35.0;
    const n = 400;
    const h = (eMax - Eth) / n;
    let s = 0.5 * (wattVal(Eth, nuc) + wattVal(eMax, nuc));
    for (let i = 1; i < n; i++) s += wattVal(Eth + i * h, nuc);
    return Math.max(0.0, s * h);
  }

  function computeMassYield(nuc) {
    const As = [];
    const raw = [];
    let sum = 0.0;
    for (let A = 66; A <= 172; A++) {
      let v;
      if (nuc === "Pu-239") {
        v = 0.0410 * Math.exp(-0.5 * Math.pow((A - 96.5) / 4.8, 2))
          + 0.0430 * Math.exp(-0.5 * Math.pow((A - 103.0) / 4.1, 2))
          + 0.0430 * Math.exp(-0.5 * Math.pow((A - 135.5) / 4.1, 2))
          + 0.0410 * Math.exp(-0.5 * Math.pow((A - 142.0) / 4.8, 2))
          + 0.0028 * Math.exp(-0.5 * Math.pow((A - 87.0) / 4.5, 2))
          + 0.0028 * Math.exp(-0.5 * Math.pow((A - 151.5) / 4.5, 2))
          + 0.00038 * Math.exp(-0.5 * Math.pow((A - 119.0) / 6.0, 2));
      } else {
        v = 0.0440 * Math.exp(-0.5 * Math.pow((A - 91.6) / 3.95, 2))
          + 0.0455 * Math.exp(-0.5 * Math.pow((A - 98.4) / 3.70, 2))
          + 0.0455 * Math.exp(-0.5 * Math.pow((A - 135.2) / 3.70, 2))
          + 0.0440 * Math.exp(-0.5 * Math.pow((A - 142.0) / 3.95, 2))
          + 0.0020 * Math.exp(-0.5 * Math.pow((A - 83.5) / 3.8, 2))
          + 0.0020 * Math.exp(-0.5 * Math.pow((A - 150.1) / 3.8, 2))
          + 0.00011 * Math.exp(-0.5 * Math.pow((A - 116.8) / 5.2, 2));
      }
      As.push(A);
      raw.push(v);
      sum += v;
    }
    const Y = raw.map((v) => v * (2.0 / sum) * 100.0); // % per fission
    return { As, Y };
  }

  // Exact 2-group PWR condensation engine matching nucdata/condensation.py
  const COND_GRID = (function buildCondGrid() {
    const pts = [];
    const logMin = Math.log10(1.0e-4);
    const logMax = Math.log10(1.5e7);
    const nBase = 520;
    for (let i = 0; i < nBase; i++) {
      pts.push(Math.pow(10.0, logMin + (logMax - logMin) * (i / (nBase - 1))));
    }
    pts.push(0.625, 0.0253);
    const s42 = Math.sinh(4.2);
    for (const r of RESONANCES) {
      const span = Math.max(0.8, 0.06 * r.E0);
      for (let i = 0; i < 55; i++) {
        const u = -1.0 + (2.0 * i) / 54;
        const e = r.E0 + span * Math.sinh(4.2 * u) / s42;
        if (e > 1e-4 && e < 1.5e7) pts.push(e);
      }
    }
    pts.sort((a, b) => a - b);
    const out = [];
    for (let i = 0; i < pts.length; i++) {
      if (out.length === 0 || pts[i] - out[out.length - 1] > 1e-12) out.push(pts[i]);
    }
    return out;
  })();

  function condensePWR2G(enrWt, boronPpm, TfK) {
    const E = COND_GRID;
    const Npts = E.length;
    const TmK = 580.0;
    const rhoW = 0.712;
    const Tn = TmK + 45.0;
    const kT = KB_EV_K * Tn;
    const eJoin = 4.2 * kT;

    const phiRaw = new Float64Array(Npts);
    const phiEpi = new Float64Array(Npts);
    for (let i = 0; i < Npts; i++) {
      const e = E[i];
      const xTh = Math.min(e / kT, 500.0);
      const pTh = (e / (kT * kT)) * Math.exp(-xTh);
      const pEpi = 0.148 * (1.0 / (1.0 + Math.pow(eJoin / e, 4))) * Math.exp(-e / 4.5e5) / e;
      const pFast = 2.55 * wattVal(e * 1e-6, "U-235") * 1e-6;
      phiEpi[i] = pEpi;
      phiRaw[i] = pTh + pEpi + pFast;
    }
    let norm = 0.0;
    for (let i = 1; i < Npts; i++) norm += 0.5 * (phiRaw[i - 1] + phiRaw[i]) * (E[i] - E[i - 1]);
    const phi = new Float64Array(Npts);
    for (let i = 0; i < Npts; i++) {
      phi[i] = phiRaw[i] / norm;
      phiEpi[i] = phiEpi[i] / norm;
    }

    // U-238 0.0253 eV resonance contribution
    let resG0 = 0.0;
    for (const r of RESONANCES) resG0 += slbwPoint(0.0253, r, TfK, true).sg;
    const tailCoeff = Math.max(2.68 - resG0, 0.5);
    const dopplerUnres = 1.0 + 0.125 * Math.log(Math.max(TfK, 100.0) / 300.0);
    const sigmaB = 55.0;

    // Atom densities
    const AVOG = 6.02214076e23;
    const vFuel = 0.258, vMod = 0.654;
    const nU = (10.30 / 270.03) * AVOG;
    const w = enrWt / 100.0;
    const af235 = (w / 235.044) / (w / 235.044 + (1.0 - w) / 238.051);
    const N235 = vFuel * nU * af235;
    const N238 = vFuel * nU * (1.0 - af235);
    const nH2O = (rhoW / 18.015) * AVOG;
    const NH = vMod * 2.0 * nH2O;
    const NO = vFuel * 2.0 * nU + vMod * nH2O;
    const NB10 = vMod * (boronPpm * 1e-6 * rhoW / 10.811) * AVOG * 0.199;

    // Accumulate 2-group integrals directly
    let phi1 = 0, phi2 = 0;
    let sa1_235 = 0, sa2_235 = 0, nsf1_235 = 0, nsf2_235 = 0;
    let sa1_238 = 0, sa2_238 = 0, nsf1_238 = 0, nsf2_238 = 0;
    let sa1_H = 0, sa2_H = 0, sa1_O = 0, sa2_O = 0, sa1_B = 0, sa2_B = 0;
    let D1_int = 0, D2_int = 0;
    let idxCut = 0;
    let minCutDiff = Infinity;

    const evalPoint = (idx) => {
      const e = E[idx];
      const oov = Math.sqrt(0.0253 / e);
      const gCorr = 0.976 + 0.024 * Math.exp(-e / 0.08);
      const thCut = 1.0 / (1.0 + Math.pow(e / 0.80, 3));
      const epiEnv = (1.0 / (1.0 + Math.pow(0.80 / e, 3))) * Math.exp(-e / 2.2e4);
      const fastEnv = 1.0 / (1.0 + Math.pow(4.5e4 / e, 1.5));
      const u235sf = 585.1 * gCorr * oov * thCut + 110.0 * epiEnv * Math.pow(e, -0.58) + 1.25 * fastEnv;
      const u235sg = 98.7 * oov * thCut + 64.0 * epiEnv * Math.pow(e, -0.56) + 0.14 * fastEnv;
      const u235sa = u235sf + u235sg;
      const u235nu = 2.437 + 0.135 * e * 1e-6;

      let rg = 0, rsRes = 0;
      for (const r of RESONANCES) {
        const pt = slbwPoint(e, r, TfK, true);
        rg += pt.sg;
        rsRes += pt.ss - r.sigmaP;
      }
      const rt = rg + Math.max(RESONANCES[0].sigmaP + rsRes, 0.0);
      const rgEff = rg * (sigmaB / (rt + sigmaB));
      const smooth1v = tailCoeff * oov * Math.exp(-e / 5.0e3);
      const unresEnv = (1.0 / (1.0 + Math.pow(140.0 / e, 4))) * Math.exp(-e / 3.5e5);
      const unresG = 4.20 * dopplerUnres * unresEnv * Math.pow(e / 140.0, -0.38) + 0.10 / (1.0 + Math.pow(4.0e5 / e, 2));
      const u238sf = 0.54 / (1.0 + Math.exp(-(e * 1e-6 - 1.45) / 0.18));
      const u238sa = smooth1v + rgEff + unresG + u238sf;

      const hsa = 0.3326 * oov;
      const hss = 20.4 / (1.0 + Math.pow(e / 3.2e5, 0.90)) + 24.0 * Math.exp(-e / 0.12);
      const osa = 1.9e-4 * oov;
      const oss = 3.80 / (1.0 + Math.pow(e / 4.0e6, 1.2));
      const bsa = 3840.0 * oov;

      const muH = e >= 0.625 ? 2.0 / 3.0 : 0.34;
      const str = (N235 * u235sa + N238 * u238sa + NH * hsa + NO * osa + NB10 * bsa
        + (1.0 - muH) * NH * hss + (1.0 - 1.0 / 24.0) * NO * oss + (N235 + N238) * 9.0) * 1e-24 + 0.001;
      const De = 1.0 / (3.0 * str);
      return {
        p: phi[idx], u235sa, u235nsf: u235nu * u235sf,
        u238sa, u238nsf: 2.79 * u238sf, hsa, osa, bsa, De,
      };
    };

    let prev = evalPoint(0);
    for (let i = 0; i < Npts; i++) {
      const diff = Math.abs(E[i] - 0.625);
      if (diff < minCutDiff) { minCutDiff = diff; idxCut = i; }
    }
    for (let i = 1; i < Npts; i++) {
      const curr = evalPoint(i);
      const dE = E[i] - E[i - 1];
      const isFast = E[i - 1] >= 0.625 - 1e-9;
      const dp = 0.5 * (prev.p + curr.p) * dE;
      if (isFast) {
        phi1 += dp;
        sa1_235 += 0.5 * (prev.u235sa * prev.p + curr.u235sa * curr.p) * dE;
        nsf1_235 += 0.5 * (prev.u235nsf * prev.p + curr.u235nsf * curr.p) * dE;
        sa1_238 += 0.5 * (prev.u238sa * prev.p + curr.u238sa * curr.p) * dE;
        nsf1_238 += 0.5 * (prev.u238nsf * prev.p + curr.u238nsf * curr.p) * dE;
        sa1_H += 0.5 * (prev.hsa * prev.p + curr.hsa * curr.p) * dE;
        sa1_O += 0.5 * (prev.osa * prev.p + curr.osa * curr.p) * dE;
        sa1_B += 0.5 * (prev.bsa * prev.p + curr.bsa * curr.p) * dE;
        D1_int += 0.5 * (prev.De * prev.p + curr.De * curr.p) * dE;
      } else {
        phi2 += dp;
        sa2_235 += 0.5 * (prev.u235sa * prev.p + curr.u235sa * curr.p) * dE;
        nsf2_235 += 0.5 * (prev.u235nsf * prev.p + curr.u235nsf * curr.p) * dE;
        sa2_238 += 0.5 * (prev.u238sa * prev.p + curr.u238sa * curr.p) * dE;
        nsf2_238 += 0.5 * (prev.u238nsf * prev.p + curr.u238nsf * curr.p) * dE;
        sa2_H += 0.5 * (prev.hsa * prev.p + curr.hsa * curr.p) * dE;
        sa2_O += 0.5 * (prev.osa * prev.p + curr.osa * curr.p) * dE;
        sa2_B += 0.5 * (prev.bsa * prev.p + curr.bsa * curr.p) * dE;
        D2_int += 0.5 * (prev.De * prev.p + curr.De * curr.p) * dE;
      }
      prev = curr;
    }

    const fFuel = 0.86, fMod = 1.04;
    const Sa1 = (N235 * (sa1_235 / phi1) + N238 * (sa1_238 / phi1) + NH * (sa1_H / phi1) + NO * (sa1_O / phi1) + NB10 * (sa1_B / phi1)) * 1e-24 + 0.0005;
    const Sa2 = (fFuel * (N235 * (sa2_235 / phi2) + N238 * (sa2_238 / phi2)) + fMod * (NH * (sa2_H / phi2) + NO * (sa2_O / phi2) + NB10 * (sa2_B / phi2))) * 1e-24 + 0.0025;
    const nSf1 = (N235 * (nsf1_235 / phi1) + N238 * (nsf1_238 / phi1)) * 1e-24;
    const nSf2 = fFuel * (N235 * (nsf2_235 / phi2) + N238 * (nsf2_238 / phi2)) * 1e-24;
    const xiSs = (1.0 * NH * 20.4 + 0.120 * NO * 3.80) * 1e-24;
    const S12 = (xiSs * E[idxCut] * phiEpi[idxCut]) / phi1;
    const Sr1 = Sa1 + S12;
    const D1 = D1_int / phi1;
    const D2 = D2_int / phi2;
    const kInf = nSf1 / Sr1 + (S12 / Sr1) * (nSf2 / Sa2);
    return { D1, D2, Sa1, Sa2, S12, Sr1, nSf1, nSf2, kInf };
  }

  // =========================================================================
  // 3. STATE MANAGEMENT (LANGUAGE, THEME, TABS, ACTIVE CHAPTER)
  // =========================================================================
  function detectInitialLang() {
    const params = new URLSearchParams(window.location.search);
    const urlLang = params.get("lang");
    if (urlLang === "zh" || urlLang === "en") {
      try { localStorage.setItem("zephyr_lang", urlLang); } catch (_) {}
      return urlLang;
    }
    try {
      const saved = localStorage.getItem("zephyr_lang");
      if (saved === "zh" || saved === "en") return saved;
    } catch (_) {}
    return "en";
  }

  function detectInitialTheme() {
    try {
      const saved = localStorage.getItem("zephyr_theme");
      if (saved === "dark" || saved === "light") return saved;
    } catch (_) {}
    return "light";
  }

  const state = {
    lang: detectInitialLang(),
    theme: detectInitialTheme(),
    activeTab: "doppler",
    dopplerScale: "linear",
    activeChapterIdx: 0,
    searchQuery: "",
  };

  function t(key) {
    return (I18N[state.lang] && I18N[state.lang][key]) || I18N.en[key] || key;
  }

  function getThemeColors() {
    const cs = getComputedStyle(document.documentElement);
    return {
      bg: cs.getPropertyValue("--canvas-bg").trim() || "#ffffff",
      panel: cs.getPropertyValue("--canvas-panel").trim() || "#faf9f5",
      grid: cs.getPropertyValue("--canvas-grid").trim() || "#e6e3db",
      ink: cs.getPropertyValue("--ink").trim() || "#16181d",
      muted: cs.getPropertyValue("--ink-muted").trim() || "#525866",
      primary: cs.getPropertyValue("--primary").trim() || "#123b5d",
      secondary: cs.getPropertyValue("--secondary").trim() || "#9a3412",
      pine: cs.getPropertyValue("--pine").trim() || "#1f6e5c",
      indigo: cs.getPropertyValue("--indigo").trim() || "#5b4b8a",
      crimson: cs.getPropertyValue("--crimson").trim() || "#b91c1c",
    };
  }

  function setupHiDPICanvas(canvas) {
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const logicalW = canvas.width;
    const logicalH = canvas.height;
    const rect = canvas.getBoundingClientRect();
    const cssW = rect.width > 40 ? rect.width : logicalW;
    const cssH = cssW * (logicalH / logicalW);
    canvas.style.height = `${cssH}px`;
    const ctx = canvas.getContext("2d");
    // Render using intrinsic logical coordinate space at 1x or crisp scaled backing store
    if (canvas._dprApplied !== dpr) {
      canvas._baseW = canvas._baseW || logicalW;
      canvas._baseH = canvas._baseH || logicalH;
      canvas.width = Math.round(canvas._baseW * dpr);
      canvas.height = Math.round(canvas._baseH * dpr);
      canvas._dprApplied = dpr;
    }
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    return { ctx, W: canvas._baseW || logicalW, H: canvas._baseH || logicalH };
  }

  // =========================================================================
  // 4. TAB 1 RENDERING: VOIGT DOPPLER BROADENING LAB
  // =========================================================================
  function renderDopplerLab() {
    const resIdx = Number(document.getElementById("res-select").value) || 0;
    const res = RESONANCES[resIdx];
    const Tf = Number(document.getElementById("doppler-temp").value);
    const sigmaB = Number(document.getElementById("doppler-sb").value);

    document.getElementById("doppler-temp-val").textContent = `${Tf} K`;
    document.getElementById("doppler-sb-val").textContent = `${sigmaB} b`;

    document.getElementById("res-meta-e0").textContent = `${res.E0.toFixed(3)} eV`;
    document.getElementById("res-meta-gamma").textContent = `${(res.gamma * 1000).toFixed(3)} meV`;
    document.getElementById("res-meta-sig0").textContent = `${res.sigmaG0.toLocaleString("en-US", { maximumFractionDigits: 1 })} b`;
    document.getElementById("res-meta-area").textContent = `${res.exactArea.toFixed(2)} b·eV`;

    const m = integrateResonanceMetrics(res, Tf, sigmaB);
    document.getElementById("kpi-delta").textContent = `${m.delta.toFixed(4)} eV`;
    document.getElementById("kpi-peak").textContent = `${m.peak.toLocaleString("en-US", { maximumFractionDigits: 1 })} b`;
    document.getElementById("kpi-area").textContent = `${m.area.toFixed(2)} b·eV`;
    document.getElementById("kpi-ieff").textContent = `${m.iEff.toFixed(3)} b`;
    document.getElementById("kpi-iinf").textContent = `${m.iInf.toFixed(1)} b`;

    drawDopplerMainCanvas(res, Tf, sigmaB);
    drawDopplerIeffCanvas(res, Tf, sigmaB);
  }

  function drawDopplerMainCanvas(res, Tf, sigmaB) {
    const { ctx, W, H } = setupHiDPICanvas(document.getElementById("canvas-doppler-main"));
    const C = getThemeColors();
    ctx.fillStyle = C.bg;
    ctx.fillRect(0, 0, W, H);

    const pad = { l: 74, r: 24, t: 24, b: 48 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;

    ctx.fillStyle = C.panel;
    ctx.fillRect(pad.l, pad.t, pw, ph);

    const eMin = res.E0 - res.hw;
    const eMax = res.E0 + res.hw;
    const isLog = state.dopplerScale === "log";
    const peak300 = slbwPoint(res.E0, res, 300.0, true).sg;
    const yMaxLin = Math.ceil((peak300 * 1.15) / 500) * 500;
    const yMinLog = 0.5;
    const yMaxLog = Math.pow(10, Math.ceil(Math.log10(res.sigmaG0 * 1.3)));

    const xMap = (e) => pad.l + ((e - eMin) / (eMax - eMin)) * pw;
    const yMap = (v) => {
      if (isLog) {
        const lv = Math.log10(Math.max(v, yMinLog));
        return pad.t + ph - ((lv - Math.log10(yMinLog)) / (Math.log10(yMaxLog) - Math.log10(yMinLog))) * ph;
      }
      return pad.t + ph - (Math.min(v, yMaxLin) / yMaxLin) * ph;
    };

    // Grid & ticks
    ctx.strokeStyle = C.grid;
    ctx.lineWidth = 1;
    ctx.fillStyle = C.muted;
    ctx.font = "11px Consolas, monospace";

    if (isLog) {
      for (let d = 0; d <= 5; d++) {
        const yv = Math.pow(10, d);
        if (yv < yMinLog || yv > yMaxLog) continue;
        const yp = yMap(yv);
        ctx.beginPath(); ctx.moveTo(pad.l, yp); ctx.lineTo(pad.l + pw, yp); ctx.stroke();
        ctx.textAlign = "right";
        ctx.fillText(d === 0 ? "1" : `10^${d}`, pad.l - 8, yp + 4);
      }
    } else {
      for (let i = 0; i <= 5; i++) {
        const yv = (yMaxLin * i) / 5;
        const yp = yMap(yv);
        ctx.beginPath(); ctx.moveTo(pad.l, yp); ctx.lineTo(pad.l + pw, yp); ctx.stroke();
        ctx.textAlign = "right";
        ctx.fillText(Math.round(yv).toString(), pad.l - 8, yp + 4);
      }
    }

    for (let i = 0; i <= 6; i++) {
      const ev = eMin + ((eMax - eMin) * i) / 6;
      const xp = xMap(ev);
      ctx.beginPath(); ctx.moveTo(xp, pad.t); ctx.lineTo(xp, pad.t + ph); ctx.stroke();
      ctx.textAlign = "center";
      ctx.fillText(ev.toFixed(2), xp, pad.t + ph + 16);
    }

    // Build curve points
    const N = 420;
    const Es = new Float64Array(N);
    const y0 = new Float64Array(N);
    const y300 = new Float64Array(N);
    const yT = new Float64Array(N);
    const ySh = new Float64Array(N);
    for (let i = 0; i < N; i++) {
      const e = eMin + ((eMax - eMin) * i) / (N - 1);
      Es[i] = e;
      y0[i] = slbwPoint(e, res, 0.0, true).sg;
      y300[i] = slbwPoint(e, res, 300.0, true).sg;
      const cur = slbwPoint(e, res, Tf, true);
      yT[i] = cur.sg;
      ySh[i] = cur.sg * (sigmaB / (cur.st + sigmaB)) * (isLog ? 1.0 : 15.0);
    }

    function strokeSeries(arr, color, width, dash) {
      ctx.save();
      ctx.beginPath();
      ctx.rect(pad.l, pad.t, pw, ph);
      ctx.clip();
      ctx.strokeStyle = color;
      ctx.lineWidth = width;
      ctx.setLineDash(dash || []);
      ctx.beginPath();
      for (let i = 0; i < N; i++) {
        const px = xMap(Es[i]);
        const py = yMap(arr[i]);
        if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
      }
      ctx.stroke();
      ctx.restore();
    }

    // Shaded area under self-shielded curve
    ctx.save();
    ctx.beginPath();
    ctx.rect(pad.l, pad.t, pw, ph);
    ctx.clip();
    ctx.fillStyle = C.pine;
    ctx.globalAlpha = 0.16;
    ctx.beginPath();
    ctx.moveTo(xMap(Es[0]), pad.t + ph);
    for (let i = 0; i < N; i++) ctx.lineTo(xMap(Es[i]), yMap(ySh[i]));
    ctx.lineTo(xMap(Es[N - 1]), pad.t + ph);
    ctx.closePath();
    ctx.fill();
    ctx.restore();

    strokeSeries(y0, C.muted, 1.3, [5, 4]);
    strokeSeries(y300, C.primary, 1.7, [3, 3]);
    strokeSeries(yT, C.secondary, 2.5, []);
    strokeSeries(ySh, C.pine, 1.5, []);

    // Frame & labels
    ctx.strokeStyle = C.ink;
    ctx.lineWidth = 1.1;
    ctx.strokeRect(pad.l, pad.t, pw, ph);

    ctx.fillStyle = C.ink;
    ctx.font = "600 12px Inter, Segoe UI, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(t("canvas.energyEv"), pad.l + pw / 2, H - 10);

    ctx.save();
    ctx.translate(18, pad.t + ph / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText(isLog ? t("canvas.sigmaGLog") : t("canvas.sigmaG"), 0, 0);
    ctx.restore();

    // Legend box
    const lx = pad.l + 12, ly = pad.t + 10, lw = 248, lh = 86;
    ctx.fillStyle = C.bg;
    ctx.globalAlpha = 0.94;
    ctx.fillRect(lx, ly, lw, lh);
    ctx.globalAlpha = 1.0;
    ctx.strokeStyle = C.grid;
    ctx.strokeRect(lx, ly, lw, lh);

    const items = [
      { col: C.muted, dash: [5, 4], w: 1.4, text: `${t("canvas.leg0K")} (${Math.round(res.sigmaG0)} b)` },
      { col: C.primary, dash: [3, 3], w: 1.8, text: t("canvas.leg300K") },
      { col: C.secondary, dash: [], w: 2.5, text: `${t("canvas.legCurrT")} (${Tf} K)` },
      { col: C.pine, dash: [], w: 1.6, text: t("canvas.legShield") },
    ];
    ctx.font = "11.5px Inter, Segoe UI, sans-serif";
    ctx.textAlign = "left";
    items.forEach((it, idx) => {
      const yy = ly + 17 + idx * 19;
      ctx.strokeStyle = it.col;
      ctx.lineWidth = it.w;
      ctx.setLineDash(it.dash);
      ctx.beginPath(); ctx.moveTo(lx + 10, yy); ctx.lineTo(lx + 34, yy); ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = C.ink;
      ctx.fillText(it.text, lx + 42, yy + 4);
    });
  }

  function drawDopplerIeffCanvas(res, Tf, sigmaB) {
    const { ctx, W, H } = setupHiDPICanvas(document.getElementById("canvas-doppler-ieff"));
    const C = getThemeColors();
    ctx.fillStyle = C.bg;
    ctx.fillRect(0, 0, W, H);

    const pad = { l: 74, r: 24, t: 20, b: 44 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;
    ctx.fillStyle = C.panel;
    ctx.fillRect(pad.l, pad.t, pw, ph);

    const temps = [300, 500, 700, 900, 1100, 1300, 1500, 1800];
    const pts = temps.map((tk) => ({ sq: Math.sqrt(tk), ieff: integrateResonanceMetrics(res, tk, sigmaB).iEff }));
    const currSq = Math.sqrt(Tf);
    const currIeff = integrateResonanceMetrics(res, Tf, sigmaB).iEff;

    const minY = Math.min(...pts.map((p) => p.ieff)) * 0.96;
    const maxY = Math.max(...pts.map((p) => p.ieff)) * 1.04;
    const xMap = (sq) => pad.l + ((sq - 16.0) / (44.0 - 16.0)) * pw;
    const yMap = (v) => pad.t + ph - ((v - minY) / (maxY - minY)) * ph;

    ctx.strokeStyle = C.grid;
    ctx.lineWidth = 1;
    ctx.fillStyle = C.muted;
    ctx.font = "11px Consolas, monospace";
    for (let i = 0; i <= 4; i++) {
      const yv = minY + ((maxY - minY) * i) / 4;
      const yp = yMap(yv);
      ctx.beginPath(); ctx.moveTo(pad.l, yp); ctx.lineTo(pad.l + pw, yp); ctx.stroke();
      ctx.textAlign = "right";
      ctx.fillText(yv.toFixed(2), pad.l - 8, yp + 4);
    }
    for (const sv of [20, 25, 30, 35, 40]) {
      const xp = xMap(sv);
      ctx.beginPath(); ctx.moveTo(xp, pad.t); ctx.lineTo(xp, pad.t + ph); ctx.stroke();
      ctx.textAlign = "center";
      ctx.fillText(`${sv} (${sv * sv} K)`, xp, pad.t + ph + 16);
    }

    // Curve
    ctx.strokeStyle = C.primary;
    ctx.lineWidth = 2.3;
    ctx.beginPath();
    pts.forEach((p, idx) => {
      const px = xMap(p.sq), py = yMap(p.ieff);
      if (idx === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    });
    ctx.stroke();

    pts.forEach((p) => {
      ctx.fillStyle = C.primary;
      ctx.beginPath(); ctx.arc(xMap(p.sq), yMap(p.ieff), 3.3, 0, Math.PI * 2); ctx.fill();
    });

    // Active point crosshair
    const cx = xMap(currSq), cy = yMap(currIeff);
    ctx.strokeStyle = C.secondary;
    ctx.setLineDash([4, 3]);
    ctx.lineWidth = 1.2;
    ctx.beginPath(); ctx.moveTo(cx, pad.t + ph); ctx.lineTo(cx, cy); ctx.lineTo(pad.l, cy); ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = C.secondary;
    ctx.beginPath(); ctx.arc(cx, cy, 5.5, 0, Math.PI * 2); ctx.fill();

    ctx.fillStyle = C.secondary;
    ctx.font = "600 11.5px Consolas, monospace";
    ctx.textAlign = "left";
    ctx.fillText(`T_f = ${Tf} K  |  I_eff = ${currIeff.toFixed(3)} b  |  ${t("canvas.ieffSlope")}`, pad.l + 14, pad.t + 20);

    ctx.strokeStyle = C.ink;
    ctx.lineWidth = 1.1;
    ctx.strokeRect(pad.l, pad.t, pw, ph);

    ctx.fillStyle = C.ink;
    ctx.font = "600 12px Inter, Segoe UI, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(t("canvas.sqrtT"), pad.l + pw / 2, H - 8);

    ctx.save();
    ctx.translate(18, pad.t + ph / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText(t("canvas.ieffAxis"), 0, 0);
    ctx.restore();
  }

  // =========================================================================
  // 5. TAB 2 RENDERING: SEMF, WATT FISSION & 2-GROUP CONDENSATION LAB
  // =========================================================================
  const AME_LIST = (BUNDLE.physicsReference && BUNDLE.physicsReference.ame2020) || [];
  const AME_MAP = new Map();
  AME_LIST.forEach((n) => AME_MAP.set(`${n.Z},${n.A}`, n));

  function renderSemfPanel() {
    const zSlider = document.getElementById("semf-z");
    const aSlider = document.getElementById("semf-a");
    let Z = Number(zSlider.value);
    let A = Number(aSlider.value);
    if (A < Z) {
      A = Z;
      aSlider.value = String(A);
    }
    document.getElementById("semf-z-val").textContent = String(Z);
    document.getElementById("semf-a-val").textContent = String(A);

    const s = semfComponents(Z, A);
    const zMin = valleyZmin(A);
    document.getElementById("semf-t-vol").textContent = `+${s.vol.toFixed(2)} MeV`;
    document.getElementById("semf-t-surf").textContent = `${s.surf.toFixed(2)} MeV`;
    document.getElementById("semf-t-coul").textContent = `${s.coul.toFixed(2)} MeV`;
    document.getElementById("semf-t-asym").textContent = `${s.asym.toFixed(2)} MeV`;
    document.getElementById("semf-t-pair").textContent = `${s.pair >= 0 ? "+" : ""}${s.pair.toFixed(3)} MeV`;
    document.getElementById("semf-t-zmin").textContent = zMin.toFixed(2);

    const ame = AME_MAP.get(`${Z},${A}`);
    document.getElementById("semf-kpi-nuc").textContent = ame ? ame.symbol : `(Z=${Z}, A=${A})`;
    document.getElementById("semf-kpi-semfba").textContent = s.perNucleon.toFixed(4);
    const noteEl = document.getElementById("semf-nuclide-note");

    if (ame) {
      document.getElementById("semf-kpi-ameba").textContent = ame.binding_per_nucleon_mev.toFixed(4);
      const resSign = ame.shell_residual_mev >= 0 ? "+" : "";
      document.getElementById("semf-kpi-res").textContent = `${resSign}${ame.shell_residual_mev.toFixed(3)} MeV`;
      const desc = state.lang === "zh" ? ame.note_zh : ame.note_en;
      const magicStr = (MAGIC.has(Z) || MAGIC.has(A - Z))
        ? ` · <strong>${t("semf.magicBadge")}</strong> (Z=${Z}, N=${A - Z})`
        : "";
      noteEl.innerHTML = `<strong>${ame.symbol}</strong> (${t("semf.halfLife")}: ${ame.half_life} · ${t("semf.decayMode")}: ${ame.decay_mode}${magicStr}) — ${desc}`;
    } else {
      document.getElementById("semf-kpi-ameba").textContent = "—";
      document.getElementById("semf-kpi-res").textContent = "—";
      noteEl.textContent = t("semf.notInSubset");
    }

    drawSemfCanvas(Z, A, s.perNucleon, ame);
  }

  function drawSemfCanvas(Z, A, semfBA, ame) {
    const { ctx, W, H } = setupHiDPICanvas(document.getElementById("canvas-semf"));
    const C = getThemeColors();
    ctx.fillStyle = C.bg;
    ctx.fillRect(0, 0, W, H);

    const pad = { l: 64, r: 22, t: 20, b: 44 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;
    ctx.fillStyle = C.panel;
    ctx.fillRect(pad.l, pad.t, pw, ph);

    const xMap = (a) => pad.l + (a / 252) * pw;
    const yMap = (ba) => pad.t + ph - (Math.max(0, Math.min(9.5, ba)) / 9.5) * ph;

    ctx.strokeStyle = C.grid;
    ctx.lineWidth = 1;
    ctx.fillStyle = C.muted;
    ctx.font = "11px Consolas, monospace";
    for (const yv of [2, 4, 6, 7, 8, 9]) {
      const yp = yMap(yv);
      ctx.beginPath(); ctx.moveTo(pad.l, yp); ctx.lineTo(pad.l + pw, yp); ctx.stroke();
      ctx.textAlign = "right";
      ctx.fillText(`${yv}.0`, pad.l - 7, yp + 4);
    }
    for (let av = 0; av <= 250; av += 50) {
      const xp = xMap(av);
      ctx.beginPath(); ctx.moveTo(xp, pad.t); ctx.lineTo(xp, pad.t + ph); ctx.stroke();
      ctx.textAlign = "center";
      ctx.fillText(String(av), xp, pad.t + ph + 16);
    }

    // Smooth SEMF curve along valley of stability
    ctx.strokeStyle = C.primary;
    ctx.lineWidth = 2.2;
    ctx.beginPath();
    for (let a = 4; a <= 246; a++) {
      const zOpt = Math.round(valleyZmin(a));
      const ba = semfComponents(zOpt, a).perNucleon;
      const px = xMap(a), py = yMap(ba);
      if (a === 4) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    }
    ctx.stroke();

    // AME2020 points
    AME_LIST.forEach((n) => {
      if (n.A < 2) return;
      ctx.fillStyle = n.doubly_magic ? C.secondary : C.pine;
      ctx.globalAlpha = n.doubly_magic ? 0.95 : 0.65;
      ctx.beginPath();
      ctx.arc(xMap(n.A), yMap(n.binding_per_nucleon_mev), n.doubly_magic ? 4.0 : 2.6, 0, Math.PI * 2);
      ctx.fill();
    });
    ctx.globalAlpha = 1.0;

    // Highlight selected (Z, A)
    const ySel = ame ? ame.binding_per_nucleon_mev : semfBA;
    const cx = xMap(A), cy = yMap(ySel);
    ctx.strokeStyle = C.crimson;
    ctx.setLineDash([4, 3]);
    ctx.lineWidth = 1.2;
    ctx.beginPath(); ctx.moveTo(cx, pad.t + ph); ctx.lineTo(cx, cy); ctx.lineTo(pad.l, cy); ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = C.crimson;
    ctx.beginPath(); ctx.arc(cx, cy, 5.5, 0, Math.PI * 2); ctx.fill();

    ctx.strokeStyle = C.ink;
    ctx.lineWidth = 1.1;
    ctx.strokeRect(pad.l, pad.t, pw, ph);

    ctx.fillStyle = C.ink;
    ctx.font = "600 12px Inter, Segoe UI, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(t("canvas.massA"), pad.l + pw / 2, H - 8);
    ctx.save();
    ctx.translate(16, pad.t + ph / 2);
    ctx.rotate(-Math.PI / 2);
    ctx.fillText(t("canvas.baAxis"), 0, 0);
    ctx.restore();

    // Compact legend bottom-right
    const lx = pad.l + pw - 210, ly = pad.t + ph - 66;
    ctx.fillStyle = C.bg;
    ctx.fillRect(lx, ly, 200, 58);
    ctx.strokeStyle = C.grid;
    ctx.strokeRect(lx, ly, 200, 58);
    ctx.font = "11px Inter, Segoe UI, sans-serif";
    ctx.textAlign = "left";
    ctx.strokeStyle = C.primary; ctx.lineWidth = 2.2;
    ctx.beginPath(); ctx.moveTo(lx + 10, ly + 15); ctx.lineTo(lx + 30, ly + 15); ctx.stroke();
    ctx.fillStyle = C.ink; ctx.fillText(t("canvas.semfCurve"), lx + 36, ly + 19);
    ctx.fillStyle = C.pine; ctx.beginPath(); ctx.arc(lx + 20, ly + 33, 3.2, 0, Math.PI * 2); ctx.fill();
    ctx.fillStyle = C.ink; ctx.fillText(t("canvas.ameDots"), lx + 36, ly + 37);
    ctx.fillStyle = C.crimson; ctx.beginPath(); ctx.arc(lx + 20, ly + 49, 4.0, 0, Math.PI * 2); ctx.fill();
    ctx.fillStyle = C.ink; ctx.fillText(t("canvas.selectedPoint"), lx + 36, ly + 53);
  }

  function renderWattAndYieldsPanel() {
    const nuc = document.getElementById("watt-nuc").value;
    const eth = Number(document.getElementById("watt-eth").value);
    document.getElementById("watt-eth-val").textContent = `${eth.toFixed(2)} MeV`;

    const mom = wattMoments(nuc);
    const tail = wattTail(eth, nuc) * 100.0;
    document.getElementById("watt-kpi-ebar").textContent = `${mom.eBar.toFixed(3)} MeV`;
    document.getElementById("watt-kpi-ep").textContent = `${mom.eP.toFixed(3)} MeV`;
    document.getElementById("watt-kpi-tail").textContent = tail < 0.01 ? `${tail.toExponential(2)}%` : `${tail.toFixed(3)}%`;

    drawWattCanvas(nuc, eth);
    drawYieldsCanvas(nuc);
  }

  function drawWattCanvas(nuc, eth) {
    const { ctx, W, H } = setupHiDPICanvas(document.getElementById("canvas-watt"));
    const C = getThemeColors();
    ctx.fillStyle = C.bg;
    ctx.fillRect(0, 0, W, H);
    const pad = { l: 58, r: 18, t: 18, b: 42 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;
    ctx.fillStyle = C.panel;
    ctx.fillRect(pad.l, pad.t, pw, ph);

    const xMap = (e) => pad.l + (e / 14.0) * pw;
    const yMap = (v) => pad.t + ph - (v / 0.40) * ph;

    ctx.strokeStyle = C.grid; ctx.lineWidth = 1;
    ctx.fillStyle = C.muted; ctx.font = "10.5px Consolas, monospace";
    for (const yv of [0, 0.1, 0.2, 0.3, 0.4]) {
      const yp = yMap(yv);
      ctx.beginPath(); ctx.moveTo(pad.l, yp); ctx.lineTo(pad.l + pw, yp); ctx.stroke();
      ctx.textAlign = "right"; ctx.fillText(yv.toFixed(1), pad.l - 6, yp + 4);
    }
    for (let ev = 0; ev <= 14; ev += 2) {
      const xp = xMap(ev);
      ctx.beginPath(); ctx.moveTo(xp, pad.t); ctx.lineTo(xp, pad.t + ph); ctx.stroke();
      ctx.textAlign = "center"; ctx.fillText(String(ev), xp, pad.t + ph + 15);
    }

    // Shaded tail E >= eth
    ctx.fillStyle = C.secondary;
    ctx.globalAlpha = 0.28;
    ctx.beginPath();
    ctx.moveTo(xMap(eth), pad.t + ph);
    for (let i = 0; i <= 100; i++) {
      const e = eth + ((14.0 - eth) * i) / 100;
      ctx.lineTo(xMap(e), yMap(wattVal(e, nuc)));
    }
    ctx.lineTo(xMap(14.0), pad.t + ph);
    ctx.closePath();
    ctx.fill();
    ctx.globalAlpha = 1.0;

    // Curve
    ctx.strokeStyle = C.primary;
    ctx.lineWidth = 2.3;
    ctx.beginPath();
    for (let i = 0; i <= 240; i++) {
      const e = (14.0 * i) / 240;
      const px = xMap(e), py = yMap(wattVal(e, nuc));
      if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
    }
    ctx.stroke();

    // Threshold vertical line
    ctx.strokeStyle = C.crimson;
    ctx.setLineDash([4, 3]);
    ctx.lineWidth = 1.3;
    ctx.beginPath(); ctx.moveTo(xMap(eth), pad.t); ctx.lineTo(xMap(eth), pad.t + ph); ctx.stroke();
    ctx.setLineDash([]);

    ctx.strokeStyle = C.ink; ctx.lineWidth = 1.1;
    ctx.strokeRect(pad.l, pad.t, pw, ph);
    ctx.fillStyle = C.ink; ctx.font = "600 11.5px Inter, Segoe UI, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(t("canvas.wattE"), pad.l + pw / 2, H - 8);
    ctx.save(); ctx.translate(15, pad.t + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.fillText(t("canvas.wattChi"), 0, 0); ctx.restore();
  }

  function drawYieldsCanvas(activeNuc) {
    const { ctx, W, H } = setupHiDPICanvas(document.getElementById("canvas-yields"));
    const C = getThemeColors();
    ctx.fillStyle = C.bg;
    ctx.fillRect(0, 0, W, H);
    const pad = { l: 58, r: 18, t: 18, b: 42 };
    const pw = W - pad.l - pad.r;
    const ph = H - pad.t - pad.b;
    ctx.fillStyle = C.panel;
    ctx.fillRect(pad.l, pad.t, pw, ph);

    const xMap = (a) => pad.l + ((a - 70) / (168 - 70)) * pw;
    const yMap = (yPct) => {
      const lv = Math.log10(Math.max(yPct, 0.01));
      return pad.t + ph - ((lv - Math.log10(0.01)) / (Math.log10(12.0) - Math.log10(0.01))) * ph;
    };

    // Shell anchor band A=130..136
    ctx.fillStyle = C.secondary;
    ctx.globalAlpha = 0.12;
    ctx.fillRect(xMap(130), pad.t, xMap(136) - xMap(130), ph);
    ctx.globalAlpha = 1.0;

    ctx.strokeStyle = C.grid; ctx.lineWidth = 1;
    ctx.fillStyle = C.muted; ctx.font = "10.5px Consolas, monospace";
    for (const yv of [0.01, 0.1, 1.0, 10.0]) {
      const yp = yMap(yv);
      ctx.beginPath(); ctx.moveTo(pad.l, yp); ctx.lineTo(pad.l + pw, yp); ctx.stroke();
      ctx.textAlign = "right"; ctx.fillText(`${yv}%`, pad.l - 6, yp + 4);
    }
    for (const av of [80, 95, 110, 125, 140, 155]) {
      const xp = xMap(av);
      ctx.beginPath(); ctx.moveTo(xp, pad.t); ctx.lineTo(xp, pad.t + ph); ctx.stroke();
      ctx.textAlign = "center"; ctx.fillText(String(av), xp, pad.t + ph + 15);
    }

    const u235 = computeMassYield("U-235");
    const pu239 = computeMassYield("Pu-239");

    function plotY(obj, col, dash, w) {
      ctx.save();
      ctx.beginPath(); ctx.rect(pad.l, pad.t, pw, ph); ctx.clip();
      ctx.strokeStyle = col; ctx.lineWidth = w; ctx.setLineDash(dash);
      ctx.beginPath();
      let started = false;
      for (let i = 0; i < obj.As.length; i++) {
        const a = obj.As[i], y = obj.Y[i];
        if (a < 70 || a > 168 || y < 0.008) continue;
        const px = xMap(a), py = yMap(y);
        if (!started) { ctx.moveTo(px, py); started = true; } else ctx.lineTo(px, py);
      }
      ctx.stroke();
      ctx.restore();
    }

    plotY(u235, C.primary, [], activeNuc === "Pu-239" ? 1.8 : 2.5);
    plotY(pu239, C.secondary, [6, 3], activeNuc === "Pu-239" ? 2.6 : 1.8);

    ctx.fillStyle = C.secondary;
    ctx.font = "600 10.5px Inter, Segoe UI, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(t("canvas.shellAnchor"), xMap(133), pad.t + 16);

    // Legend
    const lx = pad.l + 12, ly = pad.t + ph - 52;
    ctx.fillStyle = C.bg; ctx.fillRect(lx, ly, 165, 44);
    ctx.strokeStyle = C.grid; ctx.strokeRect(lx, ly, 165, 44);
    ctx.font = "11px Inter, Segoe UI, sans-serif"; ctx.textAlign = "left";
    ctx.strokeStyle = C.primary; ctx.lineWidth = 2.3; ctx.beginPath(); ctx.moveTo(lx + 8, ly + 14); ctx.lineTo(lx + 28, ly + 14); ctx.stroke();
    ctx.fillStyle = C.ink; ctx.fillText("²³⁵U(n_th, f)", lx + 34, ly + 18);
    ctx.strokeStyle = C.secondary; ctx.lineWidth = 2.0; ctx.setLineDash([5, 3]);
    ctx.beginPath(); ctx.moveTo(lx + 8, ly + 32); ctx.lineTo(lx + 28, ly + 32); ctx.stroke();
    ctx.setLineDash([]);
    ctx.fillStyle = C.ink; ctx.fillText("²³⁹Pu(n_th, f)", lx + 34, ly + 36);

    ctx.strokeStyle = C.ink; ctx.lineWidth = 1.1;
    ctx.strokeRect(pad.l, pad.t, pw, ph);
    ctx.fillStyle = C.ink; ctx.font = "600 11.5px Inter, Segoe UI, sans-serif";
    ctx.textAlign = "center";
    ctx.fillText(t("canvas.yieldA"), pad.l + pw / 2, H - 8);
    ctx.save(); ctx.translate(15, pad.t + ph / 2); ctx.rotate(-Math.PI / 2);
    ctx.fillText(t("canvas.yieldY"), 0, 0); ctx.restore();
  }

  function renderCondensationPanel() {
    const enr = Number(document.getElementById("cond-enr").value);
    const bor = Number(document.getElementById("cond-bor").value);
    const tf = Number(document.getElementById("cond-tf").value);
    document.getElementById("cond-enr-val").textContent = `${enr.toFixed(1)}%`;
    document.getElementById("cond-bor-val").textContent = `${bor} ppm`;
    document.getElementById("cond-tf-val").textContent = `${tf} K`;

    const k2 = condensePWR2G(enr, bor, tf);
    const kLo = condensePWR2G(enr, bor, Math.max(300, tf - 150));
    const kHi = condensePWR2G(enr, bor, tf + 150);
    const dT = (tf + 150) - Math.max(300, tf - 150);
    const alphaD = ((kHi.kInf - kLo.kInf) / (k2.kInf * dT)) * 1.0e5;

    document.getElementById("cond-kpi-d").textContent = `${k2.D1.toFixed(3)} / ${k2.D2.toFixed(3)}`;
    document.getElementById("cond-kpi-sa").textContent = `${k2.Sa1.toFixed(5)} / ${k2.Sa2.toFixed(5)}`;
    document.getElementById("cond-kpi-s12").textContent = `${k2.S12.toFixed(5)} / ${k2.Sr1.toFixed(5)}`;
    document.getElementById("cond-kpi-nsf").textContent = `${k2.nSf1.toFixed(5)} / ${k2.nSf2.toFixed(5)}`;
    document.getElementById("cond-kpi-kinf").textContent = k2.kInf.toFixed(4);
    document.getElementById("cond-kpi-alphad").textContent = `${alphaD.toFixed(2)}`;
  }

  // =========================================================================
  // 6. TAB 3 RENDERING: 8-CHAPTER BILINGUAL MONOGRAPH READER (MATH-PROTECTED)
  // =========================================================================
  function parseMarkdownWithProtectedMath(mdText) {
    const tokens = [];
    let idx = 0;

    // Protect fenced code blocks first so $ inside code is untouched
    let protectedText = mdText.replace(/```[\s\S]*?```/g, (m) => {
      const key = `ZZCODEBLOCK${idx++}ZZ`;
      tokens.push({ key, val: m });
      return key;
    });

    // Protect display math $$...$$ BEFORE marked.parse() so underscores never become <em>
    protectedText = protectedText.replace(/\$\$[\s\S]+?\$\$/g, (m) => {
      const key = `ZZDISPLAYMATH${idx++}ZZ`;
      tokens.push({ key, val: m });
      return key;
    });

    // Protect inline math $...$ (avoiding escaped \$ and currency like $100)
    protectedText = protectedText.replace(/(?<!\\)\$(?!\s)([^$\n]+?)(?<!\s)\$/g, (m) => {
      const key = `ZZINLINEMATH${idx++}ZZ`;
      tokens.push({ key, val: m });
      return key;
    });

    let html = window.marked ? window.marked.parse(protectedText, { gfm: true, breaks: false }) : protectedText;

    // Restore tokens in reverse order
    for (let i = tokens.length - 1; i >= 0; i--) {
      const { key, val } = tokens[i];
      html = html.split(key).join(val);
    }
    return html;
  }

  function renderChapterList() {
    const listEl = document.getElementById("chapter-list");
    const q = state.searchQuery.trim().toLowerCase();
    const monographs = BUNDLE.monographs || [];
    listEl.innerHTML = "";

    let shown = 0;
    monographs.forEach((ch, idx) => {
      const shortName = state.lang === "zh" ? ch.shortZh : ch.shortEn;
      const tag = state.lang === "zh" ? ch.tagZh : ch.tagEn;
      const body = state.lang === "zh" ? ch.mdZh : ch.mdEn;
      if (q && !shortName.toLowerCase().includes(q) && !tag.toLowerCase().includes(q) && !body.toLowerCase().includes(q)) {
        return;
      }
      shown++;
      const li = document.createElement("li");
      li.className = "chapter-item";
      const btn = document.createElement("button");
      btn.type = "button";
      if (idx === state.activeChapterIdx) btn.className = "active";
      btn.innerHTML = `<span class="chapter-name">${shortName}</span><span class="chapter-tag">${tag}</span>`;
      btn.addEventListener("click", () => {
        state.activeChapterIdx = idx;
        renderChapterList();
        renderActiveMonograph();
      });
      li.appendChild(btn);
      listEl.appendChild(li);
    });

    if (shown === 0) {
      const li = document.createElement("li");
      li.style.padding = "10px";
      li.style.color = "var(--ink-muted)";
      li.style.fontSize = "13px";
      li.textContent = t("reader.noMatch");
      listEl.appendChild(li);
    }
  }

  function renderActiveMonograph() {
    const monographs = BUNDLE.monographs || [];
    if (!monographs.length) return;
    const ch = monographs[state.activeChapterIdx] || monographs[0];
    const md = state.lang === "zh" ? ch.mdZh : ch.mdEn;
    const container = document.getElementById("monograph-body");

    container.innerHTML = parseMarkdownWithProtectedMath(md);

    if (typeof window.renderMathInElement === "function") {
      window.renderMathInElement(container, {
        delimiters: [
          { left: "$$", right: "$$", display: true },
          { left: "$", right: "$", display: false },
        ],
        throwOnError: false,
        strict: false,
      });
    }

    // Bind SVG zoom click handlers
    container.querySelectorAll("img").forEach((img) => {
      img.addEventListener("click", () => openLightbox(img.src, img.alt));
    });

    // Prev/Next buttons state
    document.getElementById("btn-prev-ch").disabled = state.activeChapterIdx <= 0;
    document.getElementById("btn-next-ch").disabled = state.activeChapterIdx >= monographs.length - 1;
  }

  function openLightbox(src, caption) {
    const lb = document.getElementById("svg-lightbox");
    document.getElementById("lightbox-img").src = src;
    document.getElementById("lightbox-img").alt = caption || "";
    document.getElementById("lightbox-caption").textContent = caption || "";
    lb.classList.add("open");
    lb.setAttribute("aria-hidden", "false");
  }

  function closeLightbox() {
    const lb = document.getElementById("svg-lightbox");
    lb.classList.remove("open");
    lb.setAttribute("aria-hidden", "true");
  }

  // =========================================================================
  // 7. GLOBAL I18N, THEME & TAB SYNCHRONIZATION
  // =========================================================================
  function applyLanguage() {
    document.documentElement.lang = state.lang === "zh" ? "zh-CN" : "en";
    document.title = t("pageTitle");

    document.querySelectorAll("[data-i18n]").forEach((el) => {
      const key = el.getAttribute("data-i18n");
      el.textContent = t(key);
    });
    document.querySelectorAll("[data-i18n-placeholder]").forEach((el) => {
      const key = el.getAttribute("data-i18n-placeholder");
      el.setAttribute("placeholder", t(key));
    });

    document.getElementById("lang-toggle").textContent = state.lang === "zh" ? "EN" : "中文";
    document.getElementById("theme-toggle").textContent = state.theme === "dark" ? t("nav.themeLight") : t("nav.themeDark");

    const backLink = document.getElementById("portal-back-link");
    backLink.href = `https://zephyr-zzf27.github.io/?lang=${state.lang}`;

    // Sync URL parameter without creating history clutter
    try {
      const url = new URL(window.location.href);
      url.searchParams.set("lang", state.lang);
      window.history.replaceState(null, "", url.toString());
      localStorage.setItem("zephyr_lang", state.lang);
    } catch (_) {}

    renderAllVisible();
  }

  function applyTheme() {
    document.documentElement.setAttribute("data-theme", state.theme);
    document.getElementById("theme-toggle").textContent = state.theme === "dark" ? t("nav.themeLight") : t("nav.themeDark");
    try { localStorage.setItem("zephyr_theme", state.theme); } catch (_) {}
    renderAllVisible();
  }

  function renderAllVisible() {
    if (state.activeTab === "doppler") {
      renderDopplerLab();
    } else if (state.activeTab === "semf") {
      renderSemfPanel();
      renderWattAndYieldsPanel();
      renderCondensationPanel();
    } else if (state.activeTab === "reader") {
      renderChapterList();
      renderActiveMonograph();
    }
  }

  function switchTab(tabId) {
    state.activeTab = tabId;
    document.querySelectorAll(".tab-btn").forEach((btn) => {
      btn.classList.toggle("active", btn.getAttribute("data-tab") === tabId);
    });
    document.querySelectorAll(".tab-panel").forEach((panel) => {
      panel.classList.toggle("active", panel.id === `tab-${tabId}`);
    });
    renderAllVisible();
  }

  // =========================================================================
  // 8. EVENT BINDINGS & STARTUP
  // =========================================================================
  function init() {
    document.querySelectorAll(".tab-btn").forEach((btn) => {
      btn.addEventListener("click", () => switchTab(btn.getAttribute("data-tab")));
    });

    document.getElementById("lang-toggle").addEventListener("click", () => {
      state.lang = state.lang === "en" ? "zh" : "en";
      applyLanguage();
    });

    document.getElementById("theme-toggle").addEventListener("click", () => {
      state.theme = state.theme === "light" ? "dark" : "light";
      applyTheme();
    });

    // Tab 1 controls
    document.getElementById("res-select").addEventListener("change", renderDopplerLab);
    document.getElementById("doppler-temp").addEventListener("input", renderDopplerLab);
    document.getElementById("doppler-sb").addEventListener("input", renderDopplerLab);
    document.getElementById("scale-linear").addEventListener("click", () => {
      state.dopplerScale = "linear";
      document.getElementById("scale-linear").classList.add("active");
      document.getElementById("scale-log").classList.remove("active");
      renderDopplerLab();
    });
    document.getElementById("scale-log").addEventListener("click", () => {
      state.dopplerScale = "log";
      document.getElementById("scale-log").classList.add("active");
      document.getElementById("scale-linear").classList.remove("active");
      renderDopplerLab();
    });

    // Tab 2 controls
    document.getElementById("nuclide-preset").addEventListener("change", (ev) => {
      const [z, a] = ev.target.value.split(",").map(Number);
      document.getElementById("semf-z").value = String(z);
      document.getElementById("semf-a").value = String(a);
      renderSemfPanel();
    });
    document.getElementById("semf-z").addEventListener("input", renderSemfPanel);
    document.getElementById("semf-a").addEventListener("input", renderSemfPanel);
    document.getElementById("watt-nuc").addEventListener("change", renderWattAndYieldsPanel);
    document.getElementById("watt-eth").addEventListener("input", renderWattAndYieldsPanel);
    document.getElementById("cond-enr").addEventListener("input", renderCondensationPanel);
    document.getElementById("cond-bor").addEventListener("input", renderCondensationPanel);
    document.getElementById("cond-tf").addEventListener("input", renderCondensationPanel);

    // Tab 3 controls
    document.getElementById("chapter-search").addEventListener("input", (ev) => {
      state.searchQuery = ev.target.value;
      renderChapterList();
    });
    document.getElementById("btn-prev-ch").addEventListener("click", () => {
      if (state.activeChapterIdx > 0) {
        state.activeChapterIdx -= 1;
        renderChapterList();
        renderActiveMonograph();
        window.scrollTo({ top: 0, behavior: "smooth" });
      }
    });
    document.getElementById("btn-next-ch").addEventListener("click", () => {
      if (state.activeChapterIdx < (BUNDLE.monographs || []).length - 1) {
        state.activeChapterIdx += 1;
        renderChapterList();
        renderActiveMonograph();
        window.scrollTo({ top: 0, behavior: "smooth" });
      }
    });

    // Lightbox modal events
    document.getElementById("lightbox-close").addEventListener("click", closeLightbox);
    document.getElementById("svg-lightbox").addEventListener("click", (ev) => {
      if (ev.target.id === "svg-lightbox") closeLightbox();
    });
    document.addEventListener("keydown", (ev) => {
      if (ev.key === "Escape") closeLightbox();
    });

    window.addEventListener("resize", () => {
      if (state.activeTab !== "reader") renderAllVisible();
    });

    document.documentElement.setAttribute("data-theme", state.theme);
    applyLanguage();
  }

  if (document.readyState === "loading") {
    document.addEventListener("DOMContentLoaded", init);
  } else {
    init();
  }
})();
