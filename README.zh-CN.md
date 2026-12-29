# 原子核物理与评价核数据处理工作台（`nucdata`）

**[English](./README.md)** · **[简体中文](./README.zh-CN.md)** · **[在线交互工作台 ↗](https://zephyr-zzf27.github.io/nuclear-physics-data/?lang=zh)** · **[学术主页门户 ↗](https://zephyr-zzf27.github.io/?lang=zh)**

> `Zephyr-zzf27` 计算核工程闭环体系 **支柱 02** —— 从微观核结构（**AME2020** 评价原子质量、贝特–魏茨泽克半经验质量公式、幻数闭壳残差）、**ENDF/B-VIII.0** $^{238}\text{U}$ 共振峰的**精确法捷耶娃/福格特（Faddeeva/Voigt）多普勒展宽**、**瓦特（Watt）瞬发裂变谱与双峰产额**，到通量权重**压水堆两群截面归并**，完整贯通微观核数据至下游反应堆物理与蒙特卡罗输运求解器。

---

## 核心第一性原理定量校验表（`26/26` 单元测试全通过）

本仓库全部曲线、矢量插图与压水堆宏观群常数均由 [`nucdata/`](./nucdata/) 直接数值求解，并经 [`tests/test_nucdata.py`](./tests/test_nucdata.py) 逐项验证：

| 物理观测量 / 工程基准 | 实现模型 | 实测验证结果 | 权威基准文献 |
| :--- | :--- | :---: | :--- |
| $^{4}\text{He}$ / $^{56}\text{Fe}$ / $^{62}\text{Ni}$ / $^{235}\text{U}$ 比结合能 $B/A$ | AME2020 质量过剩数据库（87 种核素） | `7.0739` / `8.7904` / `8.7946` / `7.5909 MeV` | AME2020 (Wang 等, 2021) |
| 双幻核微观壳层残差 $\Delta B$ | $B_{\text{AME2020}} - B_{\text{SEMF}}$ | $^{132}\text{Sn}$: `+12.03 MeV` · $^{208}\text{Pb}$: `+5.43 MeV` | 卢希庭《原子核物理》第 2、7 章；Krane |
| 中子分离能 $S_n$ 对能差异 | $S_n(^{236}\text{U})$ 对比 $S_n(^{239}\text{U})$ | `6.545 MeV`（$> E_f$）vs. `4.806 MeV`（$< E_f$） | $^{235}\text{U}$ 热易裂变与 $^{238}\text{U}$ 阈裂变机理 |
| $^{235}\text{U}(n,f)$ 裂变总释能 | 瞬发 + 7 次 $\beta^-$ 至 $^{141}\text{Pr} + {^{92}\text{Zr}} + 3n$ | `199.253 MeV`（瞬发 `173.28 MeV`） | AME2020 精确质量守恒 |
| $^{16}\text{O}(n,p)^{16}\text{N}$ 冷却剂活化 | 精确相对论阈能 $E_{\text{th}}^{\text{rel}}$ | `Q = −9.638 MeV` · `E_th = 10.249 MeV` | 压水堆一回路 $6.13\text{ MeV}\;\gamma$ 源项 |
| $^{238}\text{U}$ $6.674\text{ eV}$ 福格特多普勒展宽 | 复法捷耶娃函数 $w(z)$（`scipy.special.wofz`） | `22,523 b` (0 K) → `7,125 b` (300 K) → `3,996 b` (1200 K) | ENDF/B-VIII.0 SLBW 参数 |
| 俘获面积守恒 $\int\sigma_\gamma\,dE$ | $0\text{ K} \to 1800\text{ K}$ 全温区积分不变性 | `865.08 – 865.15 b·eV`（温漂 `< 0.01%`） | 解析面积 $\frac{\pi}{2}\sigma_{\gamma 0}\Gamma = 866.52\text{ b}\cdot\text{eV}$ |
| 自屏有效共振积分 $I_{\text{eff}}(T, \sigma_b = 50\text{ b})$ | 窄共振近似（NRA）邦达连科自屏 | `5.519 b` (300 K) → `6.306 b` (1800 K)，`+14.3%`（$R_{\sqrt{T}} > 0.999$） | 海尔斯特兰德律 $\Rightarrow \alpha_D < 0$ |
| $^{235}\text{U}$ 瓦特瞬发中子谱 $\chi(E)$ | 解析归一化 $C\,e^{-aE}\sinh\sqrt{bE}$ | $\int\chi dE = 1.000000$ · $\bar{E} = 2.031\text{ MeV}$ · $E_p = 0.743\text{ MeV}$ | ENDF/B-VIII.0（`a=1.012, b=2.249`） |
| 双峰裂变产额 $Y(A)$ 与缓发份额 $\beta$ | $^{235}\text{U}$ 对比 $^{239}\text{Pu}$ 壳层钉扎 | $\sum Y(A) = 200.0\%$ · $\beta = 650\text{ vs. }210\text{ pcm}$ | Keepin (1965) / ENDF/B-VIII.0 |
| 均匀化两群压水堆宏观群常数 | 3.2 wt% $\text{UO}_2$、600 ppm 硼、$T_f = 900\text{ K}$ | $D_1 = 1.528, D_2 = 0.394\text{ cm}$ · $k_\infty = 1.2936$ · $\alpha_D = -1.65\text{ pcm/K}$ | IAEA-2D / `reactor-physics-atlas` |

---

## 矢量科学图表预览（全部由 `nucdata` 第一性原理生成）

| $^{238}\text{U}$ 精确福格特多普勒展宽与面积守恒 | SEMF 结合能曲线与幻数闭壳残差 |
| :---: | :---: |
| ![U-238 多普勒展宽](assets/figures/03-u238-doppler-broadening.svg) | ![SEMF 与壳层残差](assets/figures/01-semf-and-shell-residuals.svg) |

| 瓦特瞬发裂变中子谱与双峰质量产额 | 压水堆三区权重谱与两群截面归并 |
| :---: | :---: |
| ![瓦特谱与裂变产额](assets/figures/04-watt-spectrum-and-yields.svg) | ![两群截面归并](assets/figures/05-two-group-condensation.svg) |

![微观 ENDF/AME2020 至宏观反应堆物理处理架构](assets/figures/06-endf-pipeline-architecture.svg)

---

## 在线交互工作台与八章双语技术专著

访问离线 KaTeX 双语交互工作台：**[zephyr-zzf27.github.io/nuclear-physics-data](https://zephyr-zzf27.github.io/nuclear-physics-data/?lang=zh)**
- **标签页 1 — 福格特多普勒展宽实验室：** 纯 JavaScript 实现 Weideman $N=32$ 复法捷耶娃函数 $w(z)$（与 `scipy.special.wofz` 吻合至 12 位有效数字），支持 $^{238}\text{U}$ $6.674 / 20.871 / 36.682\text{ eV}$ 共振峰切换、燃料温度 $300\text{--}1800\text{ K}$ 与本底截面 $\sigma_b \in [10, 500]\text{ b}$ 实时联动、线性/对数坐标切换及 $I_{\text{eff}}(\sqrt{T})$ 实时曲线。
- **标签页 2 — SEMF 结合能、瓦特裂变谱与两群归并实验室：** 任意 $(Z, A)$ 液滴项拆解与 87 种 AME2020 评价核素对比、瓦特高能阈能尾部积分、双峰产额与缓发份额对比、以及压水堆富集度/硼浓度/燃料温度实时两群归并计算器。
- **标签页 3 — 八章双语核物理专著阅读器：** 全部 8 章完整中英双语瞬时切换，内置章节搜索、公式保护离线 KaTeX 渲染与 SVG 点击放大灯箱。

| 章节 | 中文专著（`notes-zh/`） | English Monograph (`notes/`) |
| :---: | :--- | :--- |
| 01 | [第 01 章 — 原子核结合能与半经验质量公式（SEMF）](notes-zh/01-nuclear-binding-and-semf.md) | [Nuclear Binding Energy & SEMF](notes/01-nuclear-binding-and-semf.md) |
| 02 | [第 02 章 — 原子核壳层模型、自旋–轨道耦合与幻数结构](notes-zh/02-shell-model-and-magic-numbers.md) | [Shell Model & Magic Numbers](notes/02-shell-model-and-magic-numbers.md) |
| 03 | [第 03 章 — 放射性衰变动力学、量子隧穿与贝特曼链](notes-zh/03-radioactive-decay-kinematics.md) | [Radioactive Decay Kinematics & Bateman](notes/03-radioactive-decay-kinematics.md) |
| 04 | [第 04 章 — 核反应运动学、反应截面与复合核理论](notes-zh/04-nuclear-reactions-and-cross-sections.md) | [Nuclear Reactions & Cross Sections](notes/04-nuclear-reactions-and-cross-sections.md) |
| 05 | [第 05 章 — 单能级布莱特–维格纳与精确福格特多普勒展宽](notes-zh/05-breit-wigner-and-doppler-broadening.md) | [Breit–Wigner & Voigt Doppler Broadening](notes/05-breit-wigner-and-doppler-broadening.md) |
| 06 | [第 06 章 — 核裂变物理、瓦特谱、双峰产额与缓发中子](notes-zh/06-fission-physics-and-watt-spectrum.md) | [Fission Physics, Watt Spectrum & Yields](notes/06-fission-physics-and-watt-spectrum.md) |
| 07 | [第 07 章 — 评价核数据库（ENDF/B-VIII.0）与 NJOY 流程](notes-zh/07-endf-evaluation-and-njov-processing.md) | [ENDF/B-VIII.0 Evaluation & NJOY Processing](notes/07-endf-evaluation-and-njov-processing.md) |
| 08 | [第 08 章 — 通量权重多群截面归并与压水堆栅元均匀化](notes-zh/08-multigroup-cross-section-condensation.md) | [Multi-Group Cross-Section Condensation](notes/08-multigroup-cross-section-condensation.md) |

---

## 本地复现与校验命令

```bash
# 1. 运行全部 26 项第一性原理核物理单元测试
python -m unittest discover -s tests -v

# 2. 重新生成 6 幅纯矢量白底 SVG 图表与 AME2020 参考数据
python scripts/generate_figures.py

# 3. 构建 docs/ 静态双语工作台并校验 JS 语法
node build.mjs
node --check docs/app.js
```

---

## 核心教材与评价库参考文献

1. **卢希庭**，《原子核物理》（修订版），原子能出版社。
2. **K. S. Krane**, *Introductory Nuclear Physics*, John Wiley & Sons (1988).
3. **M. Wang, W. J. Huang, F. G. Kondev, G. Audi & S. Naimi**, *The AME 2020 Atomic Mass Evaluation*, *Chinese Physics C* **45**, 030003 (2021).
4. **D. A. Brown 等**, *ENDF/B-VIII.0: The 8th Major Release of the Nuclear Reaction Data Library*, *Nuclear Data Sheets* **148**, 1–142 (2018).
5. **谢仲生**，《核反应堆物理分析》，西安交通大学出版社。
6. **J. J. Duderstadt & L. J. Hamilton**, *Nuclear Reactor Analysis*, Wiley (1976); **W. M. Stacey**, *Nuclear Reactor Physics*, 3rd Ed. (2018).

---

## 计算核工程闭环生态体系（`Zephyr-zzf27`）

### 七大核心专业支柱（闭环 `01 → 02 → 03 → 04 → 05 → 06 → 07`）

| 支柱 | 仓库名称 | 学科领域与定量校验范围 | 在线站点 |
| :---: | :--- | :--- | :---: |
| **01** | [`mathematical-physics-map`](https://github.com/Zephyr-zzf27/mathematical-physics-map) | 复变函数、积分变换与核工程数理方程（44 双语节点、11 项 SciPy 定理验证） | [访问 ↗](https://zephyr-zzf27.github.io/mathematical-physics-map/?lang=zh) |
| **02** | **[`nuclear-physics-data`](https://github.com/Zephyr-zzf27/nuclear-physics-data)** *（本仓库）* | **AME2020 核质量、SEMF 壳层残差、精确福格特多普勒展宽、瓦特裂变与压水堆两群归并（26 项测试）** | [访问 ↗](https://zephyr-zzf27.github.io/nuclear-physics-data/?lang=zh) |
| **03** | [`reactor-physics-atlas`](https://github.com/Zephyr-zzf27/reactor-physics-atlas) | 多群扩散、六群点堆动力学与 $^{135}\text{Xe}$ 瞬态毒物（18 章双语讲义、21 项测试） | [访问 ↗](https://zephyr-zzf27.github.io/reactor-physics-atlas/?lang=zh) |
| **04** | [`neutron-montecarlo-lab`](https://github.com/Zephyr-zzf27/neutron-montecarlo-lab) | 纯 Python CSG 蒙特卡罗 $k_{\text{eff}}$、LA-13511 基准与隐式俘获减方差（19 项测试） | [访问 ↗](https://zephyr-zzf27.github.io/neutron-montecarlo-lab/?lang=zh) |
| **05** | [`pwr-thermohydraulics-sim`](https://github.com/Zephyr-zzf27/pwr-thermohydraulics-sim) | IAPWS-IF97 子通道沸腾、Tong W-3 DNBR 与华龙一号 LOFA/SCRAM（21 项测试） | [访问 ↗](https://zephyr-zzf27.github.io/pwr-thermohydraulics-sim/?lang=zh) |
| **06** | [`radiation-shielding-kit`](https://github.com/Zephyr-zzf27/radiation-shielding-kit) | 多层 $\gamma/n$ 屏蔽、NIST XCOM 积累因子、ICRP-74 与切伦科夫光学（21 项测试） | [访问 ↗](https://zephyr-zzf27.github.io/radiation-shielding-kit/?lang=zh) |
| **07** | [`reactor-multiphysics-control`](https://github.com/Zephyr-zzf27/reactor-multiphysics-control) | 十状态刚性 Radau RIA/SLB/LOFA 安全瞬态、PID 负荷跟踪与 54 个月燃耗闭环（24 项测试） | [访问 ↗](https://zephyr-zzf27.github.io/reactor-multiphysics-control/?lang=zh) |

### 两项旗舰级科研与工程作品

| 旗舰 | 仓库名称 | 研究内容与国际基准校验精度 | 在线站点 |
| :---: | :--- | :--- | :---: |
| **F1** | [`iaea-3d-benchmark-solver`](https://github.com/Zephyr-zzf27/iaea-3d-benchmark-solver) | ANL-7416 IAEA-2D（`+2.68 pcm`）与 IAEA-3D（`+4.68 pcm`）两群扩散及共轭微扰求解器（`0.0004 pcm`） | [访问 ↗](https://zephyr-zzf27.github.io/iaea-3d-benchmark-solver/?lang=zh) |
| **F2** | [`marine-smr-digital-twin`](https://github.com/Zephyr-zzf27/marine-smr-digital-twin) | 200 MWth 船用一体化压水堆海洋摇摆数字孪生（$J_0(\theta_0)$ 调制、紧急倒车 MDNBR `2.72`、台风 SBO 安全分析） | [访问 ↗](https://zephyr-zzf27.github.io/marine-smr-digital-twin/?lang=zh) |

---

*作者：张泽峰（`Zephyr-zzf27`），哈尔滨工程大学核科学与技术学院 · MIT 开源协议（2026）。*
