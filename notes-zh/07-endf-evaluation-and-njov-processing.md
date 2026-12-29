# 第 07 章 — 评价核数据库（ENDF/B-VIII.0）格式与 NJOY 核数据处理流程

> **核心参考书目：** D. A. Brown 等, *ENDF/B-VIII.0: The 8th Major Release of the Nuclear Reaction Data Library*, *Nuclear Data Sheets* **148**, 1–142 (2018)；R. E. MacFarlane & A. C. Kahler, *Methods for Processing ENDF/B-VII with NJOY*, *Nucl. Data Sheets* **111**, 2739 (2010)；A. Hébert, *Applied Reactor Physics*, Ch. 2。  
> **代码验证：** [`nucdata/__init__.py`](../nucdata/__init__.py) · 架构流程图：`assets/figures/06-endf-pipeline-architecture.svg`

---

## 7.1 从原始核物理实验到评价核数据库

原始核物理实验——如 GELINA / n_TOF 飞行时间（TOF）透射测量、潘宁离子阱质量测定以及国际临界安全基准手册（ICSBEP）积分实验——得到的是彼此分散、含测量噪声且覆盖能区有限的实验数据点。**评价核数据库**（美国 ENDF/B-VIII.0、欧洲 JEFF-3.3、日本 JENDL-5、中国 CENDL-3.2）将多源实验测量与光学模型、R 矩阵及 Hauser–Feshbach 统计核反应理论综合拟合，为每种核素（`MAT`）提供一套全能区完整、物理自洽的评价数据文件。

### ENDF-6 格式三级索引体系（`MAT / MF / MT`）

ENDF-6 标准文件中的每条物理记录由三个整数唯一标识：
- **`MAT`（材料号）：** 标识具体核素（如 `9228` = $^{235}\text{U}$，`9237` = $^{238}\text{U}$，`125` = $^{1}\text{H}$，`825` = $^{16}\text{O}$）。
- **`MF`（文件号）：** 标识物理数据的类别。
- **`MT`（节号）：** 标识具体反应道（如 `MT=1` 总截面，`MT=2` 弹性散射，`MT=18` 裂变，`MT=102` 辐射俘获 $(n,\gamma)$，`MT=103` $(n,p)$，`MT=107` $(n,\alpha)$）。

| 文件号 (`MF`) | 存储数据类型 | 核心物理内容及 `nucdata` 对应模块 |
| :---: | :--- | :--- |
| **MF = 1** | 综合信息、$\bar{\nu}(E)$、缓发 $\beta_i, \lambda_i$ | 瞬发/缓发裂变中子产额（`nucdata.fission`） |
| **MF = 2** | 共振参数（`LRF = 1, 2, 3, 7`） | SLBW、MLBW、Reich–Moore 与 R 矩阵宽度参数（`nucdata.resonances`） |
| **MF = 3** | 0 K 逐点光滑本底截面 | $(E, \sigma(E))$ 列表及 ENDF 插值律（`INT = 1..5`） |
| **MF = 4 / 6** | 出射角分布与能量–角度关联分布 | 决定输运余弦 $\bar{\mu}_0$ 的勒让德矩 $P_\ell(\mu)$ |
| **MF = 5** | 次级中子能量分布 | 瞬发瓦特裂变谱 $\chi(E)$（`LF = 11`，`nucdata.fission`） |
| **MF = 7** | 热中子散射律 $S(\alpha, \beta)$ | $\text{H}_2\text{O}$ 分子束缚氢的振转非弹散射与上散射 |
| **MF = 8** | 放射性衰变数据与裂变产物产额 | 独立/累积产额 $Y(A)$ 与半衰期（`nucdata.masses`, `fission`） |

---

## 7.2 为何反应堆求解器不能直接读取原始 ENDF 文件？

无论是确定论扩散程序还是蒙特卡罗输运程序，均**无法直接调用**原始 ENDF-6 文本，原因在于四项核心物理转换尚未完成：
1. **参数化共振表述：** `MF=2` 仅存储紧凑的共振宽度参数 $(E_0, \Gamma_n, \Gamma_\gamma, \Gamma_f)$，尚未重构为连续能量点截面曲线。
2. **零开尔文基准：** `MF=2` 与 `MF=3` 均定义于静止靶核（$T = 0\text{ K}$），而压水堆燃料芯块实际运行于 $T_f \in [600, 1800]\text{ K}$。
3. **不可分辨共振统计区：** $^{238}\text{U}$ 在 $\sim 20\text{ keV}$ 以上能级密布、实验无法逐峰分辨，必须经**概率表**（蒙特卡罗）或统计邦达连科自屏因子（确定论）处理。
4. **分子化学键束缚（$S(\alpha, \beta)$）：** 在 $E \lesssim 4\text{ eV}$ 以下，轻水中的氢原子受分子化学键束缚，有效散射截面由 $20.4\text{ b}$ 自由质子平台抬升至 $\sim 44\text{ b}$ 并伴随热中子上散射。

![微观 ENDF/AME2020 核数据至宏观反应堆物理处理流水线架构图](../assets/figures/06-endf-pipeline-architecture.svg)

---

## 7.3 标准 NJOY 处理链与 `nucdata` 开源对照实现

国际工业界通常采用美国洛斯阿拉莫斯国家实验室 **NJOY**（或日本 FRENDY、中国西交大 NECP-Atlas）将原始 ENDF-6 文件加工为蒙特卡罗 ACE 连续点截面库与确定论 MATXS/WIMS 多群库，核心包含六大级联模块：

| 处理阶段 | NJOY 模块 | 核心数学物理运算 | `nucdata` 对应实现 |
| :---: | :--- | :--- | :--- |
| 1. 线性化与共振重构 | **`RECONR`** | 由 `MF=2` + `MF=3` 在自适应并集能量网格上重构 0 K 点截面 $\sigma(E,0)$（相对容差 $\sim 0.1\%$） | `slbw_cross_sections(..., T_k=0.0)` + `build_resonance_grid()` |
| 2. 多普勒热展宽 | **`BROADR`** | 采用 Cullen–Weisbin 精确核（或孤立 SLBW 精确法捷耶娃福格特卷积）将 0 K 截面展宽至 $T_f$ | `voigt_psi_chi()`（调用 `scipy.special.wofz`） |
| 3. 不可分辨区自屏 | **`UNRESR` / `PURR`** | 生成 $E > E_{\text{RRR}}$ 能区邦达连科自屏截面与阶梯概率表 | `microscopic_u238_xs()` 高能不可分辨多普勒连续项 |
| 4. 热散射处理 | **`THERMR`** | 由 `MF=7` $S(\alpha,\beta)$ 计算束缚慢化剂散射核 $\sigma_s(E \to E', \mu)$ | `microscopic_moderator_and_boron_xs()` 热区束缚氢抬升模型 |
| 5. 通量权重归并 | **`GROUPR`** | 在系列本底截面 $\sigma_b$ 下将连续截面按堆芯典型能谱归并为 $G$ 群矩阵 $\bar{\sigma}_{x,g}(T, \sigma_b)$ | `condense_two_group()` 与 `condense_pwr_lattice_2g()` |
| 6. 下游库格式输出 | **`ACER` / `WIMSR`** | 输出蒙特卡罗 ACE 表或扩散程序均匀化宏观群常数 | `TwoGroupCondensedConstants` $\to$ 支柱 03 与 04 |

---

## 7.4 Cullen–Weisbin 精确展宽核与福格特线型的数学等价性

对任意分段线性列表 0 K 截面 $\sigma(E, 0)$，NJOY 的 `BROADR` 模块求解自由气体精确多普勒积分核：

$$\sqrt{E}\,\sigma(E, T) = \frac{1}{\sqrt{\pi}\,\alpha}\int_0^\infty \sqrt{E'}\,\sigma(E', 0)\left[\exp\!\left(-\left(\frac{\sqrt{E} - \sqrt{E'}}{\alpha}\right)^2\right) - \exp\!\left(-\left(\frac{\sqrt{E} + \sqrt{E'}}{\alpha}\right)^2\right)\right]dE'$$

其中 $\alpha = \sqrt{k_B T / A_{\text{wr}}}$。对于满足 $E_0 \gg k_B T / A_{\text{wr}}$ 的共振峰（$^{238}\text{U}$ $6.674\text{ eV}$ 在 $1200\text{ K}$ 下 $E_0 / \alpha^2 = 1.52 \times 10^4 \gg 1$），第二项指数衰减至 $< 10^{-100}$ 以下，将 $\sqrt{E'} - \sqrt{E} \approx \frac{E' - E}{2\sqrt{E_0}}$ 线性化即严格还原为**精确法捷耶娃福格特线型** $\psi(\xi, x)$（相对精度优于 $10^{-4}$），充分验证了 `nucdata.resonances` 的工程级保真度。

---

## 7.5 七大核心支柱闭环中的参数可溯源传递

将上述微观核数据处理链完整封装为经过 26 项单元测试校验的 `nucdata` 软件包后，支柱 02 为整个核工程计算生态建立了**端到端第一性原理溯源**：
- 支柱 03（`reactor-physics-atlas`）所采用的两群扩散常数（$D_1, D_2, \Sigma_{a1}, \Sigma_{a2}, \Sigma_{1\to 2}, \nu\Sigma_{f1}, \nu\Sigma_{f2}$）均由微观 ENDF/B-VIII.0 截面与 $^{238}\text{U}$ 福格特共振直接归并产生；
- 支柱 04（`neutron-montecarlo-lab`）与支柱 07（`reactor-multiphysics-control`）所使用的瓦特裂变谱 $\chi(E)$、六群缓发中子 $(\beta_i, \lambda_i)$ 与多普勒反馈系数 $\alpha_D$ 全部与 AME2020 及 ENDF/B-VIII.0 基准严格自洽。
