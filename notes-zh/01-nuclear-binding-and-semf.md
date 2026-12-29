# 第 01 章 — 原子核结合能与贝特–魏茨泽克半经验质量公式（SEMF）

> **核心参考书目：** 卢希庭，《原子核物理》（原子能出版社，第 2 章）；K. S. Krane，《原子核物理导论》（*Introductory Nuclear Physics*，Ch. 3）；M. Wang 等，*The AME 2020 Atomic Mass Evaluation*，*Chinese Physics C* **45**, 030003 (2021)。  
> **代码验证：** [`nucdata/masses.py`](../nucdata/masses.py) · 单元测试：[`tests/test_nucdata.py`](../tests/test_nucdata.py)

---

## 1.1 质量亏损、原子质量过剩与核结合能

无论是 $^{235}\text{U}$ 热中子裂变、$\text{D–T}$ 轻核聚变还是 $^{238}\text{U}$ 辐射俘获，一切核反应的能量收支均由中性原子的精确静质量平衡所决定。由于潘宁离子阱质谱仪已将原子质量测量相对精度推至 $\sim 10^{-10}$，国际权威核质量评价数据库 **AME2020** 统一采用**原子质量过剩**（atomic mass excess）$\Delta(Z, A)$ 建表：

$$\Delta(Z, A) \equiv \bigl[M_{\text{atom}}(Z, A) - A\,u\bigr]\,c^2, \qquad 1\,u\cdot c^2 = 931.494\,102\,42\text{ MeV}$$

其中原子质量单位 $u = \frac{1}{12} M(^{12}\text{C})$ 严格规定 $\Delta(^{12}\text{C}) \equiv 0\text{ MeV}$。采用中性原子质量计算结合能时，$Z$ 个核外电子的静质量 $Z m_e c^2$ 自动抵消（忽略亚 keV 量级的电子束缚能差）：

$$B(Z, A) = \bigl[Z M(^{1}\text{H}) + N m_n - M_{\text{atom}}(Z, A)\bigr]\,c^2 = Z\Delta(^{1}\text{H}) + N\Delta(n) - \Delta(Z, A)$$

依据 CODATA 2018 / AME2020 基本常数：$\Delta(^{1}\text{H}) = 7.288\,971\,064\text{ MeV}$，$\Delta(n) = 8.071\,318\,1\text{ MeV}$（$N = A - Z$）。

**比结合能**（每核子平均结合能）$B(Z, A)/A$ 是衡量核能释放潜力的核心物理量：

- **轻核区（$A < 56$）：** $B/A$ 随质量数急剧上升，从 $^{2}\text{H}$ 的 $1.112\text{ MeV}$ 跃升至 $^{4}\text{He}$ 的 $7.074\text{ MeV}$ 与 $^{16}\text{O}$ 的 $7.976\text{ MeV}$。轻核聚变向比结合能高处演化，单位质量释能极高（$\text{D}+\text{T} \to {^{4}\text{He}} + n$，$Q = 17.589\text{ MeV}$，折合 $3.52\text{ MeV/核子}$）。
- **铁峰区：** 比结合能在铁–镍区达到自然界极大值，最高点为 $^{62}\text{Ni}$（$8.7946\text{ MeV/核子}$），紧随其后的是反应堆压力容器基准核素 $^{56}\text{Fe}$（$8.7904\text{ MeV/核子}$）。
- **重核锕系区：** 长程质子库仑排斥导致 $B/A$ 缓慢下降，至 $^{235}\text{U}$ 降至 $7.5909\text{ MeV}$，$^{238}\text{U}$ 降至 $7.5701\text{ MeV}$。一个 $^{235}\text{U}$ 核裂变为 $A \approx 95$ 与 $A \approx 139$ 的两个中等质量碎片（$B/A \approx 8.5\text{ MeV}$）时，每个核子结合能净增约 $0.85\text{ MeV}$，单次裂变总释能 $\approx 200\text{ MeV}$。

![SEMF 比结合能曲线与 AME2020 壳层残差对照图](../assets/figures/01-semf-and-shell-residuals.svg)

---

## 1.2 液滴模型与贝特–魏茨泽克半经验质量公式推导

原子核物质呈现出两项典型的**不可压缩带电费米液滴**宏观特征：
1. **核物质密度恒定：** 高能电子散射实验测得核电荷半径 $R(A) \approx r_0 A^{1/3}$（$r_0 \approx 1.25\text{ fm}$），表明核内核子数密度恒为 $\rho_0 \approx 0.16\text{ fm}^{-3}$。
2. **核力的短程饱和性：** 每个核子仅与约 $1\text{--}2\text{ fm}$ 范围内的近邻核子发生强相互作用，因此总结合能主项与核子数 $A$ 成正比，而非与核子对数 $A(A-1)/2$ 成正比。

综合五项物理机制，即得**贝特–魏茨泽克半经验质量公式（SEMF）**：

$$B_{\text{SEMF}}(Z, A) = \underbrace{a_v A}_{\text{体积能}} - \underbrace{a_s A^{2/3}}_{\text{表面能}} - \underbrace{a_c \frac{Z(Z-1)}{A^{1/3}}}_{\text{库仑能}} - \underbrace{a_a \frac{(A - 2Z)^2}{A}}_{\text{对称能}} + \underbrace{\delta(Z, A)}_{\text{对能}}$$

各项物理机理及 `nucdata.masses` 标定系数如下：

| 物理项 | 数学表达式 | 物理起源 | `nucdata.masses` 参数 |
| :--- | :--- | :--- | :---: |
| **体积能** | $+a_v A$ | 短程核力饱和近邻吸引 | $a_v = 15.56\text{ MeV}$ |
| **表面能** | $-a_s A^{2/3}$ | 核表面核子缺少外侧近邻，面积 $\propto R^2 \propto A^{2/3}$ | $a_s = 17.23\text{ MeV}$ |
| **库仑能** | $-a_c Z(Z-1)A^{-1/3}$ | 均匀带电球静电自能 $\frac{3}{5}\frac{e^2}{4\pi\varepsilon_0 R}Z(Z-1)$ | $a_c = 0.700\text{ MeV}$ |
| **对称能** | $-a_a (N-Z)^2 / A$ | 泡利不相容原理与同位旋相关核力对 $N \neq Z$ 的惩罚 | $a_a = 23.285\text{ MeV}$ |
| **对能** | $\pm a_p A^{-1/2}$ 或 $0$ | 同类核子自旋单态（$J^\pi = 0^+$）短程配对能隙 | $a_p = 12.0\text{ MeV}$ |

其中对能项的奇偶符号规则为：

$$\delta(Z, A) = \begin{cases} +a_p A^{-1/2} & \text{偶 } Z\text{、偶 } N\text{（偶偶核）} \\ 0 & \text{奇 } A\text{（奇 } A \text{ 核）} \\ -a_p A^{-1/2} & \text{奇 } Z\text{、奇 } N\text{（奇奇核）} \end{cases}$$

### 对称能的费米气体泡利不相容起源

将质子与中子视为体积 $V = \frac{4}{3}\pi r_0^3 A$ 内的两套独立简并三维费米气体，费米能标度为 $\varepsilon_F \propto (N_q / V)^{2/3}$。将总动能 $E_K = \frac{3}{5}(Z \varepsilon_{F,p} + N \varepsilon_{F,n})$ 在 $Z = N = A/2$ 附近按 $\epsilon = (N - Z)/A$ 泰勒展开：

$$\Delta E_K = \frac{1}{3}\,\varepsilon_{F0}\,\frac{(N-Z)^2}{A} + \mathcal{O}(\epsilon^4)$$

取典型核费米能 $\varepsilon_{F0} \approx 37\text{ MeV}$，纯泡利动能项贡献约 $12.3\text{ MeV}$，再叠加核子间同位旋交换势贡献的约 $11.0\text{ MeV}$，总计给出 $a_a \approx 23.3\text{ MeV}$。

---

## 1.3 AME2020 权威基准定量对比

基于 `nucdata.masses` 内置的 87 种核工程关键核素 AME2020 数据库进行比对，既可验证液滴公式在中重核区达到 $\sim 1\%$ 的全局精度，又可清晰剥离出**微观壳层残差** $\Delta B = B_{\text{AME2020}} - B_{\text{SEMF}}$：

| 核素 | $Z$ | $A$ | AME2020 $B/A$ (MeV) | SEMF $B/A$ (MeV) | 壳层残差 $\Delta B$ (MeV) | 核工程意义 |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| $^{4}\text{He}$ | 2 | 4 | 7.0739 | 5.9853 | **+4.354** | 双幻核（$Z=2, N=2$）$\alpha$ 团簇 |
| $^{16}\text{O}$ | 8 | 16 | 7.9762 | 7.9375 | **+0.620** | 双幻核（$Z=8, N=8$），轻水与 $\text{UO}_2$ 组分 |
| $^{56}\text{Fe}$ | 26 | 56 | 8.7904 | 8.8426 | $-2.924$ | 铁峰基准核与压力容器结构钢 |
| $^{62}\text{Ni}$ | 28 | 62 | 8.7946 | 8.8566 | $-3.847$ | 自然界比结合能最高核素 |
| $^{132}\text{Sn}$ | 50 | 132 | 8.3549 | 8.2638 | **+12.026** | 双幻核（$Z=50, N=82$），非对称裂变重峰锚点 |
| $^{208}\text{Pb}$ | 82 | 208 | 7.8675 | 7.8414 | **+5.426** | 最重稳定双幻核（$Z=82, N=126$），经典屏蔽核 |
| $^{235}\text{U}$ | 92 | 235 | 7.5909 | 7.6301 | $-9.207$ | 压水堆主力热中子易裂变核燃料 |
| $^{238}\text{U}$ | 92 | 238 | 7.5701 | 7.6109 | $-9.704$ | 可转换增殖核素；开壳形变锕系核 |

---

## 1.4 贝塔稳定谷解析解与同量异位素质量抛物线

固定质量数 $A$，中性原子质量 $M(Z, A)c^2$ 是关于质子数 $Z$ 的二次抛物线（奇 $A$ 核仅有一条抛物线，故每条奇 $A$ 链通常仅存在一个 $\beta$-稳定核；偶 $A$ 核因对能项 $\pm a_p A^{-1/2}$ 分裂为上下两条间距 $2 a_p A^{-1/2}$ 的抛物线）。令 $\partial M / \partial Z = 0$，即得**$\beta$-稳定谷**解析曲线：

$$Z_{\min}(A) = \frac{\dfrac{A}{2}\left(1 + \dfrac{\Delta(n) - \Delta(^{1}\text{H})}{4 a_a}\right)}{1 + \dfrac{a_c}{4 a_a}\,A^{2/3}} \approx \frac{0.5042\,A}{1 + 0.007\,516\,A^{2/3}}$$

- 在轻核区（$A \lesssim 40$），库仑修正可忽略，稳定核紧贴 $N = Z$ 线分布；
- 在重核区（$A = 238$），库仑排斥迫使稳定谷明显向丰中子侧偏折，$Z_{\min}(238) = 92.9$（$N/Z \approx 1.56$）；
- 当 $^{235}\text{U}$（$N/Z = 1.55$）裂变为中等质量碎片（$A \approx 92\text{--}141$，其稳定 $N/Z$ 仅约 $1.30\text{--}1.42$）时，初始碎片必然处于极度**丰中子**状态，从而触发连续 3–4 级 $\beta^-$ 衰变链——这正是反应堆**停堆衰变热**与**缓发中子**的根本物理来源。

---

## 1.5 对能效应与 $^{235}\text{U}$ / $^{238}\text{U}$ 热中子易裂变性差异

SEMF 对能项直接解答了核能工程中最核心的物理问题：为何 $^{235}\text{U}$ 吸收零能量热中子即可剧烈裂变，而 $^{238}\text{U}$ 却必须由 $> 1.2\text{ MeV}$ 的快中子诱发裂变？通过 `nucdata.masses.neutron_separation_energy` 计算复合核单中子分离能 $S_n(Z, A) = B(Z, A) - B(Z, A-1)$：

- **$^{235}\text{U} + n \to {^{236}\text{U}}^*$（偶奇核 $\to$ 偶偶核）：** 入射中子与未配对中子结对，释放激发能 $S_n(^{236}\text{U}) = 6.545\text{ MeV}$，高于 $^{236}\text{U}$ 裂变势垒（$E_f \approx 5.7\text{ MeV}$）达 $+0.85\text{ MeV}$，热中子无阈裂变瞬时发生。
- **$^{238}\text{U} + n \to {^{239}\text{U}}^*$（偶偶核 $\to$ 偶奇核）：** 无法获得对能红利，激发能骤降至 $S_n(^{239}\text{U}) = 4.806\text{ MeV}$，低于 $^{239}\text{U}$ 裂变势垒（$E_f \approx 6.2\text{ MeV}$）约 $1.4\text{ MeV}$，因此仅快中子可触发裂变（$E > 1.2\text{ MeV}$ 时呈现 $\sigma_f \approx 0.54\text{ b}$ 平台）。
- **$^{239}\text{Pu} + n \to {^{240}\text{Pu}}^*$（偶奇核 $\to$ 偶偶核）：** $S_n(^{240}\text{Pu}) = 6.534\text{ MeV} > E_f \approx 5.5\text{ MeV}$，证实了增殖钚的热中子易裂变特性。
