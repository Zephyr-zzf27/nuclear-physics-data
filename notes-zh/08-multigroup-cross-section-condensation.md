# 第 08 章 — 通量权重多群截面归并与压水堆栅元均匀化

> **核心参考书目：** 谢仲生，《核反应堆物理分析》（第 6–7 章）；J. J. Duderstadt & L. J. Hamilton, *Nuclear Reactor Analysis*, Ch. 10；W. M. Stacey, *Nuclear Reactor Physics*, Ch. 4 & 10。  
> **代码验证：** [`nucdata/condensation.py`](../nucdata/condensation.py)（`canonical_pwr_flux_spectrum`, `condense_two_group`, `condense_pwr_lattice_2g`）

---

## 8.1 反应率守恒原理与群常数定义

连续能量中子截面横跨超过 **10 个能量数量级**（$10^{-4}\text{ eV}$ 至 $1.5 \times 10^7\text{ eV}$），并包含数千个剧烈起伏的共振峰。为了高效开展全堆芯二维/三维节块扩散计算（支柱 03 `reactor-physics-atlas`）与多物理瞬态耦合控制（支柱 07），工程上将连续能量划分为 $G$ 个离散能群 $[E_g, E_{g-1}]$（压水堆经典两群分界能取 $E_{\text{cut}} = 0.625\text{ eV}$，将第 1 群快/超热中子与第 2 群热中子隔开）。

将连续能量中子平衡方程在能群 $g$ 内积分，严格保持群内所有反应率 $R_{x,g} = \bar{\Sigma}_{x,g}\Phi_g$ 不变，即唯一导出**通量权重群截面归并公式**：

$$\Phi_g \equiv \int_{E_g}^{E_{g-1}} \phi(E)\,dE, \qquad \bar{\sigma}_{x,g} \equiv \frac{\displaystyle\int_{E_g}^{E_{g-1}} \sigma_x(E)\,\phi(E)\,dE}{\displaystyle\int_{E_g}^{E_{g-1}} \phi(E)\,dE}$$

严格反应堆物理归并相比朴素算术平均必须把握两项核心物理细节：
1. **空间–能量自屏效应：** 在非均匀 $\text{UO}_2$ 燃料棒内，共振通量按窄共振因子 $\frac{\sigma_b}{\sigma_t(E,T)+\sigma_b}$ 凹陷；同时热能区燃料芯块内的空间通量低于慢化剂水隙，必须引入**热利用不利因子**（disadvantage factor：$f_{\text{fuel}} \approx 0.86$，$f_{\text{mod}} \approx 1.04$）。
2. **扩散系数的逆输运截面通量加权：** 斐克定律 $J(E) = -D(E)\nabla\phi(E)$ 中扩散系数为 $D(E) = \frac{1}{3\Sigma_{\text{tr}}(E)}$。严格保持群泄漏率守恒须直接对 $D(E)$ 进行通量加权，而非对平均输运截面取倒数：

$$D_g = \frac{\displaystyle\int_{E_g}^{E_{g-1}} \frac{1}{3\Sigma_{\text{tr}}(E)}\,\phi(E)\,dE}{\displaystyle\int_{E_g}^{E_{g-1}} \phi(E)\,dE}, \qquad \Sigma_{\text{tr}}(E) = \Sigma_a(E) + \sum_i \bigl(1 - \bar{\mu}_{0,i}\bigr)\Sigma_{s,i}(E)$$

因 $1/x$ 为严格下凸函数，由琴生不等式必有 $\langle 1/(3\Sigma_{\text{tr}})\rangle_1 > 1/(3\langle\Sigma_{\text{tr}}\rangle_1)$：氢原子散射截面在 $10\text{ keV}$ 处为 $20.4\text{ b}$，但在 $2\text{ MeV}$ 快裂变峰处骤降至 $\sim 3\text{ b}$，正确逆加权使快群扩散系数从朴素求倒的 $1.04\text{ cm}$ 精确提升至 **$D_1 \approx 1.53\text{ cm}$**，与 IAEA-2D 基准（$1.50\text{ cm}$）高度吻合！

---

## 8.2 压水堆三区中子通量权重谱 $\phi(E)$

`nucdata.condensation.canonical_pwr_flux_spectrum` 在跨越 11 个能量数量级的网格上平滑拼接压水堆典型三区中子能谱：

1. **硬化热麦克斯韦谱（$E \lesssim 0.4\text{ eV}$）：** 燃料强吸收引起能谱硬化，有效中子温度高于慢化剂温度约 $45\text{ K}$（$T_n \approx 625\text{ K}$）：
   $$\phi_{\text{th}}(E) = \frac{E}{(k_B T_n)^2}\,\exp\!\left(-\frac{E}{k_B T_n}\right)$$
2. **超热 $1/E$ 慢化平台（$0.4\text{ eV} \lesssim E \lesssim 0.25\text{ MeV}$）：** 轻水弹性慢化维持恒定慢化密度 $q(E) = \xi \Sigma_s E \phi(E) = \text{const} \Rightarrow \phi_{\text{epi}}(E) \propto 1/E$（在对数能降坐标 $E\,\phi(E)$ 下呈平坦高原）。
3. **快中子瓦特裂变峰（$0.25\text{ MeV} \lesssim E \lesssim 15\text{ MeV}$）：** 由归一化 $^{235}\text{U}$ 瞬发瓦特谱 $\chi_{\text{Watt}}(E)$ 直接驱动。

所得快热通量比 $\Phi_1 / \Phi_2 = 3.91$，准确落在商用 17×17 压水堆组件典型范围（$3.5\text{--}4.5$）之内。

![压水堆三区中子通量权重谱与两群微观/宏观常数归并图](../assets/figures/05-two-group-condensation.svg)

---

## 8.3 费米连续慢化群间转移截面 $\Sigma_{1\to 2}$ 与两群 $k_\infty$

快群中子通过慢化跨越 $E_{\text{cut}} = 0.625\text{ eV}$ 进入热群。令两群下散射率 $\Sigma_{1\to 2}\Phi_1$ 严格等于穿越 $E_{\text{cut}}$ 的**费米慢化密度** $q(E_{\text{cut}})$：

$$\Sigma_{1\to 2} = \frac{q(E_{\text{cut}})}{\Phi_1} = \frac{\bigl(\xi_{\text{H}}\Sigma_{s,\text{H}} + \xi_{\text{O}}\Sigma_{s,\text{O}}\bigr)\,E_{\text{cut}}\,\phi_{\text{epi}}(E_{\text{cut}})}{\Phi_1}$$

其中平均对数能降 $\xi_i = 1 + \frac{\alpha_i}{1-\alpha_i}\ln\alpha_i$（$\alpha_i = \bigl(\frac{A_i-1}{A_i+1}\bigr)^2$），给出 $\xi_{\text{H}} = 1.000$、$\xi_{\text{O}} = 0.120$。定义快群移出截面 $\Sigma_{R1} = \Sigma_{a1} + \Sigma_{1\to 2}$，即得精确**两群无限介质增殖因数**：

$$k_\infty = \underbrace{\frac{\nu\Sigma_{f1}}{\Sigma_{R1}}}_{\text{快群裂变项}} + \underbrace{\left(\frac{\Sigma_{1\to 2}}{\Sigma_{R1}}\right)}_{p}\underbrace{\left(\frac{\nu\Sigma_{f2}}{\Sigma_{a2}}\right)}_{\eta f}$$

---

## 8.4 压水堆两群均匀化宏观群常数实测验证（`nucdata.condensation`）

调用 `condense_pwr_lattice_2g` 对典型 17×17 压水堆组件（$3.2\text{ wt\% } \text{UO}_2$，$T_{\text{mod}} = 580\text{ K}$，$\rho_{\text{H}_2\text{O}} = 0.712\text{ g/cm}^3$）进行全谱归并，直接从微观 ENDF/B-VIII.0 数据重现 IAEA-2D 与商用压水堆两群宏观常数：

| 群常数参数 | 0 ppm 硼 ($900\text{ K}$) | **600 ppm 硼 ($900\text{ K}$, 热态满功率)** | 1200 ppm 硼 ($900\text{ K}$) | IAEA-2D 基准参考值 |
| :--- | :---: | :---: | :---: | :---: |
| $D_1$ (cm) | 1.529 | **1.528** | 1.528 | 1.50 |
| $D_2$ (cm) | 0.397 | **0.394** | 0.391 | 0.40 |
| $\Sigma_{a1}$ ($\text{cm}^{-1}$) | 0.00909 | **0.00925** | 0.00941 | 0.0100 |
| $\Sigma_{a2}$ ($\text{cm}^{-1}$) | 0.07874 | **0.08572** | 0.09270 | 0.0850 |
| $\Sigma_{1\to 2}$ ($\text{cm}^{-1}$) | 0.02113 | **0.02113** | 0.02113 | 0.0200 |
| $\Sigma_{R1}$ ($\text{cm}^{-1}$) | 0.03022 | **0.03038** | 0.03054 | 0.0300 |
| $\nu\Sigma_{f1}$ ($\text{cm}^{-1}$) | 0.00689 | **0.00689** | 0.00689 | — |
| $\nu\Sigma_{f2}$ ($\text{cm}^{-1}$) | 0.13147 | **0.13147** | 0.13147 | 0.1350 |
| **$k_\infty$** | **1.3955** | **1.2936** | **1.2070** | $\sim 1.20\text{--}1.32$ |

### 端到端涌现的反应堆安全反馈系数

无需人为预设任何宏观经验反应性公式，仅在 `condense_pwr_lattice_2g` 中改变微观核物理输入参数，即自然涌现出压水堆真实运行安全参数：
- **燃料多普勒反应性系数（$\alpha_D$）：** 将燃料温度从 $600\text{ K}$ 升至 $1200\text{ K}$，福格特展宽的 $^{238}\text{U}$ 共振推高 $\Sigma_{a1}$，直接给出 **$\alpha_D = -1.65\text{ pcm/K}$**（严格为负，保障堆芯固有瞬发稳定性）；
- **微分硼价值（$\partial\rho/\partial C_B$）：** 将一回路可溶硼浓度从 $600\text{ ppm}$ 提高至 $1200\text{ ppm}$，$^{10}\text{B}$ 热中子 $1/v$ 吸收直接给出 **$-9.24\text{ pcm/ppm}$**（完全吻合压水堆教科书典型区间 $-8$ 至 $-10\text{ pcm/ppm}$）。

![从微观评价核数据到下游反应堆物理与蒙特卡罗支柱的完整数据流](../assets/figures/06-endf-pipeline-architecture.svg)
