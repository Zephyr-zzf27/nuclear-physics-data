# 第 04 章 — 核反应运动学、反应截面与复合核理论

> **核心参考书目：** 卢希庭，《原子核物理》（第 8 章）；K. S. Krane, *Introductory Nuclear Physics*, Ch. 11–12；J. J. Duderstadt & L. J. Hamilton, *Nuclear Reactor Analysis*, Ch. 2。  
> **代码验证：** [`nucdata/masses.py`](../nucdata/masses.py)（`reaction_q_value`, `threshold_energy_mev`, `canonical_reactions_summary`）

---

## 4.1 核反应 $Q$ 值与精确相对论阈能

考虑入射粒子 $a$ 以实验室系动能 $T_a$ 轰击静止靶核 $X$ 的两体核反应 $a + X \to b + Y$（简记为 $X(a, b)Y$）。由重子数 $A$、电荷数 $Z$ 与四维动量守恒定义**核反应能 $Q$ 值**：

$$Q = \bigl(m_a + m_X - m_b - m_Y\bigr)c^2 = \Delta_a + \Delta_X - \Delta_b - \Delta_Y = T_b + T_Y - T_a$$

- **放能反应（$Q > 0$）：** 理论上在入射动能趋于零时仍可发生（$E_{\text{th}} = 0$）。中子不带电、无库仑势垒阻碍，即使在 meV 极低能区依然能发生剧烈放能反应。
- **吸能反应（$Q < 0$）：** 因实验室系总动量守恒导致质心平动动能不可用于转化为静质量，入射粒子动能必须严格大于 $|Q|$。利用洛伦兹不变量 $s = (p_a + p_X)^2 / c^2$ 在阈值处等于末态静质量平方 $(m_b + m_Y)^2 c^2$：

$$(m_a c^2 + m_X c^2 + T_a)^2 - (T_a^2 + 2 m_a c^2 T_a) = (m_b c^2 + m_Y c^2)^2$$

直接解出 $T_a = E_{\text{th}}$，即得 `nucdata.masses.threshold_energy_mev` 所实现的**精确相对论反应阈能**：

$$E_{\text{th}}^{\text{rel}} = -Q\,\frac{m_a + m_X + m_b + m_Y}{2 m_X} \xrightarrow{|Q| \ll m c^2} E_{\text{th}}^{\text{nonrel}} = -Q\,\frac{m_a + m_X}{m_X}$$

### 典型反应堆与聚变核反应精确核算表（`nucdata.masses`）

| 核反应道 | 核工程物理意义 | 反应能 $Q$ (MeV) | 相对论阈能 $E_{\text{th}}^{\text{rel}}$ (MeV) |
| :--- | :--- | :---: | :---: |
| $^{2}\text{H} + {^{3}\text{H}} \to {^{4}\text{He}} + n$ | $\text{D–T}$ 聚变主力释能反应 | **+17.589** | 0.000 |
| $^{10}\text{B}(n, \alpha)^{7}\text{Li}$ | 压水堆可溶硼与 $\text{B}_4\text{C}$ 控制吸收 | **+2.790** | 0.000 |
| $^{6}\text{Li}(n, \alpha)^{3}\text{H}$ | 聚变包层产氚反应 | **+4.783** | 0.000 |
| $^{16}\text{O}(n, p)^{16}\text{N}$ | 一回路冷却剂快中子活化（$6.13\text{ MeV}\;\gamma$） | **−9.638** | **10.249** |
| $^{235}\text{U}(n, \gamma)^{236}\text{U}$ | 复合核激发（$S_n > E_f$） | **+6.545** | 0.000 |
| $^{238}\text{U}(n, \gamma)^{239}\text{U}$ | 复合核激发（$S_n < E_f$） | **+4.806** | 0.000 |
| $^{235}\text{U} + n \to {^{141}\text{Ba}} + {^{92}\text{Kr}} + 3n$ | 典型瞬发裂变释能 | **+173.278** | 0.000 |
| $^{235}\text{U} + n \to {^{141}\text{Pr}} + {^{92}\text{Zr}} + 3n$ | 裂变总释能（含 $7$ 次 $\beta^-$ 链） | **+199.253** | 0.000 |

请特别留意 $^{16}\text{O}(n, p)^{16}\text{N}$ 的工程影响：尽管其阈能高达 $E_{\text{th}} = 10.249\text{ MeV}$，但仍有约 $0.107\%$ 的 $^{235}\text{U}$ 瓦特瞬发裂变中子能量超过该阈值，使压水堆一回路冷却水持续活化产生 $7.13\text{ s}$ 半衰期的 $^{16}\text{N}$，发射 $6.129\text{ MeV}$ 极强穿透 $\gamma$ 射线，直接主导一回路隔间混凝土屏蔽层厚度设计。

---

## 4.2 微观截面、宏观截面与反应率密度

反应道 $x \in \{s, \gamma, f, \alpha, p, \dots\}$ 的**微观截面** $\sigma_x(E)$ 表征单个靶核对入射中子束呈现的有效反应面积，单位为**靶恩**（barn，$1\text{ b} \equiv 10^{-24}\text{ cm}^2 = 100\text{ fm}^2$）。各互斥分道截面严格可加：

$$\sigma_t(E) = \sigma_s(E) + \sigma_a(E) = \bigl[\sigma_{\text{el}}(E) + \sigma_{\text{inel}}(E)\bigr] + \bigl[\sigma_\gamma(E) + \sigma_f(E) + \sigma_{(n,\alpha)}(E) + \cdots\bigr]$$

乘以各核素原子数密度 $N_i = \frac{\rho_i N_A}{M_i}$（$\text{atoms/cm}^3$）即得**宏观截面** $\Sigma_x = \sum_i N_i \sigma_{x,i}$（$\text{cm}^{-1}$），物理意义为单位路径长度上发生 $x$ 类核反应的概率。单位体积反应率密度与中子平均自由程分别为：

$$R_x = \int_0^\infty \Sigma_x(E)\,\phi(E)\,dE \quad [\text{cm}^{-3}\cdot\text{s}^{-1}], \qquad \lambda_t = \frac{1}{\Sigma_t}$$

---

## 4.3 分波散射理论与低能 $1/v$ 吸收律严格证明

将入射中子平面波 $e^{ikz}$ 按勒让德多项式 $P_\ell(\cos\theta)$ 展开为不同轨道角动量**分波**（$\ell = 0$ 为 $s$-波，$\ell = 1$ 为 $p$-波，$\ell = 2$ 为 $d$-波）。高角动量分波受到离心势垒 $V_{\text{cf}}(r) = \frac{\ell(\ell+1)\hbar^2}{2\mu r^2}$ 强烈屏蔽；当 $kR \ll 1$ 时：

$$kR = \frac{\sqrt{2\mu E}}{\hbar}R \approx 2.197 \times 10^{-4}\,\sqrt{E\,[\text{eV}]}\,R\,[\text{fm}]$$

对重锕系核（$R \approx 9.5\text{ fm}$）在 $E = 6.674\text{ eV}$ 处，$kR \approx 5.4 \times 10^{-3} \ll 1$，证明热中子及低能分辨共振区（$E \lesssim 1\text{ keV}$）几乎完全由 **$s$-波（$\ell = 0$）** 主导，且在质心系中各向同性！

用复散射矩阵元 $\eta_\ell = e^{2i\delta_\ell}$（幺正性要求 $|\eta_\ell| \le 1$）表示，第 $\ell$ 分波的弹性散射截面与反应截面为：

$$\sigma_{\text{el},\ell} = \pi\lambdabar^2(2\ell+1)|1 - \eta_\ell|^2, \qquad \sigma_{r,\ell} = \pi\lambdabar^2(2\ell+1)\bigl(1 - |\eta_\ell|^2\bigr)$$

其中 $\lambdabar = 1/k = \hbar/\sqrt{2\mu E}$ 为质心系约化中子波长。

### 热能区 $1/v$ 吸收定律推导

远离共振峰的低能 $s$-波中子透入约 $40\text{ MeV}$ 深核势阱（内部波数 $K_{\text{in}} \approx 1\text{ fm}^{-1}$）的透射系数与波数比 $k / K_{\text{in}}$ 成正比：

$$1 - |\eta_0|^2 \approx \frac{4 k K_{\text{in}}}{(k + K_{\text{in}})^2} \approx \frac{4 k}{K_{\text{in}}} \propto v$$

代入反应截面公式 $\sigma_{r,0} = \frac{\pi}{k^2}(1 - |\eta_0|^2)$ 立即导出著名的 **$1/v$ 定律**：

$$\sigma_a(E) \propto \frac{1}{k^2}\cdot k = \frac{1}{k} \propto \frac{1}{v} \propto \frac{1}{\sqrt{E}}$$

由此可知，对于纯 $1/v$ 吸收体（$^{10}\text{B}$、$^{1}\text{H}$、$^{6}\text{Li}$），其总吸收率 $R_a = N \sigma_a(v)\,n v = N \sigma_a(v_0) v_0 n$ 仅取决于**中子数密度** $n$ 而与热中子能谱形状无关——这正是韦斯科特（Westcott）$g$ 因子修正与 $1/v$ 活化箔测量的理论基石。

---

## 4.4 玻尔复合核假说（独立性假说）

对于低能慢中子（$E \lesssim 1\text{ MeV}$），入射中子将自身动能连同结合能 $S_n \approx 5\text{--}8\text{ MeV}$ 迅速经多重碰撞均分给靶核内大量核子，形成达到热力学平衡的中间**复合核** $C^*$，其寿命 $\tau_C = \hbar / \Gamma \sim 10^{-15}\text{--}10^{-14}\text{ s}$（比直接飞越核直径时间 $2R/v \sim 10^{-21}\text{ s}$ 长百万倍）。由于复合核彻底“遗忘”入射道的形成历史（仅保留守恒量子数 $E, J, \pi$），核反应截面严格分解为**形成截面**与**衰变分支比**之积：

$$\sigma(a \to b) = \sigma_{\text{CN}}(a)\,\frac{\Gamma_b}{\Gamma}, \qquad \Gamma = \sum_c \Gamma_c = \Gamma_n + \Gamma_\gamma + \Gamma_f + \cdots$$

当激发能 $E^* = S_n + \frac{A}{A+1} E_{\text{lab}}$ 恰好命中复合核 $C^*$ 的某一准束缚分立能级 $E_0$ 时，$\sigma_{\text{CN}}(a)$ 骤增 3–4 个数量级——形成第 05 章重点剖析的**布莱特–维格纳核共振峰**。
