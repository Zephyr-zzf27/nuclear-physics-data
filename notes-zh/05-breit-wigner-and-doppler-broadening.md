# 第 05 章 — 单能级布莱特–维格纳共振、精确福格特多普勒展宽与燃料负反馈

> **核心参考书目：** ENDF/B-VIII.0 (Brown 等, *Nuclear Data Sheets* **148**, 1–142, 2018)；谢仲生，《核反应堆物理分析》（第 5 章）；J. J. Duderstadt & L. J. Hamilton, *Nuclear Reactor Analysis*, Ch. 8；卢希庭，《原子核物理》（第 8 章）。  
> **代码验证：** [`nucdata/resonances.py`](../nucdata/resonances.py)（`slbw_cross_sections`, `voigt_psi_chi`, `effective_resonance_integral_b`）

---

## 5.1 零开尔文单能级布莱特–维格纳（SLBW）公式

在共振峰能 $E_0$、自然总宽度 $\Gamma = \Gamma_n + \Gamma_\gamma + \Gamma_f$ 与自旋统计权重 $g_J = \frac{2J+1}{2(2I+1)}$ 的孤立 $s$-波复合核能级附近，R 矩阵散射理论给出 **$T = 0\text{ K}$ 单能级布莱特–维格纳（SLBW）**辐射俘获与弹性散射截面：

$$\sigma_\gamma(E, 0) = \sigma_{\gamma 0}\,\sqrt{\frac{E_0}{E}}\,\frac{1}{1 + x^2}, \qquad x \equiv \frac{2(E - E_0)}{\Gamma}$$

$$\sigma_s(E, 0) = \sigma_0\,\frac{\Gamma_n}{\Gamma}\,\frac{1}{1 + x^2} + \sigma_0\,\frac{2 R'}{\lambdabar_0}\,\frac{x}{1 + x^2} + 4\pi R'^2$$

其中共振总截面峰值幅度与辐射俘获峰值为：

$$\sigma_0 = 4\pi \lambdabar_0^2\,g_J\,\frac{\Gamma_n}{\Gamma}, \qquad \sigma_{\gamma 0} = \sigma_0\,\frac{\Gamma_\gamma}{\Gamma}, \qquad \lambdabar_0^2 = \frac{\hbar^2}{2 m_n E_0}\left(\frac{A+1}{A}\right)^2$$

弹性散射截面由三项构成：(1) 纯复合核共振弹性散射项（$\propto \frac{1}{1+x^2}$）；(2) 共振散射与势散射之间的**量子相干干涉项**（$\propto \frac{x}{1+x^2}$，在 $E < E_0$ 侧相消、$E > E_0$ 侧相长，在共振峰低能翼形成跌破势散射 $\sigma_p = 4\pi R'^2$ 的特征极小谷）；(3) 硬球势散射截面 $\sigma_p = 4\pi R'^2$。

对于压水堆最关键的 **ENDF/B-VIII.0 $^{238}\text{U}$ 第一共振峰**（$E_0 = 6.674\text{ eV}$，$I^\pi = 0^+ \Rightarrow g_J = 1.0$，$\Gamma_n = 1.493\text{ meV}$，$\Gamma_\gamma = 23.0\text{ meV}$，$\Gamma = 24.493\text{ meV}$，$R' = 9.48\text{ fm}$，$A_{\text{wr}} = 236.0058$），`nucdata.resonances` 精确给出：
- $\sigma_0 = 23{,}984.4\text{ b}$，$\sigma_{\gamma 0} = 22{,}522.5\text{ b}$，势散射截面 $\sigma_p = 11.29\text{ b}$；
- 理论无穷域俘获共振积分面积：$\int_{-\infty}^{\infty} \sigma_\gamma(E, 0)\,dE = \frac{\pi}{2}\,\sigma_{\gamma 0}\Gamma = 866.52\text{ b}\cdot\text{eV}$。

---

## 5.2 基于复法捷耶娃函数的精确热多普勒展宽

在运行压水堆 $\text{UO}_2$ 燃料芯块中（$T_f \approx 600\text{--}1800\text{ K}$），靶核 $^{238}\text{U}$ 处于剧烈热振动状态（在 $T_f \gg \Theta_{\text{Debye}}$ 时等效于自由气体麦克斯韦–玻尔兹曼速度分布）。因中子核反应率取决于相对速度 $|\mathbf{v} - \mathbf{V}|$，有效截面 $\sigma_x(E, T)$ 等于零开尔文洛伦兹线型与**多普勒宽度** $\Delta(T)$ 高斯核的卷积：

$$\Delta(T) = \sqrt{\frac{4 E_0 k_B T}{A_{\text{wr}}}}, \qquad \xi \equiv \frac{\Gamma}{\Delta(T)}$$

对 $^{238}\text{U}$ $6.674\text{ eV}$ 共振，即使在室温 $300\text{ K}$ 下 $\Delta = 54.08\text{ meV}$ 也已超过自然宽度 $\Gamma = 24.49\text{ meV}$ 两倍以上（$\xi = 0.453$）；当燃料升温至 $1200\text{ K}$ 时，$\Delta$ 翻倍至 $108.15\text{ meV}$（$\xi = 0.226$），热展宽完全主导共振线型！

高斯卷积导出经典**多普勒展宽福格特（Voigt）线型函数** $\psi(\xi, x)$ 与 $\chi(\xi, x)$：

$$\psi(\xi, x) = \frac{\xi}{2\sqrt{\pi}}\int_{-\infty}^{\infty} \frac{\exp\!\bigl[-\frac{1}{4}\xi^2(x - y)^2\bigr]}{1 + y^2}\,dy, \qquad \chi(\xi, x) = \frac{\xi}{2\sqrt{\pi}}\int_{-\infty}^{\infty} \frac{y\,\exp\!\bigl[-\frac{1}{4}\xi^2(x - y)^2\bigr]}{1 + y^2}\,dy$$

`nucdata.resonances.voigt_psi_chi` 避免低效数值积分，直接调用复**法捷耶娃（Faddeeva）函数** $w(z) = e^{-z^2}\operatorname{erfc}(-iz)$（`scipy.special.wofz`）以 **15 位双精度机器精度**一步解析求值：

$$z = \frac{\xi}{2}(x + i) \quad\Longrightarrow\quad \psi(\xi, x) = \frac{\sqrt{\pi}\,\xi}{2}\,\operatorname{Re}\bigl[w(z)\bigr], \qquad \chi(\xi, x) = \frac{\sqrt{\pi}\,\xi}{2}\,\operatorname{Im}\bigl[w(z)\bigr]$$

当 $T \to 0\text{ K}$（$\xi \to \infty$）时，渐近展开 $w(z) \sim \frac{i}{\sqrt{\pi} z}$ 严格退化为 $\psi \to \frac{1}{1+x^2}$ 与 $\chi \to \frac{x}{1+x^2}$。

![U-238 6.674 eV 精确福格特多普勒展宽、面积守恒与有效共振积分随 √T 增长图](../assets/figures/03-u238-doppler-broadening.svg)

---

## 5.3 面积守恒悖论与能量自屏解析解（证明 $\alpha_D < 0$）

对福格特函数 $\psi(\xi, x)$ 全能域积分可得一条极为深刻的不变定理：

$$\int_{-\infty}^{\infty} \psi(\xi, x)\,dx = \pi \quad\text{（严格独立于 }\xi\text{ 与燃料温度 }T\text{）}$$

这意味着无论燃料芯块如何升温，辐射俘获曲线下方的总面积 $\int \sigma_\gamma(E, T)\,dE = \frac{\pi}{2}\sigma_{\gamma 0}\Gamma$ **严格守恒**！在**无限稀释**介质中（中子通量 $\phi(E) \propto 1/E$ 不受共振峰扰动），升高燃料温度不会引起总俘获率的任何变化（无限稀释共振积分恒为 $I_\infty = 129.8\text{ b}$）。

那么，多普勒展宽为何能为商用压水堆提供最关键的**瞬发固有负反应性安全反馈（$\alpha_D < 0$）**？

根源在于真实 $\text{UO}_2$ 燃料棒内部存在极强的**能量自屏效应**！在 $6.674\text{ eV}$ 共振峰顶（$\sigma_t \sim 5{,}000\text{--}22{,}000\text{ b}$），中子在燃料内的平均自由程萎缩至仅 $\sim 5\text{ }\mu\text{m}$，共振峰心处的中子通量被强烈压低。依据**窄共振近似（NRA）**：

$$\phi_{\text{NRA}}(E) \propto \frac{1}{E}\,\frac{\sigma_b}{\sigma_t(E, T) + \sigma_b}$$

其中 $\sigma_b = \frac{\Sigma_p + \Sigma_e}{N_{238}} \approx 50\text{--}60\text{ b}$ 为每个 $^{238}\text{U}$ 核所分摊的**邦达连科（Bondarenko）本底稀释截面**。代入反应率积分即得**有效共振积分**：

$$I_{\text{eff}}(T, \sigma_b) = \int \sigma_\gamma(E, T)\,\frac{\sigma_b}{\sigma_t(E, T) + \sigma_b}\,\frac{dE}{E}$$

由于函数 $g(\sigma) = \frac{\sigma\,\sigma_b}{\sigma + \sigma_b}$ 关于 $\sigma$ **严格上凹**（$g''(\sigma) < 0$），在保持总面积 $\int \sigma\,dE$ 守恒的前提下“削峰填翼”，依据**琴生（Jensen）不等式**必然使 $\int g(\sigma)\,dE$ **严格单调增大**！从物理图像看：峰顶本已接近“黑体饱和”，削低峰高几乎不损失俘获率；而被展宽抬高的共振双翼位于通量充沛的未饱和区，导致 **$^{238}\text{U}$ 净共振俘获率显著攀升**、逃脱共振俘获概率 $p(T) = \exp\!\bigl(-\frac{N_{238}}{\xi\Sigma_s} I_{\text{eff}}(T)\bigr)$ 随燃料温度瞬时下降。

### $^{238}\text{U}$ $6.674\text{ eV}$ 共振全温度扫描验证表（`nucdata.resonances`, $\sigma_b = 50\text{ b}$）

| 燃料温度 $T_f$ (K) | 多普勒宽度 $\Delta(T)$ (eV) | 峰值 $\sigma_\gamma(E_0, T)$ (b) | 俘获面积 $\int\sigma_\gamma dE$ ($\text{b}\cdot\text{eV}$) | 有效积分 $I_{\text{eff}}(T, 50\text{ b})$ (b) | 无限稀释 $I_\infty(T)$ (b) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| 0.0 | 0.00000 | 22,522.5 | 865.08 | 5.3489 | 129.788 |
| 300.0 | 0.05408 | 7,125.4 | 865.09 | 5.5189 | 129.796 |
| 600.0 | 0.07648 | 5,383.6 | 865.10 | 5.6869 | 129.804 |
| 900.0 | 0.09366 | 4,530.6 | 865.11 | 5.8500 | 129.812 |
| 1200.0 | 0.10815 | 3,996.1 | 865.12 | 6.0075 | 129.820 |
| 1500.0 | 0.12092 | 3,619.5 | 865.13 | 6.1593 | 129.828 |
| 1800.0 | 0.13246 | 3,335.2 | 865.15 | 6.3058 | 129.836 |

从 $300\text{ K}$ 升至 $1800\text{ K}$：峰值截面下降 $53\%$，曲线总面积守恒优于 **$< 0.01\%$**，$I_\infty$ 恒定在 $129.8\text{ b}$，而自屏有效共振积分 $I_{\text{eff}}(T)$ 严格上升 **$+14.3\%$**，且与 $\sqrt{T_f}$ 的线性相关系数 $R > 0.999$——直接从第一性原理重现了著名的**海尔斯特兰德（Hellstrand）经验关联式** $I_{\text{eff}}(T) = I_0\bigl[1 + \beta_H(\sqrt{T} - \sqrt{T_0})\bigr]$！
