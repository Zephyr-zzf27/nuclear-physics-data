# 第 03 章 — 放射性衰变动力学、量子隧穿与贝特曼衰变链

> **核心参考书目：** 卢希庭，《原子核物理》（第 4–6 章）；K. S. Krane, *Introductory Nuclear Physics*, Ch. 6, 8–10；H. Bateman, *Proc. Cambridge Philos. Soc.* **15**, 423 (1910)。  
> **代码验证：** [`nucdata/masses.py`](../nucdata/masses.py)（`alpha_decay_q_value`, `reaction_q_value`, `AME2020`）

---

## 3.1 自发衰变能量判据与原子质量过剩公式

母核 $(Z, A)$ 能够发生自发衰变的充要能量条件为衰变能 **$Q > 0$**。利用中性原子质量过剩 $\Delta(Z, A)$，四类基本放射性衰变的精确能量判据如下：

1. **$\alpha$ 衰变：** $(Z, A) \to (Z-2, A-4) + {^{4}\text{He}}$
   $$Q_\alpha = \Delta(Z, A) - \Delta(Z-2, A-4) - \Delta(^{4}\text{He}) > 0$$
2. **负贝塔（$\beta^-$）衰变：** $(Z, A) \to (Z+1, A) + e^- + \bar{\nu}_e$
   $$Q_{\beta^-} = \Delta(Z, A) - \Delta(Z+1, A) > 0$$
   *（出射电子静质量恰好与子核中性原子增加的 1 个轨道电子相抵。）*
3. **正电子（$\beta^+$）衰变：** $(Z, A) \to (Z-1, A) + e^+ + \nu_e$
   $$Q_{\beta^+} = \Delta(Z, A) - \Delta(Z-1, A) - 2 m_e c^2 > 0, \qquad 2 m_e c^2 = 1.022\,00\text{ MeV}$$
4. **轨道电子俘获（EC）：** $(Z, A) + e^- \to (Z-1, A) + \nu_e$
   $$Q_{\text{EC}} = \Delta(Z, A) - \Delta(Z-1, A) - B_K > 0$$
   其中 $B_K$ 为子核 $K$ 壳层电子结合能（数 keV 至 $\sim 100\text{ keV}$）。

![核素图中的锕系 α 衰变区与丰中子裂变产物 β- 衰变链](../assets/figures/02-nuclide-stability-valley.svg)

---

## 3.2 $\alpha$ 衰变两体运动学与伽莫夫量子隧穿理论

静止母核发生两体 $\alpha$ 衰变时，动量守恒（$\mathbf{p}_\alpha + \mathbf{p}_D = 0$）决定衰变能 $Q_\alpha$ 按质量反比分配给 $\alpha$ 粒子与反冲子核：

$$T_\alpha = Q_\alpha\,\frac{M_D}{M_D + M_\alpha} \approx Q_\alpha\,\frac{A - 4}{A}, \qquad T_D = Q_\alpha\,\frac{M_\alpha}{M_D + M_\alpha} \approx Q_\alpha\,\frac{4}{A}$$

由 `nucdata.masses.alpha_decay_q_value` 计算的核燃料循环代表性 $\alpha$ 核素精确参数：

| 母核 $\to$ 子核 | $Q_\alpha$ (MeV) | $\alpha$ 动能 $T_\alpha$ (MeV) | 子核反冲能 $T_D$ (keV) | 半衰期 $T_{1/2}$ |
| :--- | :---: | :---: | :---: | :--- |
| $^{238}\text{U} \to {^{234}\text{Th}} + \alpha$ | 4.269 | 4.197 | 71.7 | $4.468 \times 10^9\text{ y}$ |
| $^{235}\text{U} \to {^{231}\text{Th}} + \alpha$ | 4.677 | 4.597 | 79.6 | $7.038 \times 10^8\text{ y}$ |
| $^{239}\text{Pu} \to {^{235}\text{U}} + \alpha$ | 5.244 | 5.157 | 87.8 | $2.411 \times 10^4\text{ y}$ |

令人震撼的是：$Q_\alpha$ 仅从 $^{238}\text{U}$ 的 $4.27\text{ MeV}$ 增至 $^{239}\text{Pu}$ 的 $5.24\text{ MeV}$（增幅仅 $23\%$），半衰期却剧烈缩短了**五个数量级**！其本质是 $\alpha$ 粒子在核半径 $R$ 与经典转折点 $b = \frac{2 Z_D e^2}{4\pi\varepsilon_0 Q_\alpha} \approx 50\text{--}60\text{ fm}$ 之间穿透库仑势垒的 **WKB 量子隧穿效应**：

$$\lambda_\alpha = f_{\text{hit}}\,P_{\text{tunnel}} \approx \frac{v_\alpha}{2R}\,\exp(-2G)$$

其中**伽莫夫（Gamow）因子**为：

$$2G = \frac{2}{\hbar}\int_R^b \sqrt{2\mu\bigl(V_C(r) - Q_\alpha\bigr)}\,dr = \frac{4\pi Z_D e^2}{4\pi\varepsilon_0 \hbar v_\alpha} - \frac{8}{\hbar}\sqrt{\frac{2\mu Z_D e^2 R}{4\pi\varepsilon_0}} \approx 3.975\,\frac{Z_D}{\sqrt{Q_\alpha\,[\text{MeV}]}} - 2.97\,\sqrt{Z_D R\,[\text{fm}]}$$

两端取对数即严格推导出著名的经验**盖革–努塔尔定律**（Geiger–Nuttall law）：$\log_{10} T_{1/2} = A(Z_D) + B(Z_D)\,Q_\alpha^{-1/2}$。

---

## 3.3 $\beta$ 衰变费米理论与连续电子能谱

与单能离散的 $\alpha$ 线谱不同，$\beta^-$ 衰变是由 $W^-$ 玻色子媒介的**三体弱相互作用**（$n \to p + e^- + \bar{\nu}_e$），衰变能 $Q_{\beta^-}$ 在电子与反中微子间连续分配。依据费米黄金定则，电子微分动量谱为：

$$\frac{d\lambda}{dp_e} = \frac{G_F^2 |M_{fi}|^2}{2\pi^3 \hbar^7 c^3}\,F(Z_D, E_e)\,p_e^2\,(Q_{\beta^-} - T_e)^2$$

其中 $F(Z_D, E_e)$ 为考虑子核库仑场畸变的**费米函数**，$|M_{fi}|^2$ 为核跃迁矩阵元（费米型 $\Delta J = 0$，伽莫夫–特勒型 $\Delta J = 0, \pm 1$）。

- **允许跃迁与禁戒跃迁：** 比较半衰期 $\log_{10}(ft)$ 清晰区分跃迁级次——允许跃迁为 $3.5\text{--}6.0$（如 $^{135}\text{I} \to {^{135}\text{Xe}}$），禁戒跃迁因离心势垒抑制常 $> 7$（如 $^{90}\text{Sr}$，$T_{1/2} = 28.91\text{ y}$）。
- **反中微子能量逃逸：** 反中微子平均带走约 $\frac{2}{3} Q_{\beta^-}$ 并毫无阻碍地穿透反应堆压力容器与安全壳，致使单次裂变 $\sim 210\text{ MeV}$ 总释能中仅有 **$\approx 200\text{ MeV}$** 可在堆芯内转化为可回收热能。

---

## 3.4 $\gamma$ 多极跃迁与反应堆辐射屏蔽源项

处于激发态的子核通过电磁多极辐射（电多极 $E\lambda$、磁多极 $M\lambda$，$\lambda \ge 1$，因光子自旋 $s=1$ 严格禁止 $0 \to 0$ 单光子跃迁）退激，服从宇称选择定则：

$$\pi(E\lambda) = (-1)^\lambda, \qquad \pi(M\lambda) = (-1)^{\lambda+1}$$

在反应堆辐射屏蔽工程（支柱 06 `radiation-shielding-kit`）中，三类 $\gamma$ 核素主导不同工况的剂量率：
- **$^{16}\text{N}$**（$T_{1/2} = 7.13\text{ s}$，$6.129\text{ MeV}$ $E3$ 硬 $\gamma$）：主导满功率运行期一回路主管道外照射剂量。
- **$^{60}\text{Co}$**（$T_{1/2} = 5.271\text{ y}$，$1.173\text{ / }1.332\text{ MeV}$ $E2$ 级联 $\gamma$）：主导停堆换料大修期腐蚀产物沉积剂量。
- **$^{137}\text{Cs} \to {^{137m}\text{Ba}}$**（$T_{1/2} = 30.08\text{ y}$，$661.7\text{ keV}$ $M4$ 同质异能跃迁）：主导乏燃料贮存与转运容器屏蔽设计。

---

## 3.5 贝特曼（Bateman）级联衰变方程与平衡规律

对于线性级联衰变链 $N_1 \xrightarrow{\lambda_1} N_2 \xrightarrow{\lambda_2} \cdots \xrightarrow{\lambda_k} N_k$：

$$\frac{dN_1}{dt} = -\lambda_1 N_1, \qquad \frac{dN_k}{dt} = \lambda_{k-1} N_{k-1} - \lambda_k N_k \quad (k \ge 2)$$

在初值 $N_1(0) = N_{10}$、$N_k(0) = 0$（$k \ge 2$）下，精确**贝特曼解析解**为：

$$N_k(t) = N_{10}\left(\prod_{i=1}^{k-1} \lambda_i\right)\sum_{j=1}^{k}\frac{e^{-\lambda_j t}}{\displaystyle\prod_{m=1,\;m\neq j}^{k}(\lambda_m - \lambda_j)}$$

核工程中两类极限平衡与一类瞬态毒物链最具代表性：
- **长期平衡（$\lambda_1 \ll \lambda_2$）：** 如 $^{90}\text{Sr}$（$28.91\text{ y}$）$\to {^{90}\text{Y}}$（$64.05\text{ h}$），约经 $7\,T_{1/2}(^{90}\text{Y}) \approx 19\text{ d}$ 后子体活度严格等于母体活度：$A_2(t) = \lambda_2 N_2(t) \approx \lambda_1 N_1(t)$。
- **暂时平衡（$\lambda_1 < \lambda_2$）：** 如 $^{140}\text{Ba}$（$12.75\text{ d}$）$\to {^{140}\text{La}}$（$40.28\text{ h}$），平衡后子体活度恒高于母体活度 $\frac{\lambda_2}{\lambda_2 - \lambda_1} = 1.151$ 倍。
- **$^{135}\text{I} \to {^{135}\text{Xe}}$ 停堆碘坑：** 在 $^{135}\text{I}$（$6.58\text{ h}$）$\to {^{135}\text{Xe}}$（$9.14\text{ h}$）贝特曼方程中耦合中子烧毁项 $\sigma_{a,\text{Xe}}\phi$，即导出支柱 03（`reactor-physics-atlas`）所求解的经典停堆氙毒峰值与空间氙振荡问题。
