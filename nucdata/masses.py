"""Nuclear Masses, Bethe-Weizsaecker SEMF, Shell Closure, and Reaction Kinematics.

Canonical data & formula references:
  - AME2020: Wang et al., Chinese Physics C 45, 030003 (2021)
  - K. S. Krane, Introductory Nuclear Physics (John Wiley & Sons, 1988)
  - Xiting Lu (卢希庭), Nuclear Physics (原子核物理, Atomic Energy Press)

All energies are expressed in MeV and masses in unified atomic mass units (u)
unless explicitly specified.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
import math
import numpy as np

# CODATA 2018 / AME2020 fundamental nuclear constants
AMU_MEV: float = 931.49410242          # 1 u * c^2 (MeV)
ME_MEV: float = 0.51099895000          # Electron rest energy (MeV)
DELTA_N_MEV: float = 8.0713181         # Free neutron mass excess (MeV)
DELTA_H1_MEV: float = 7.288971064      # Neutral H-1 atomic mass excess (MeV)
MN_MEV: float = AMU_MEV + DELTA_N_MEV  # Neutron rest energy (MeV)
MH1_MEV: float = AMU_MEV + DELTA_H1_MEV

# Nuclear shell-model magic numbers (Mayer & Jensen spin-orbit coupling)
MAGIC_NUMBERS: Tuple[int, ...] = (2, 8, 20, 28, 50, 82, 126)

# Bethe-Weizsaecker SEMF canonical parameters (MeV)
# Least-squares baseline matched to Krane / Lu Xiting liquid-drop curve so shell-closure
# residuals B_AME2020 - B_SEMF peak sharply at doubly-magic Z,N in {2, 8, 20, 28, 50, 82, 126}
SEMF_DEFAULT_PARAMS: Dict[str, float] = {
    "a_v": 15.56,   # Volume binding term (MeV)
    "a_s": 17.23,   # Surface tension term (MeV)
    "a_c": 0.700,   # Coulomb repulsion term (MeV)
    "a_a": 23.285,  # Asymmetry (Pauli + isospin) term (MeV)
    "a_p": 12.0,    # Pairing coefficient a_p * A^(-1/2) (MeV)
}


@dataclass(frozen=True)
class Nuclide:
    """Evaluated AME2020 atomic mass entry and nuclear structure metadata."""

    symbol: str           # e.g. "U-235", "Fe-56", "n"
    element: str          # e.g. "U", "Fe", "n"
    Z: int                # Proton number
    A: int                # Mass number
    mass_excess_mev: float  # Atomic mass excess Delta = (M - A*u)*c^2 (MeV)
    half_life: str        # Human-readable half-life or "stable"
    decay_mode: str       # Primary decay mode ("stable", "beta-", "alpha", "EC/beta+", etc.)
    category: str         # Role tag: "light", "structural", "fission_product", "poison", "actinide", "magic"
    note_en: str = ""
    note_zh: str = ""

    @property
    def N(self) -> int:
        """Neutron number N = A - Z."""
        return self.A - self.Z

    @property
    def atomic_mass_u(self) -> float:
        """Neutral atomic mass in unified atomic mass units (u)."""
        return self.A + self.mass_excess_mev / AMU_MEV

    @property
    def atomic_mass_mev(self) -> float:
        """Neutral atomic rest energy M(Z, A) c^2 in MeV."""
        return self.A * AMU_MEV + self.mass_excess_mev

    @property
    def binding_energy_mev(self) -> float:
        """Total nuclear binding energy B(Z, A) in MeV (AME2020 convention)."""
        if self.A <= 1:
            return 0.0
        return self.Z * DELTA_H1_MEV + self.N * DELTA_N_MEV - self.mass_excess_mev

    @property
    def binding_per_nucleon_mev(self) -> float:
        """Mean binding energy per nucleon B(Z, A) / A in MeV."""
        if self.A <= 0:
            return 0.0
        return self.binding_energy_mev / self.A

    @property
    def is_proton_magic(self) -> bool:
        return self.Z in MAGIC_NUMBERS

    @property
    def is_neutron_magic(self) -> bool:
        return self.N in MAGIC_NUMBERS

    @property
    def is_doubly_magic(self) -> bool:
        return self.is_proton_magic and self.is_neutron_magic


# Curated AME2020 dataset of 72 key reactor, fusion, magic, shielding, and decay nuclides
_RAW_AME2020: Tuple[Nuclide, ...] = (
    # Fundamental & Light / Fusion / Moderator / Absorber / Activation
    Nuclide("n", "n", 0, 1, 8.0713181, "613.9 s", "beta-", "light",
            "Free neutron; chain-reaction carrier", "自由中子；核链式反应载体"),
    Nuclide("H-1", "H", 1, 1, 7.28897106, "stable", "stable", "light",
            "Protium; primary PWR light-water moderator nucleus", "氕；压水堆轻水慢化剂核心核素"),
    Nuclide("H-2", "H", 1, 2, 13.13572290, "stable", "stable", "light",
            "Deuterium (D); heavy-water moderator & D-T fusion fuel", "氘；重水慢化剂与 D-T 聚变燃料"),
    Nuclide("H-3", "H", 1, 3, 14.94981090, "12.32 y", "beta-", "light",
            "Tritium (T); D-T fusion fuel (Q = 17.59 MeV)", "氚；D-T 聚变燃料（Q = 17.59 MeV）"),
    Nuclide("He-3", "He", 2, 3, 14.93121888, "stable", "stable", "light",
            "Thermal neutron detector gas (sigma_a = 5330 b)", "热中子探测器工作气体（σ_a = 5330 b）"),
    Nuclide("He-4", "He", 2, 4, 2.42491587, "stable", "stable", "magic",
            "Doubly-magic alpha particle (Z=2, N=2); B/A = 7.074 MeV", "双幻数 α 粒子（Z=2, N=2）；B/A = 7.074 MeV"),
    Nuclide("Li-6", "Li", 3, 6, 14.0868789, "stable", "stable", "light",
            "Tritium-breeding blanket nuclide Li-6(n,alpha)T", "聚变产氚包层核素 Li-6(n,α)T"),
    Nuclide("Li-7", "Li", 3, 7, 14.907105, "stable", "stable", "light",
            "PWR primary pH control (LiOH) & B-10(n,alpha) product", "压水堆一回路 pH 调节剂及 B-10(n,α) 产物"),
    Nuclide("Be-9", "Be", 4, 9, 11.348453, "stable", "stable", "light",
            "Neutron reflector & (n,2n) neutron multiplier", "中子反射层与 (n,2n) 中子倍增材料"),
    Nuclide("B-10", "B", 5, 10, 12.050609, "stable", "stable", "poison",
            "PWR soluble boric acid & B4C control absorber (3840 b)", "压水堆可溶硼与 B4C 控制棒吸收体（3840 b）"),
    Nuclide("B-11", "B", 5, 11, 8.667707, "stable", "stable", "light",
            "Major natural boron isotope (80.1%); low capture", "天然硼主要同位素（80.1%）；吸收截面低"),
    Nuclide("C-12", "C", 6, 12, 0.000000, "stable", "stable", "light",
            "Atomic mass standard (Delta = 0); HTGR graphite moderator", "原子质量基准（Δ = 0）；高温气冷堆石墨慢化剂"),
    Nuclide("C-13", "C", 6, 13, 3.1250087, "stable", "stable", "light",
            "Minor graphite isotope (1.07%)", "石墨次要稳定同位素（1.07%）"),
    Nuclide("C-14", "C", 6, 14, 3.019893, "5700 y", "beta-", "light",
            "Activated via N-14(n,p) and O-17(n,alpha) in PWR coolant", "压水堆冷却剂中经 N-14(n,p) 与 O-17(n,α) 活化产生"),
    Nuclide("N-14", "N", 7, 14, 2.8634167, "stable", "stable", "light",
            "Odd-odd stable light nucleus", "奇奇稳定轻核"),
    Nuclide("N-15", "N", 7, 15, 0.1014387, "stable", "stable", "magic",
            "Magic neutron closure N=8", "中子幻数闭壳核（N=8）"),
    Nuclide("N-16", "N", 7, 16, 5.6838, "7.13 s", "beta-", "light",
            "PWR coolant fast activation O-16(n,p)N-16 -> 6.129 MeV gamma", "压水堆冷却剂快中子活化产物，发射 6.129 MeV 硬 γ"),
    Nuclide("O-16", "O", 8, 16, -4.7370013, "stable", "stable", "magic",
            "Doubly-magic (Z=8, N=8); H2O & UO2 constituent", "双幻核（Z=8, N=8）；轻水与 UO2 燃料主要成分"),
    Nuclide("O-17", "O", 8, 17, -0.8087636, "stable", "stable", "light",
            "Single neutron outside O-16 closed core (1d5/2)", "O-16 双幻闭壳外单中子核（1d5/2）"),
    Nuclide("O-18", "O", 8, 18, -0.7828156, "stable", "stable", "light",
            "Two valence neutrons outside O-16 core", "O-16 闭壳外双价中子核"),
    Nuclide("F-19", "F", 9, 19, -1.4874442, "stable", "stable", "light",
            "UF6 enrichment gas & molten-salt fluoride carrier", "UF6 铀浓缩气体与熔盐堆氟化物载盐核素"),
    Nuclide("Ne-20", "Ne", 10, 20, -7.0419306, "stable", "stable", "light",
            "5-alpha cluster light nucleus", "五 α 团簇轻核"),
    Nuclide("Na-23", "Na", 11, 23, -9.5298525, "stable", "stable", "structural",
            "Liquid-metal fast reactor (SFR) coolant", "钠冷快堆（SFR）液态金属冷却剂"),
    Nuclide("Mg-24", "Mg", 12, 24, -13.933569, "stable", "stable", "structural",
            "Na-24 beta- decay daughter", "Na-24 β- 衰变稳定子核"),
    Nuclide("Al-27", "Al", 13, 27, -17.19686, "stable", "stable", "structural",
            "Research-reactor MTR fuel cladding", "研究堆板状燃料铝包壳材料"),
    Nuclide("Si-28", "Si", 14, 28, -21.492794, "stable", "stable", "structural",
            "Concrete shielding aggregate & SiC ATF cladding", "混凝土屏蔽骨料与 SiC 事故容错包壳"),
    Nuclide("S-32", "S", 16, 32, -26.015533, "stable", "stable", "structural",
            "Fast-neutron activation foil S-32(n,p)P-32", "快中子活化箔探测器 S-32(n,p)P-32"),
    Nuclide("Ca-40", "Ca", 20, 40, -34.84637, "stable", "stable", "magic",
            "Doubly-magic (Z=20, N=20); heaviest stable Z=N nucleus", "双幻核（Z=20, N=20）；最重稳定 Z=N 核素"),
    Nuclide("Ca-48", "Ca", 20, 48, -44.22476, "stable", "stable", "magic",
            "Neutron-rich doubly-magic nucleus (Z=20, N=28)", "丰中子双幻核（Z=20, N=28）"),

    # Structural / Iron Peak / Shielding / Activation
    Nuclide("Cr-52", "Cr", 24, 52, -55.4192, "stable", "stable", "structural",
            "Magic N=28; stainless steel 304/316 alloy constituent", "中子幻数 N=28；304/316 不锈钢核心合金元素"),
    Nuclide("Mn-55", "Mn", 25, 55, -57.7124, "stable", "stable", "structural",
            "RPV steel alloying element; thermal activation detector", "压力容器钢合金元素；热中子活化探测器"),
    Nuclide("Fe-56", "Fe", 26, 56, -60.60706, "stable", "stable", "structural",
            "Iron-peak reference (B/A = 8.790 MeV); RPV & shield steel", "铁峰基准核（B/A = 8.790 MeV）；压力容器与屏蔽钢"),
    Nuclide("Ni-56", "Ni", 28, 56, -53.9069, "6.075 d", "EC/beta+", "magic",
            "Doubly-magic (Z=28, N=28) supernova benchmark nucleus", "双幻核（Z=28, N=28）天体核物理基准核"),
    Nuclide("Ni-58", "Ni", 28, 58, -60.2287, "stable", "stable", "structural",
            "Magic Z=28; Inconel / stainless steel & fast (n,p) monitor", "质子幻数 Z=28；镍基合金与快中子剂量片"),
    Nuclide("Co-59", "Co", 27, 59, -62.2297, "stable", "stable", "structural",
            "Trace corrosion product precursor to Co-60", "一回路腐蚀产物中 Co-60 活化前体"),
    Nuclide("Co-60", "Co", 27, 60, -61.6504, "5.271 y", "beta-", "structural",
            "Dominant outage dose nuclide (1.173 & 1.332 MeV gammas)", "大修主导剂量核素（1.173 与 1.332 MeV γ）"),
    Nuclide("Ni-60", "Ni", 28, 60, -64.4732, "stable", "stable", "structural",
            "Magic Z=28; Co-60 decay daughter", "质子幻数 Z=28；Co-60 衰变稳定子核"),
    Nuclide("Ni-62", "Ni", 28, 62, -66.7464, "stable", "stable", "structural",
            "Global maximum of binding energy per nucleon (8.795 MeV/A)", "自然界比结合能最高核素（8.795 MeV/核子）"),
    Nuclide("Cu-63", "Cu", 29, 63, -65.5798, "stable", "stable", "structural",
            "RPV weld embrittlement impurity & activation foil", "压力容器焊缝脆化敏感元素与活化箔"),

    # Fission Products, Cladding, Magic Z=50 / N=50 / N=82, Reactor Poisons
    Nuclide("Kr-89", "Kr", 36, 89, -66.535, "3.15 m", "beta-", "fission_product",
            "Short-lived light-peak fission noble gas", "轻峰短寿命裂变惰性气体"),
    Nuclide("Sr-90", "Sr", 38, 90, -85.9419, "28.91 y", "beta-", "fission_product",
            "High-yield light-peak fission product (Y ~ 5.8%)", "轻峰高产额长寿命裂变产物（Y ≈ 5.8%）"),
    Nuclide("Y-90", "Y", 39, 90, -86.4877, "64.05 h", "beta-", "fission_product",
            "Sr-90 secular-equilibrium daughter (2.28 MeV beta-)", "Sr-90 长期平衡子体（2.28 MeV 硬 β-）"),
    Nuclide("Zr-90", "Zr", 40, 90, -88.7725, "stable", "stable", "magic",
            "Magic N=50; low-absorption Zircaloy-4 cladding matrix", "中子幻数 N=50；低吸收锆-4 燃料包壳基体"),
    Nuclide("Zr-91", "Zr", 40, 91, -87.8957, "stable", "stable", "structural",
            "Zircaloy cladding isotope", "锆合金包壳稳定同位素"),
    Nuclide("Kr-92", "Kr", 36, 92, -68.769, "1.84 s", "beta-", "fission_product",
            "Canonical prompt light fission fragment paired with Ba-141", "与 Ba-141 配对的典型瞬发轻裂变碎片"),
    Nuclide("Zr-92", "Zr", 40, 92, -88.4591, "stable", "stable", "structural",
            "Stable A=92 beta-decay chain end-product", "A=92 裂变 β- 衰变链稳定终产物"),
    Nuclide("Mo-95", "Mo", 42, 95, -87.7094, "stable", "stable", "fission_product",
            "Stable fission product at light peak maximum (A=95)", "轻峰峰值位置稳定裂变产物（A=95）"),
    Nuclide("Tc-99", "Tc", 43, 99, -87.3231, "2.11e5 y", "beta-", "fission_product",
            "Long-lived fission product (Y = 6.11%); spent-fuel radiotoxicity", "长寿命裂变产物（Y = 6.11%）；乏燃料长期毒性源"),
    Nuclide("Ag-107", "Ag", 47, 107, -88.404, "stable", "stable", "poison",
            "PWR Ag-In-Cd control rod resonance absorber", "压水堆银铟镉（Ag-In-Cd）控制棒共振吸收核素"),
    Nuclide("Cd-113", "Cd", 48, 113, -89.048, "8.0e15 y", "beta-", "poison",
            "Defines 0.5 eV cadmium cutoff (sigma_a = 20,600 b)", "镉截止能量（~0.5 eV）基准强吸收核素"),
    Nuclide("Sn-120", "Sn", 50, 120, -91.098, "stable", "stable", "magic",
            "Magic proton closure Z=50; Zircaloy alloying element", "质子幻数闭壳 Z=50；锆合金微量强化元素"),
    Nuclide("I-131", "I", 53, 131, -87.443, "8.025 d", "beta-", "fission_product",
            "Volatile fission product governing LOCA source term", "失水事故源项主导挥发性裂变产物"),
    Nuclide("Sn-132", "Sn", 50, 132, -76.547, "39.7 s", "beta-", "magic",
            "Doubly-magic (Z=50, N=82) shell anchor of asymmetric fission", "双幻核（Z=50, N=82）；非对称裂变重峰壳层锚点"),
    Nuclide("I-135", "I", 53, 135, -83.788, "6.58 h", "beta-", "fission_product",
            "Precursor driving post-shutdown Xe-135 iodine pit", "驱动停堆后 Xe-135 碘坑效应的母核"),
    Nuclide("Xe-135", "Xe", 54, 135, -86.413, "9.14 h", "beta-", "poison",
            "Strongest thermal neutron poison (sigma_a = 2.65 Mb)", "最强热中子裂变毒物（σ_a = 2.65×10^6 b）"),
    Nuclide("Cs-135", "Cs", 55, 135, -87.581, "1.33e6 y", "beta-", "fission_product",
            "Long-lived Xe-135 beta-decay daughter", "Xe-135 β- 衰变长寿命子体"),
    Nuclide("Cs-137", "Cs", 55, 137, -86.5456, "30.08 y", "beta-", "fission_product",
            "Heavy-peak fission product (Y = 6.19%); 661.7 keV gamma", "重峰长寿命裂变产物（Y = 6.19%）；661.7 keV γ 源"),
    Nuclide("Ba-137", "Ba", 56, 137, -87.7215, "stable", "stable", "fission_product",
            "Cs-137 decay daughter via Ba-137m isomer", "Cs-137 经 Ba-137m 同质异能态衰变的稳定子核"),
    Nuclide("Ba-140", "Ba", 56, 140, -83.285, "12.75 d", "beta-", "fission_product",
            "Heavy-peak fission product (A=140 peak center)", "重峰中心高产额裂变产物（A=140）"),
    Nuclide("Ba-141", "Ba", 56, 141, -79.733, "18.27 m", "beta-", "fission_product",
            "Canonical prompt heavy fission fragment paired with Kr-92", "与 Kr-92 配对的典型瞬发重裂变碎片"),
    Nuclide("Pr-141", "Pr", 59, 141, -86.018, "stable", "stable", "magic",
            "Magic N=82; stable A=141 fission chain end-product", "中子幻数 N=82；A=141 裂变链稳定终产物"),
    Nuclide("Pm-149", "Pm", 61, 149, -76.064, "53.08 h", "beta-", "fission_product",
            "Precursor of stable Sm-149 permanent fission poison", "稳定裂变毒物 Sm-149 的衰变母核"),
    Nuclide("Sm-149", "Sm", 62, 149, -77.136, "stable", "stable", "poison",
            "Stable fission poison (sigma_a = 40,140 b; Y = 1.08%)", "稳定强裂变毒物（σ_a = 40,140 b；Y = 1.08%）"),
    Nuclide("Gd-155", "Gd", 64, 155, -72.071, "stable", "stable", "poison",
            "Integral fuel burnable absorber (sigma_a = 60,900 b)", "燃料芯块内可燃毒物（σ_a = 60,900 b）"),
    Nuclide("Gd-157", "Gd", 64, 157, -70.824, "stable", "stable", "poison",
            "Integral fuel burnable absorber (sigma_a = 254,000 b)", "燃料芯块内可燃毒物（σ_a = 254,000 b）"),

    # Heavy Shielding, Doubly-Magic Pb-208, and Actinide Fuel Cycle
    Nuclide("W-184", "W", 74, 184, -45.706, "stable", "stable", "structural",
            "High-Z gamma shield & tokamak fusion divertor armor", "高 Z 伽马屏蔽材料与聚变偏滤器装甲"),
    Nuclide("Au-197", "Au", 79, 197, -31.1397, "stable", "stable", "structural",
            "Epithermal neutron flux standard (4.906 eV resonance)", "超热中子通量标定标准箔（4.906 eV 共振峰）"),
    Nuclide("Pb-208", "Pb", 82, 208, -21.7485, "stable", "stable", "magic",
            "Heaviest stable doubly-magic nucleus (Z=82, N=126); gamma shield", "最重稳定双幻核（Z=82, N=126）；经典 γ 屏蔽材料"),
    Nuclide("Bi-209", "Bi", 83, 209, -18.2585, "2.01e19 y", "alpha", "magic",
            "Magic N=126; lead-bismuth eutectic (LBE) fast-reactor coolant", "中子幻数 N=126；铅铋共晶（LBE）快堆冷却剂"),
    Nuclide("Ra-226", "Ra", 88, 226, 23.669, "1600 y", "alpha", "actinide",
            "Classical alpha emitter in the U-238 decay series", "U-238 天然衰变系经典 α 辐射体"),
    Nuclide("Th-231", "Th", 90, 231, 33.817, "25.52 h", "beta-", "actinide",
            "U-235 alpha-decay daughter", "U-235 α 衰变子核"),
    Nuclide("Th-232", "Th", 90, 232, 35.447, "1.40e10 y", "alpha", "actinide",
            "Fertile thorium-cycle feedstock breeding U-233", "钍铀循环可增殖核素（增殖 U-233）"),
    Nuclide("Th-233", "Th", 90, 233, 38.732, "21.83 m", "beta-", "actinide",
            "Compound/capture product of Th-232 + n", "Th-232 俘获中子后的短寿命中间核"),
    Nuclide("Pa-233", "Pa", 91, 233, 37.489, "26.98 d", "beta-", "actinide",
            "Intermediate holdup nuclide in Th-232 -> U-233 breeding", "Th-232 -> U-233 增殖链关键中间核（T1/2 = 27.0 d）"),
    Nuclide("U-233", "U", 92, 233, 36.919, "1.592e5 y", "alpha", "actinide",
            "Thermally fissile actinide (eta = 2.29 in thermal spectrum)", "热谱易裂变锕系核素（热中子 η = 2.29）"),
    Nuclide("Th-234", "Th", 90, 234, 40.614, "24.10 d", "beta-", "actinide",
            "U-238 alpha-decay daughter", "U-238 α 衰变子核"),
    Nuclide("U-234", "U", 92, 234, 38.146, "2.455e5 y", "alpha", "actinide",
            "Compound nucleus of U-233 + n (S_n = 6.84 MeV)", "U-233 + n 复合核（中子分离能 S_n = 6.84 MeV）"),
    Nuclide("U-235", "U", 92, 235, 40.9188, "7.038e8 y", "alpha", "actinide",
            "Primary PWR fissile fuel (sigma_f = 585.1 b at 0.0253 eV)", "压水堆主力易裂变燃料（0.0253 eV 下 σ_f = 585.1 b）"),
    Nuclide("U-236", "U", 92, 236, 42.4449, "2.342e7 y", "alpha", "actinide",
            "Compound nucleus of U-235 + n (S_n = 6.55 MeV > E_f = 5.7 MeV)", "U-235 + n 复合核（S_n = 6.55 MeV > 裂变势垒 5.7 MeV）"),
    Nuclide("U-238", "U", 92, 238, 47.3078, "4.468e9 y", "alpha", "actinide",
            "Primary fertile fuel; 6.674 eV resonance governs Doppler feedback", "主力可转换核素；6.674 eV 共振主导燃料多普勒负反馈"),
    Nuclide("U-239", "U", 92, 239, 50.5733, "23.45 m", "beta-", "actinide",
            "Compound nucleus of U-238 + n (S_n = 4.81 MeV < E_f = 6.2 MeV)", "U-238 + n 复合核（S_n = 4.81 MeV < 裂变势垒 6.2 MeV）"),
    Nuclide("Np-239", "Np", 93, 239, 49.310, "2.356 d", "beta-", "actinide",
            "Intermediate breeding nuclide U-238(n,g)U-239 -> Np-239 -> Pu-239", "U-238 增殖 Pu-239 链中间核（T1/2 = 2.36 d）"),
    Nuclide("Pu-239", "Pu", 94, 239, 48.5882, "2.411e4 y", "alpha", "actinide",
            "Bred fissile fuel (0.296 eV resonance; ~1/3 of late-cycle PWR power)", "增殖易裂变燃料（0.296 eV 共振；寿期末贡献约 1/3 功率）"),
    Nuclide("Pu-240", "Pu", 94, 240, 50.1257, "6561 y", "alpha", "actinide",
            "Compound nucleus of Pu-239 + n (S_n = 6.53 MeV); 1.056 eV capture resonance", "Pu-239 + n 复合核（S_n = 6.53 MeV）；1.056 eV 强共振"),
    Nuclide("Pu-241", "Pu", 94, 241, 52.9557, "14.33 y", "beta-", "actinide",
            "Fissile plutonium isotope (sigma_f = 1012 b; 20.8 keV beta-)", "易裂变钚同位素（σ_f = 1012 b；20.8 keV 软 β- 衰变）"),
    Nuclide("Pu-242", "Pu", 94, 242, 54.7172, "3.75e5 y", "alpha", "actinide",
            "Even-even fertile plutonium isotope", "偶偶可转换钚同位素"),
    Nuclide("Am-241", "Am", 95, 241, 52.9349, "432.6 y", "alpha", "actinide",
            "Minor actinide from Pu-241 decay; 59.5 keV gamma", "Pu-241 衰变次锕系产物；59.5 keV γ 源"),
)

AME2020: Dict[str, Nuclide] = {nuc.symbol: nuc for nuc in _RAW_AME2020}
AME2020_BY_ZA: Dict[Tuple[int, int], Nuclide] = {(nuc.Z, nuc.A): nuc for nuc in _RAW_AME2020}


def get_nuclide(key: str | Tuple[int, int]) -> Nuclide:
    """Lookup an evaluated AME2020 nuclide by symbol (e.g. 'U-235') or (Z, A) tuple."""
    if isinstance(key, tuple):
        if key not in AME2020_BY_ZA:
            raise KeyError(f"Nuclide (Z={key[0]}, A={key[1]}) not found in AME2020 subset.")
        return AME2020_BY_ZA[key]
    if key not in AME2020:
        raise KeyError(f"Nuclide '{key}' not found in AME2020 subset.")
    return AME2020[key]


def semf_pairing_term(Z: int, A: int, a_p: float = SEMF_DEFAULT_PARAMS["a_p"]) -> float:
    """Bethe-Weizsaecker pairing term delta(Z, A) in MeV."""
    if A <= 0:
        return 0.0
    N = A - Z
    if Z % 2 == 0 and N % 2 == 0:
        return float(a_p * (A ** -0.5))
    if Z % 2 == 1 and N % 2 == 1:
        return float(-a_p * (A ** -0.5))
    return 0.0


def semf_binding_energy(
    Z: int,
    A: int,
    params: Optional[Dict[str, float]] = None,
) -> float:
    """Bethe-Weizsaecker Semi-Empirical Mass Formula binding energy B_SEMF(Z, A) in MeV."""
    if A <= 1:
        return 0.0
    p = SEMF_DEFAULT_PARAMS if params is None else params
    vol = p["a_v"] * A
    surf = p["a_s"] * (A ** (2.0 / 3.0))
    coul = p["a_c"] * Z * (Z - 1) / (A ** (1.0 / 3.0))
    asym = p["a_a"] * ((A - 2 * Z) ** 2) / A
    pair = semf_pairing_term(Z, A, p["a_p"])
    return float(vol - surf - coul - asym + pair)


def semf_binding_per_nucleon(
    Z: int,
    A: int,
    params: Optional[Dict[str, float]] = None,
) -> float:
    """SEMF binding energy per nucleon B_SEMF(Z, A) / A in MeV."""
    if A <= 0:
        return 0.0
    return semf_binding_energy(Z, A, params=params) / A


def shell_residual_mev(nuc: Nuclide, params: Optional[Dict[str, float]] = None) -> float:
    """Microscopic shell-closure residual B_AME2020(Z, A) - B_SEMF(Z, A) in MeV.

    Positive peaks occur sharply at magic proton/neutron numbers (2, 8, 20, 28, 50, 82, 126).
    """
    return float(nuc.binding_energy_mev - semf_binding_energy(nuc.Z, nuc.A, params=params))


def valley_of_beta_stability(
    A: float | np.ndarray,
    params: Optional[Dict[str, float]] = None,
) -> float | np.ndarray:
    """Optimal proton number Z_min(A) minimizing isobar mass M(Z, A) along the beta-stability valley.

    Derived by setting dM(Z, A)/dZ = 0 in the liquid-drop mass formula:
      Z_min(A) = (A/2) * (1 + (Delta_n - Delta_H1) / (4 a_a)) / (1 + (a_c / (4 a_a)) * A^(2/3))
    """
    p = SEMF_DEFAULT_PARAMS if params is None else params
    num = 0.5 * np.asarray(A, dtype=np.float64) * (1.0 + (DELTA_N_MEV - DELTA_H1_MEV) / (4.0 * p["a_a"]))
    den = 1.0 + (p["a_c"] / (4.0 * p["a_a"])) * (np.asarray(A, dtype=np.float64) ** (2.0 / 3.0))
    res = num / den
    return float(res) if np.ndim(A) == 0 else res


def neutron_separation_energy(symbol: str) -> float:
    """One-neutron separation energy S_n(Z, A) = B(Z, A) - B(Z, A-1) in MeV."""
    nuc = get_nuclide(symbol)
    daughter = get_nuclide((nuc.Z, nuc.A - 1))
    return float(daughter.mass_excess_mev + DELTA_N_MEV - nuc.mass_excess_mev)


def proton_separation_energy(symbol: str) -> float:
    """One-proton separation energy S_p(Z, A) = B(Z, A) - B(Z-1, A-1) in MeV."""
    nuc = get_nuclide(symbol)
    daughter = get_nuclide((nuc.Z - 1, nuc.A - 1))
    return float(daughter.mass_excess_mev + DELTA_H1_MEV - nuc.mass_excess_mev)


def alpha_decay_q_value(symbol: str) -> float:
    """Exact alpha-decay Q_alpha = [Delta(Z, A) - Delta(Z-2, A-4) - Delta(He-4)] in MeV."""
    parent = get_nuclide(symbol)
    daughter = get_nuclide((parent.Z - 2, parent.A - 4))
    alpha = get_nuclide("He-4")
    return float(parent.mass_excess_mev - daughter.mass_excess_mev - alpha.mass_excess_mev)


def reaction_q_value(
    reactants: List[str],
    products: List[str],
    allow_beta_decay: bool = False,
) -> float:
    """Exact nuclear reaction Q-value in MeV from AME2020 atomic mass excesses.

    Q = [sum_i Delta(reactant_i) - sum_j Delta(product_j)]
    Verifies conservation of baryon number A and (unless allow_beta_decay=True for
    cumulative fission + beta- decay chains) exact charge Z conservation.
    """
    r_nucs = [get_nuclide(s) for s in reactants]
    p_nucs = [get_nuclide(s) for s in products]

    z_in = sum(n.Z for n in r_nucs)
    z_out = sum(n.Z for n in p_nucs)
    a_in = sum(n.A for n in r_nucs)
    a_out = sum(n.A for n in p_nucs)
    if a_in != a_out:
        raise ValueError(
            f"Baryon number conservation violated: reactants A={a_in} != products A={a_out}."
        )
    if not allow_beta_decay and z_in != z_out:
        raise ValueError(
            f"Charge conservation violated: reactants Z={z_in} != products Z={z_out}."
        )

    return float(sum(n.mass_excess_mev for n in r_nucs) - sum(n.mass_excess_mev for n in p_nucs))


def threshold_energy_mev(
    projectile: str,
    target: str,
    products: List[str],
    relativistic: bool = True,
    allow_beta_decay: bool = False,
) -> float:
    """Laboratory kinematic threshold kinetic energy E_th (MeV) for a + X -> products.

    Returns 0.0 for exoergic reactions (Q >= 0).
    For endoergic reactions (Q < 0):
      - Non-relativistic: E_th = -Q * (m_a + m_X) / m_X
      - Relativistic:     E_th = -Q * (m_a + m_X + sum(m_products)) / (2 * m_X)
    """
    q = reaction_q_value([projectile, target], products, allow_beta_decay=allow_beta_decay)
    if q >= 0.0:
        return 0.0

    m_a = get_nuclide(projectile).atomic_mass_mev
    m_x = get_nuclide(target).atomic_mass_mev
    if not relativistic:
        return float(-q * (m_a + m_x) / m_x)

    m_prod = sum(get_nuclide(p).atomic_mass_mev for p in products)
    return float(-q * (m_a + m_x + m_prod) / (2.0 * m_x))


def canonical_reactions_summary() -> List[Dict[str, float | str]]:
    """Compute canonical nuclear engineering reactions directly from AME2020 masses."""
    cases = [
        ("D-T Fusion: H-2 + H-3 -> He-4 + n", "H-2", "H-3", ["He-4", "n"], False),
        ("Control Absorber: B-10(n,alpha)Li-7", "n", "B-10", ["He-4", "Li-7"], False),
        ("Tritium Breeding: Li-6(n,alpha)H-3", "n", "Li-6", ["He-4", "H-3"], False),
        ("PWR Coolant Activation: O-16(n,p)N-16", "n", "O-16", ["H-1", "N-16"], False),
        ("U-235 Prompt Fission: U-235 + n -> Ba-141 + Kr-92 + 3n", "n", "U-235", ["Ba-141", "Kr-92", "n", "n", "n"], False),
        ("U-235 Total Fission (+ 7 beta- to Pr-141 + Zr-92 + 3n)", "n", "U-235", ["Pr-141", "Zr-92", "n", "n", "n"], True),
        ("U-235 Compound Capture: U-235(n,gamma)U-236", "n", "U-235", ["U-236"], False),
        ("U-238 Compound Capture: U-238(n,gamma)U-239", "n", "U-238", ["U-239"], False),
    ]
    out: List[Dict[str, float | str]] = []
    for label, proj, targ, prods, allow_beta in cases:
        q = reaction_q_value([proj, targ], prods, allow_beta_decay=allow_beta)
        e_th = threshold_energy_mev(proj, targ, prods, relativistic=True, allow_beta_decay=allow_beta)
        e_th_nr = threshold_energy_mev(proj, targ, prods, relativistic=False, allow_beta_decay=allow_beta)
        out.append({
            "label": label,
            "Q_mev": q,
            "E_th_rel_mev": e_th,
            "E_th_nonrel_mev": e_th_nr,
        })
    return out
