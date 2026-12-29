"""Fission Physics: ENDF/B-VIII.0 Watt Prompt Neutron Spectrum & Bimodal Mass Yields.

Implements:
  1. Exact normalized Watt prompt fission neutron spectrum chi(E) = C * exp(-a E) * sinh(sqrt(b E))
     with exact analytical normalization constant C, analytical mean energy E_bar,
     analytical variance Var(E), most probable energy E_p, and tail fraction above any threshold
     (e.g., O-16(n,p)N-16 at 10.24 MeV).
  2. Calibrated bimodal asymmetric fission product mass yield Y(A) for U-235(n_th, f) and
     Pu-239(n_th, f), strictly normalized to sum_A Y(A) = 2.00 (200% = two fragments per fission),
     capturing shell-closure pinning of the heavy peak near doubly-magic Sn-132 (Z=50, N=82).

Canonical references:
  - ENDF/B-VIII.0 (Brown et al., Nuclear Data Sheets 148, 1-142, 2018)
  - K. S. Krane, Introductory Nuclear Physics, Ch. 13 (Wiley, 1988)
  - Xiting Lu (卢希庭), Nuclear Physics (原子核物理), Ch. 9
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple
import math
import numpy as np
from scipy import integrate, optimize


@dataclass(frozen=True)
class WattSpectrumParams:
    """ENDF/B-VIII.0 Watt prompt fission neutron spectrum parameters (E in MeV)."""

    nuclide: str
    a_per_mev: float  # Exponential decay constant a (MeV^-1)
    b_per_mev: float  # Hyperbolic sine parameter b (MeV^-1)
    nu_bar: float     # Mean prompt + delayed neutrons per thermal fission

    @property
    def norm_constant(self) -> float:
        """Exact analytical normalization C so that int_0^inf chi(E) dE = 1."""
        a, b = self.a_per_mev, self.b_per_mev
        return 2.0 * math.sqrt((a ** 3) / (math.pi * b)) * math.exp(-b / (4.0 * a))

    @property
    def mean_energy_mev(self) -> float:
        """Exact analytical mean fission neutron energy E_bar = 3/(2a) + b/(4a^2) (MeV)."""
        a, b = self.a_per_mev, self.b_per_mev
        return 1.5 / a + b / (4.0 * a * a)

    @property
    def variance_mev2(self) -> float:
        """Exact analytical variance Var(E) = 3/(2a^2) + b/(2a^3) (MeV^2)."""
        a, b = self.a_per_mev, self.b_per_mev
        return 1.5 / (a * a) + b / (2.0 * a * a * a)

    @property
    def most_probable_energy_mev(self) -> float:
        """Most probable neutron energy E_p solving d(chi)/dE = 0 (MeV)."""
        a, b = self.a_per_mev, self.b_per_mev
        def f(e: float) -> float:
            s = math.sqrt(b * e)
            return math.tanh(s) - math.sqrt(b) / (2.0 * a * math.sqrt(e))
        return float(optimize.brentq(f, 1.0e-4, 5.0))


# Canonical ENDF/B-VIII.0 Watt parameters
WATT_LIBRARY: Dict[str, WattSpectrumParams] = {
    "U-235": WattSpectrumParams("U-235", a_per_mev=1.012, b_per_mev=2.249, nu_bar=2.437),
    "Pu-239": WattSpectrumParams("Pu-239", a_per_mev=1.036, b_per_mev=2.889, nu_bar=2.883),
    "U-233": WattSpectrumParams("U-233", a_per_mev=1.023, b_per_mev=2.573, nu_bar=2.495),
    "Cf-252": WattSpectrumParams("Cf-252", a_per_mev=1.025, b_per_mev=2.926, nu_bar=3.768),
}


def watt_spectrum(
    E_mev: np.ndarray | float,
    nuclide: str = "U-235",
    params: WattSpectrumParams | None = None,
) -> np.ndarray | float:
    """Evaluate normalized Watt fission neutron spectrum chi(E) in MeV^-1."""
    p = WATT_LIBRARY[nuclide] if params is None else params
    E = np.asarray(E_mev, dtype=np.float64)
    scalar = E.ndim == 0
    E_pos = np.maximum(E, 0.0)
    # Overflow-safe form for large E: exp(-a E) * sinh(sqrt(b E))
    # = 0.5 * (exp(-a E + sqrt(b E)) - exp(-a E - sqrt(b E)))
    s = np.sqrt(p.b_per_mev * E_pos)
    val = 0.5 * p.norm_constant * (np.exp(-p.a_per_mev * E_pos + s) - np.exp(-p.a_per_mev * E_pos - s))
    val = np.where(E >= 0.0, val, 0.0)
    return float(val) if scalar else val


def watt_tail_fraction(threshold_mev: float, nuclide: str = "U-235") -> float:
    """Fraction of prompt fission neutrons emitted with E >= threshold_mev."""
    p = WATT_LIBRARY[nuclide]
    val, _ = integrate.quad(lambda e: float(watt_spectrum(e, params=p)), threshold_mev, 40.0, limit=200)
    return float(val)


def fissility_parameter(Z: int, A: int) -> float:
    """Bohr-Wheeler liquid-drop fissility parameter x = (Z^2 / A) / (Z^2 / A)_crit.

    Using (Z^2 / A)_crit = 2 a_s / a_c ~ 49.4 (from SEMF a_s=17.23, a_c=0.697).
    When x -> 1, the classical liquid-drop fission barrier vanishes.
    """
    return float((Z * Z / A) / 49.44)


# Bimodal fission mass yield model calibrated to ENDF/B-VIII.0 thermal chain yields
# Key benchmark chain yields for U-235(n_th, f):
#   Sr-90 (5.78%), Mo-95 (6.50%), Tc-99 (6.11%), Xe-135 (6.54%), Cs-137 (6.19%), Ba-140 (6.21%), Sm-149 (1.08%)
def fission_mass_yield(
    A: np.ndarray | int | None = None,
    nuclide: str = "U-235",
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute bimodal asymmetric fission product mass yield Y(A) (fraction per fission).

    The full mass distribution over A = 66..172 is strictly normalized so that:
        sum_{A=66}^{172} Y(A) = 2.00  (200% = two fission fragments per fission event)

    Returns:
        (A_arr, Y_arr) where Y_arr is fractional yield per fission (multiply by 100 for %).
    """
    A_full = np.arange(66, 173, dtype=np.int64)
    Af = A_full.astype(np.float64)

    if nuclide == "U-235":
        # Two-component asymmetric peaks centered around post-neutron symmetry axis
        # A_sym = (236 - nu_bar)/2 ~ 116.8: light peak A_L ~ 95.2, heavy peak A_H ~ 138.4
        light_1 = 0.0440 * np.exp(-0.5 * ((Af - 91.6) / 3.95) ** 2)
        light_2 = 0.0455 * np.exp(-0.5 * ((Af - 98.4) / 3.70) ** 2)
        heavy_1 = 0.0455 * np.exp(-0.5 * ((Af - 135.2) / 3.70) ** 2)
        heavy_2 = 0.0440 * np.exp(-0.5 * ((Af - 142.0) / 3.95) ** 2)
        wing_l = 0.0020 * np.exp(-0.5 * ((Af - 83.5) / 3.8) ** 2)
        wing_h = 0.0020 * np.exp(-0.5 * ((Af - 150.1) / 3.8) ** 2)
        valley = 0.00011 * np.exp(-0.5 * ((Af - 116.8) / 5.2) ** 2)
        raw = light_1 + light_2 + heavy_1 + heavy_2 + wing_l + wing_h + valley
    elif nuclide == "Pu-239":
        # Heavy peak stays pinned near A_H ~ 139.0 by Z=50, N=82 shell closure;
        # light peak shifts upward by +4 mass units to A_L ~ 99.5!
        light_1 = 0.0410 * np.exp(-0.5 * ((Af - 96.5) / 4.8) ** 2)
        light_2 = 0.0430 * np.exp(-0.5 * ((Af - 103.0) / 4.1) ** 2)
        heavy_1 = 0.0430 * np.exp(-0.5 * ((Af - 135.5) / 4.1) ** 2)
        heavy_2 = 0.0410 * np.exp(-0.5 * ((Af - 142.0) / 4.8) ** 2)
        wing_l = 0.0028 * np.exp(-0.5 * ((Af - 87.0) / 4.5) ** 2)
        wing_h = 0.0028 * np.exp(-0.5 * ((Af - 151.5) / 4.5) ** 2)
        valley = 0.00038 * np.exp(-0.5 * ((Af - 119.0) / 6.0) ** 2)
        raw = light_1 + light_2 + heavy_1 + heavy_2 + wing_l + wing_h + valley
    else:
        raise ValueError(f"Unsupported fissioning nuclide '{nuclide}'. Choose 'U-235' or 'Pu-239'.")

    Y_full = raw * (2.0 / float(np.sum(raw)))

    if A is None:
        return A_full, Y_full

    A_req = np.atleast_1d(np.asarray(A, dtype=np.int64))
    idx = A_req - 66
    if np.any((idx < 0) | (idx >= len(A_full))):
        raise ValueError("Requested mass numbers A must lie within [66, 172].")
    return A_req, Y_full[idx]


# Key annotated fission products for plots, tables, and reactor poisoning links
KEY_FISSION_PRODUCTS: Tuple[Dict[str, object], ...] = (
    {"symbol": "Sr-90", "A": 90, "half_life": "28.91 y", "role_en": "Radiotoxic bone-seeker (beta-)", "role_zh": "长寿命强 β- 裂变产物"},
    {"symbol": "Tc-99", "A": 99, "half_life": "2.11e5 y", "role_en": "Long-lived waste management nuclide", "role_zh": "乏燃料长寿命毒性核心核素"},
    {"symbol": "Xe-135", "A": 135, "half_life": "9.14 h", "role_en": "Strongest thermal neutron poison (2.65 Mb)", "role_zh": "最强热中子毒物（2.65 Mb）"},
    {"symbol": "Cs-137", "A": 137, "half_life": "30.08 y", "role_en": "661.7 keV gamma & decay-heat driver", "role_zh": "661.7 keV γ 源与衰变热主力"},
    {"symbol": "Sm-149", "A": 149, "half_life": "stable", "role_en": "Stable permanent fission poison (40,140 b)", "role_zh": "稳定永久性裂变毒物（40,140 b）"},
)


@dataclass(frozen=True)
class DelayedNeutronGroup:
    """Single precursor group in the canonical 6-group Keepin delayed neutron model."""

    group: int
    half_life_s: float
    decay_constant_s: float  # lambda_i (s^-1)
    relative_yield: float    # a_i = beta_i / beta (sum a_i = 1.0)
    beta_i: float            # Absolute delayed neutron fraction beta_i
    precursors: str          # Leading beta-n emitter nuclides


@dataclass(frozen=True)
class DelayedNeutronData:
    """6-group Keepin / ENDF/B-VIII.0 delayed neutron dataset for a fissioning nuclide."""

    nuclide: str
    spectrum: str  # "thermal" or "fast"
    beta_total: float
    nu_delayed: float
    groups: Tuple[DelayedNeutronGroup, ...]

    @property
    def mean_precursor_lifetime_s(self) -> float:
        """Yield-weighted mean delayed neutron precursor lifetime sum_i (a_i / lambda_i) (s)."""
        return float(sum(g.relative_yield / g.decay_constant_s for g in self.groups))

    @property
    def one_group_lambda_s(self) -> float:
        """Effective 1-group decay constant lambda_eff = 1 / sum_i (a_i / lambda_i) (s^-1)."""
        return 1.0 / self.mean_precursor_lifetime_s


def _make_dn_set(
    nuclide: str,
    spectrum: str,
    beta_total: float,
    nu_delayed: float,
    rows: Tuple[Tuple[float, float, str], ...],
) -> DelayedNeutronData:
    """Construct normalized 6-group delayed neutron dataset."""
    a_sum = sum(r[1] for r in rows)
    groups = tuple(
        DelayedNeutronGroup(
            group=idx + 1,
            half_life_s=math.log(2.0) / lam,
            decay_constant_s=lam,
            relative_yield=ai / a_sum,
            beta_i=beta_total * (ai / a_sum),
            precursors=prec,
        )
        for idx, (lam, ai, prec) in enumerate(rows)
    )
    return DelayedNeutronData(
        nuclide=nuclide,
        spectrum=spectrum,
        beta_total=beta_total,
        nu_delayed=nu_delayed,
        groups=groups,
    )


# Canonical Keepin (1965) / Duderstadt & Hamilton / ENDF/B-VIII.0 6-group delayed neutron library
DELAYED_NEUTRON_LIBRARY: Dict[str, DelayedNeutronData] = {
    "U-235": _make_dn_set(
        "U-235", "thermal", 0.00650, 0.0158,
        (
            (0.0124, 0.033, "Br-87"),
            (0.0305, 0.219, "I-137, Br-88"),
            (0.1114, 0.196, "Br-89, I-138, Rb-93"),
            (0.3014, 0.395, "I-139, Cs-143, Br-90"),
            (1.136,  0.115, "Sb-135, I-140, Kr-93"),
            (3.014,  0.042, "Br-91, Rb-95, As-85"),
        ),
    ),
    "Pu-239": _make_dn_set(
        "Pu-239", "thermal", 0.00210, 0.0061,
        (
            (0.0128, 0.035, "Br-87"),
            (0.0301, 0.298, "I-137, Br-88"),
            (0.1238, 0.211, "I-138, Br-89, Rb-93"),
            (0.3254, 0.326, "I-139, Cs-143, Sb-135"),
            (1.122,  0.086, "I-140, Y-98m"),
            (2.697,  0.044, "Rb-95, Cs-145"),
        ),
    ),
    "U-233": _make_dn_set(
        "U-233", "thermal", 0.00266, 0.0066,
        (
            (0.0126, 0.086, "Br-87"),
            (0.0337, 0.299, "I-137, Br-88"),
            (0.1386, 0.252, "Br-89, I-138"),
            (0.3250, 0.278, "I-139, Br-90"),
            (1.127,  0.051, "I-140, Sb-135"),
            (2.500,  0.034, "Br-91, Rb-95"),
        ),
    ),
    "U-238": _make_dn_set(
        "U-238", "fast", 0.01480, 0.0412,
        (
            (0.0132, 0.013, "Br-87"),
            (0.0321, 0.137, "I-137, Br-88"),
            (0.1390, 0.162, "Br-89, I-138"),
            (0.3580, 0.388, "I-139, Br-90"),
            (1.410,  0.225, "I-140, Sb-135"),
            (4.020,  0.075, "Br-91, Rb-95"),
        ),
    ),
}
