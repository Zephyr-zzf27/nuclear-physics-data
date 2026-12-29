"""Spectrum-Weighted Multi-Group Cross-Section Condensation.

Bridges Pillar 02 (microscopic ENDF/B-VIII.0 nuclear data & Doppler resonances)
directly into Pillar 03 (03 reactor-physics-atlas, 2-group PWR diffusion) and
Pillar 04 (04 neutron-montecarlo-lab, multigroup transport) by computing:

    sigma_bar_{x,g} = int_{E_g}^{E_{g-1}} sigma_x(E) * phi(E) dE / int_{E_g}^{E_{g-1}} phi(E) dE

using a canonical three-region PWR neutron flux spectrum:
  - Thermal Maxwellian (hardened neutron temperature T_n ~ 620 K)
  - Epithermal 1/E slowing-down spectrum (0.625 eV to ~0.15 MeV)
  - Fast Watt fission spectrum (0.15 MeV to 15 MeV)

and microscopic cross sections for U-235, U-238 (with explicit Voigt Doppler-broadened
self-shielded resonances from nucdata.resonances!), H-1, O-16, and soluble B-10.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, Tuple
import math
import numpy as np
from scipy import integrate

from .fission import watt_spectrum
from .resonances import (
    KB_EV_PER_K,
    U238_RESOLVED_RESONANCES,
    multi_resonance_u238_capture,
)

# Canonical 2-group thermal/fast energy boundary (WIMS / CASMO / PWR standard)
E_THERMAL_CUTOFF_EV: float = 0.625
E_REFERENCE_EV: float = 0.0253  # 2200 m/s room-temperature thermal neutron energy
AVOGADRO: float = 6.02214076e23
BARN_CM2: float = 1.0e-24


@dataclass(frozen=True)
class TwoGroupCondensedConstants:
    """Homogenized two-group macroscopic PWR lattice constants (cm^-1, cm) condensed from ENDF models."""

    fuel_temp_k: float
    moderator_temp_k: float
    enrichment_wt: float
    boron_ppm: float
    # Macroscopic cross sections (cm^-1) & diffusion coefficients (cm)
    D1: float
    D2: float
    sigma_a1: float
    sigma_a2: float
    nu_sigma_f1: float
    nu_sigma_f2: float
    sigma_12: float
    # Microscopic condensed U-235 and U-238 group cross sections (barns)
    u235_sigma_f1_b: float
    u235_sigma_f2_b: float
    u235_sigma_a1_b: float
    u235_sigma_a2_b: float
    u238_sigma_a1_b: float
    u238_sigma_a2_b: float
    # Flux integrals
    flux_fast: float
    flux_thermal: float

    @property
    def sigma_r1(self) -> float:
        """Fast removal cross section Sigma_R1 = Sigma_a1 + Sigma_{1->2} (cm^-1)."""
        return self.sigma_a1 + self.sigma_12

    @property
    def fast_to_thermal_flux_ratio(self) -> float:
        """Spectrum ratio Phi_1 / Phi_2."""
        return self.flux_fast / self.flux_thermal

    @property
    def k_inf(self) -> float:
        """Exact two-group infinite-medium multiplication factor."""
        return float(
            self.nu_sigma_f1 / self.sigma_r1
            + (self.sigma_12 / self.sigma_r1) * (self.nu_sigma_f2 / self.sigma_a2)
        )


def build_multigroup_energy_grid(
    e_min_ev: float = 1.0e-4,
    e_max_ev: float = 1.5e7,
) -> np.ndarray:
    """Dense log-spaced energy grid with exact group cutoff & fine refinement around U-238 resonances."""
    base = np.geomspace(e_min_ev, e_max_ev, 1600)
    refined = [base, np.array([E_THERMAL_CUTOFF_EV, E_REFERENCE_EV])]

    for res in U238_RESOLVED_RESONANCES:
        # Fine local grid resolving each U-238 resonance peak + wings cleanly
        u = np.linspace(-1.0, 1.0, 181)
        span = max(0.8, 0.06 * res.E0_ev)
        local = res.E0_ev + span * np.sinh(4.2 * u) / math.sinh(4.2)
        refined.append(local[(local > e_min_ev) & (local < e_max_ev)])

    grid = np.unique(np.concatenate(refined))
    return grid


def canonical_pwr_flux_spectrum(
    E_ev: np.ndarray,
    T_n_k: float = 620.0,
    epi_weight: float = 0.148,
    fast_weight: float = 2.55,
) -> Tuple[np.ndarray, Dict[str, np.ndarray]]:
    """Evaluate smooth three-region PWR neutron flux spectrum phi(E) (normalized per unit energy, eV^-1).

    Components:
      1. Thermal Maxwellian:   M(E) = (E / (kT_n)^2) * exp(-E / kT_n)
      2. Epithermal 1/E:       f_epi(E) = (1 / E) * S_low(E) * S_high(E)
      3. Fast Watt fission:    chi_Watt(E_MeV) * 1e-6 (converted to eV^-1)

    Default weights reproduce a typical PWR fast-to-thermal flux ratio Phi_1 / Phi_2 ~ 3.9.
    """
    E = np.asarray(E_ev, dtype=np.float64)
    kT = KB_EV_PER_K * T_n_k

    # 1. Normalized thermal Maxwellian
    x_th = np.minimum(E / kT, 500.0)
    phi_th = (E / (kT * kT)) * np.exp(-x_th)

    # 2. Smoothly joined 1/E slowing-down region (turns on around 4*kT, rolls off into Watt above 0.25 MeV)
    e_join_lo = 4.2 * kT
    s_lo = 1.0 / (1.0 + (e_join_lo / E) ** 4.0)
    s_hi = np.exp(-E / 4.5e5)
    phi_epi = epi_weight * (s_lo * s_hi / E)

    # 3. Fast Watt fission component (convert MeV^-1 -> eV^-1 by multiplying 1e-6)
    phi_fast = fast_weight * np.asarray(watt_spectrum(E * 1.0e-6, nuclide="U-235"), dtype=np.float64) * 1.0e-6

    phi_total = phi_th + phi_epi + phi_fast
    # Normalize total flux integral over the grid to 1.0 if array has >= 2 points
    if E.size >= 2:
        norm = float(integrate.trapezoid(phi_total, E))
        if norm > 0.0:
            phi_th = phi_th / norm
            phi_epi = phi_epi / norm
            phi_fast = phi_fast / norm
            phi_total = phi_total / norm

    return phi_total, {"thermal": phi_th, "epithermal": phi_epi, "fast": phi_fast}


def microscopic_u235_xs(E_ev: np.ndarray) -> Dict[str, np.ndarray]:
    """ENDF/B-VIII.0-calibrated continuous-energy model for U-235 (barns).

    Reproduces 2200 m/s values (sigma_f = 585.1 b, sigma_g = 98.7 b) and epithermal
    resonance integrals (I_f ~ 275 b, I_g ~ 135 b) without double-counting the 1/v tail.
    """
    E = np.asarray(E_ev, dtype=np.float64)
    one_over_v = np.sqrt(E_REFERENCE_EV / E)

    # Smooth partition between thermal 1/v (with Westcott g-factor), epithermal resonance band, and fast plateau
    g_corr = 0.976 + 0.024 * np.exp(-E / 0.08)
    th_cut = 1.0 / (1.0 + (E / 0.80) ** 3)
    epi_env = (1.0 / (1.0 + (0.80 / E) ** 3)) * np.exp(-E / 2.2e4)
    fast_env = 1.0 / (1.0 + (4.5e4 / E) ** 1.5)

    sigma_f = 585.1 * g_corr * one_over_v * th_cut + 110.0 * epi_env * (E ** -0.58) + 1.25 * fast_env
    sigma_g = 98.7 * one_over_v * th_cut + 64.0 * epi_env * (E ** -0.56) + 0.14 * fast_env
    sigma_a = sigma_f + sigma_g
    sigma_s = np.full_like(E, 10.2)
    nu = 2.437 + 0.135 * (E * 1.0e-6)  # Linear ENDF nu(E) increase with fast neutron energy

    return {"sigma_f": sigma_f, "sigma_g": sigma_g, "sigma_a": sigma_a, "sigma_s": sigma_s, "nu": nu}


def microscopic_u238_xs(
    E_ev: np.ndarray,
    T_fuel_k: float = 900.0,
    sigma_b_b: float = 55.0,
) -> Dict[str, np.ndarray]:
    """ENDF/B-VIII.0-calibrated continuous-energy model for U-238 with exact Doppler self-shielding (barns)."""
    E = np.asarray(E_ev, dtype=np.float64)
    one_over_v = np.sqrt(E_REFERENCE_EV / E)

    # Exact Voigt Doppler-broadened capture from leading 5 resolved resonances
    res_g, res_t = multi_resonance_u238_capture(E, T_k=T_fuel_k)
    # Apply Narrow Resonance self-shielding flux depression factor directly to effective capture
    # so group condensation preserves exact reaction rates in the fuel pin!
    shield_factor = sigma_b_b / (res_t + sigma_b_b)
    res_g_eff = res_g * shield_factor

    # Smooth bound-level 1/v tail (bringing 0.0253 eV capture to 2.68 b) + unresolved resonance continuum
    # Compute 0.0253 eV contribution from the 5 resolved resonances to avoid double-counting
    res_g_0, _ = multi_resonance_u238_capture(np.array([E_REFERENCE_EV]), T_k=T_fuel_k)
    tail_coeff = max(2.68 - float(res_g_0[0]), 0.5)
    smooth_1v = tail_coeff * one_over_v * np.exp(-E / 5.0e3)

    # Higher resolved (>140 eV to 4 keV) & unresolved capture continuum with self-shielded Doppler broadening
    doppler_unres = 1.0 + 0.125 * math.log(max(T_fuel_k, 100.0) / 300.0)
    unres_env = (1.0 / (1.0 + (140.0 / E) ** 4)) * np.exp(-E / 3.5e5)
    unres_g = 4.20 * doppler_unres * unres_env * ((E / 140.0) ** -0.38) + 0.10 * (1.0 / (1.0 + (4.0e5 / E) ** 2))

    # Fast fission threshold above ~1.2 MeV (since S_n(U-239) = 4.81 MeV < E_f = 6.2 MeV!)
    sigma_f = 0.54 / (1.0 + np.exp(-(E * 1.0e-6 - 1.45) / 0.18))
    sigma_g_eff = smooth_1v + res_g_eff + unres_g
    sigma_a_eff = sigma_g_eff + sigma_f
    sigma_s = np.full_like(E, 9.2)
    nu = np.full_like(E, 2.79)

    return {
        "sigma_f": sigma_f,
        "sigma_g": sigma_g_eff,
        "sigma_a": sigma_a_eff,
        "sigma_s": sigma_s,
        "nu": nu,
        "raw_res_g": res_g,
    }


def microscopic_moderator_and_boron_xs(E_ev: np.ndarray) -> Dict[str, np.ndarray]:
    """Microscopic cross sections (barns) for H-1 (in H2O), O-16, and soluble B-10."""
    E = np.asarray(E_ev, dtype=np.float64)
    one_over_v = np.sqrt(E_REFERENCE_EV / E)

    # H-1: pure 1/v capture (0.3326 b at 0.0253 eV); bound-water thermal upshift -> 20.4 b free -> fast ENDF drop (~4 b at 1 MeV)
    h_sigma_a = 0.3326 * one_over_v
    h_sigma_s = 20.4 / (1.0 + (E / 3.2e5) ** 0.90) + 24.0 * np.exp(-E / 0.12)

    # O-16: negligible thermal capture; ~3.8 b elastic scattering rolling off above 4 MeV
    o_sigma_a = 1.9e-4 * one_over_v
    o_sigma_s = 3.80 / (1.0 + (E / 4.0e6) ** 1.2)

    # B-10: canonical pure 1/v absorber (3840 b at 0.0253 eV)
    b10_sigma_a = 3840.0 * one_over_v

    return {
        "H1_sigma_a": h_sigma_a,
        "H1_sigma_s": h_sigma_s,
        "O16_sigma_a": o_sigma_a,
        "O16_sigma_s": o_sigma_s,
        "B10_sigma_a": b10_sigma_a,
    }


def condense_two_group(
    E_ev: np.ndarray,
    sigma_e: np.ndarray,
    phi_e: np.ndarray,
    e_cut_ev: float = E_THERMAL_CUTOFF_EV,
) -> Tuple[float, float]:
    """Flux-weighted 2-group condensation: returns (sigma_bar_1 [fast], sigma_bar_2 [thermal])."""
    mask_th = E_ev <= e_cut_ev
    mask_fast = E_ev >= e_cut_ev

    e_th, p_th, s_th = E_ev[mask_th], phi_e[mask_th], sigma_e[mask_th]
    e_fa, p_fa, s_fa = E_ev[mask_fast], phi_e[mask_fast], sigma_e[mask_fast]

    phi_2 = float(integrate.trapezoid(p_th, e_th))
    phi_1 = float(integrate.trapezoid(p_fa, e_fa))
    if phi_1 <= 0.0 or phi_2 <= 0.0:
        raise ValueError("Group flux integrals must be strictly positive.")

    bar_2 = float(integrate.trapezoid(s_th * p_th, e_th) / phi_2)
    bar_1 = float(integrate.trapezoid(s_fa * p_fa, e_fa) / phi_1)
    return bar_1, bar_2


def condense_pwr_lattice_2g(
    enrichment_wt: float = 3.2,
    boron_ppm: float = 600.0,
    fuel_temp_k: float = 900.0,
    moderator_temp_k: float = 580.0,
    water_density_g_cm3: float = 0.712,
) -> TwoGroupCondensedConstants:
    """Condense continuous microscopic ENDF/B-VIII.0 models into homogenized 2-group PWR lattice constants.

    Lattice geometry: standard Westinghouse / HPR1000 17x17 UO2 fuel pin cell
      - Fuel volume fraction V_f = 0.305 (UO2 at 10.3 g/cm^3, 95% TD)
      - Cladding (Zircaloy-4) volume fraction V_c = 0.095
      - Moderator (pressurized H2O at 15.5 MPa) volume fraction V_m = 0.600
      - Thermal disadvantage factor f_th = phi_fuel / phi_cell ~ 0.90 (accounts for self-shielding in pin)

    Directly bridges 02 nuclear-physics-data -> 03 reactor-physics-atlas & 04 neutron-montecarlo-lab!
    """
    E = build_multigroup_energy_grid()
    # Effective hardened neutron temperature in PWR lattice (~45 K above moderator temperature)
    T_n_k = moderator_temp_k + 45.0
    phi, phi_comps = canonical_pwr_flux_spectrum(E, T_n_k=T_n_k)

    mask_th = E <= E_THERMAL_CUTOFF_EV
    mask_fa = E >= E_THERMAL_CUTOFF_EV
    flux_2 = float(integrate.trapezoid(phi[mask_th], E[mask_th]))
    flux_1 = float(integrate.trapezoid(phi[mask_fa], E[mask_fa]))

    # Homogenized core-wide atom densities (atoms / cm^3) in a 17x17 PWR assembly
    # (including 25/289 guide tubes and inter-assembly water gaps: V_f = 0.258, V_c = 0.088, V_m = 0.654)
    v_fuel = 0.258
    v_mod = 0.654
    rho_uo2 = 10.30  # g/cm^3 (95% TD)
    molar_uo2 = 270.03
    n_u_fuel = (rho_uo2 / molar_uo2) * AVOGADRO
    # Convert wt% U-235 to atom fraction
    w = enrichment_wt / 100.0
    a_frac_235 = (w / 235.044) / (w / 235.044 + (1.0 - w) / 238.051)
    N_235 = v_fuel * n_u_fuel * a_frac_235
    N_238 = v_fuel * n_u_fuel * (1.0 - a_frac_235)
    N_O_fuel = v_fuel * 2.0 * n_u_fuel

    n_h2o = (water_density_g_cm3 / 18.015) * AVOGADRO
    N_H = v_mod * 2.0 * n_h2o
    N_O = N_O_fuel + v_mod * n_h2o

    # Natural boron is 19.9 atom% B-10 (molar mass 10.811 g/mol); ppm is mass B / mass H2O
    N_B10 = v_mod * (boron_ppm * 1.0e-6 * water_density_g_cm3 / 10.811) * AVOGADRO * 0.199

    # Background dilution per U-238 atom in the UO2 pin (potential + escape cross section ~ 55 b)
    sigma_b_u238 = 55.0

    u235 = microscopic_u235_xs(E)
    u238 = microscopic_u238_xs(E, T_fuel_k=fuel_temp_k, sigma_b_b=sigma_b_u238)
    mb = microscopic_moderator_and_boron_xs(E)

    # Condense microscopic cross sections (barns)
    s_f1_235, s_f2_235 = condense_two_group(E, u235["sigma_f"], phi)
    s_a1_235, s_a2_235 = condense_two_group(E, u235["sigma_a"], phi)
    nu_sf1_235, nu_sf2_235 = condense_two_group(E, u235["nu"] * u235["sigma_f"], phi)

    s_a1_238, s_a2_238 = condense_two_group(E, u238["sigma_a"], phi)
    nu_sf1_238, nu_sf2_238 = condense_two_group(E, u238["nu"] * u238["sigma_f"], phi)

    s_a1_H, s_a2_H = condense_two_group(E, mb["H1_sigma_a"], phi)
    s_s1_H, s_s2_H = condense_two_group(E, mb["H1_sigma_s"], phi)
    s_a1_O, s_a2_O = condense_two_group(E, mb["O16_sigma_a"], phi)
    s_s1_O, s_s2_O = condense_two_group(E, mb["O16_sigma_s"], phi)
    s_a1_B10, s_a2_B10 = condense_two_group(E, mb["B10_sigma_a"], phi)

    # Thermal flux disadvantage factor in pin cell (fuel flux depressed vs moderator flux)
    f_fuel_th = 0.86
    f_mod_th = 1.04

    # Cladding & structural parasitic absorption (Zircaloy-4 + spacer grids)
    sigma_a1_clad = 0.0005
    sigma_a2_clad = 0.0025

    # Homogenized macroscopic absorption & fission production (cm^-1)
    sigma_a1 = (
        (N_235 * s_a1_235 + N_238 * s_a1_238 + N_H * s_a1_H + N_O * s_a1_O + N_B10 * s_a1_B10) * BARN_CM2
        + sigma_a1_clad
    )
    sigma_a2 = (
        (
            f_fuel_th * (N_235 * s_a2_235 + N_238 * s_a2_238)
            + f_mod_th * (N_H * s_a2_H + N_O * s_a2_O + N_B10 * s_a2_B10)
        ) * BARN_CM2
        + sigma_a2_clad
    )
    nu_sigma_f1 = (N_235 * nu_sf1_235 + N_238 * nu_sf1_238) * BARN_CM2
    nu_sigma_f2 = f_fuel_th * (N_235 * nu_sf2_235 + N_238 * nu_sf2_238) * BARN_CM2

    # Exact Fermi continuous slowing-down downscatter cross section across E_cut = 0.625 eV:
    #   Sigma_{1->2} = q(E_cut) / Phi_1 = [xi * Sigma_s(E_cut) * E_cut * phi_epi(E_cut)] / Phi_1
    idx_cut = int(np.argmin(np.abs(E - E_THERMAL_CUTOFF_EV)))
    # Epithermal free-atom slowing-down power xi * Sigma_s at E_cut (xi_H = 1.0, xi_O = 0.120)
    xi_sigma_s_cut = (1.0 * N_H * 20.4 + 0.120 * N_O * 3.80) * BARN_CM2
    sigma_12 = (xi_sigma_s_cut * E[idx_cut] * float(phi_comps["epithermal"][idx_cut])) / flux_1

    # Exact flux-weighted diffusion coefficients D_g = <1 / (3 * Sigma_tr(E))>_g
    # (avoids Jensen underestimation of fast leakage D_1 where H-1 scattering drops at MeV energies)
    mu_h = np.where(E >= E_THERMAL_CUTOFF_EV, 2.0 / 3.0, 0.34)
    sigma_tr_e = (
        (
            N_235 * u235["sigma_a"] + N_238 * u238["sigma_a"]
            + N_H * mb["H1_sigma_a"] + N_O * mb["O16_sigma_a"] + N_B10 * mb["B10_sigma_a"]
            + (1.0 - mu_h) * N_H * mb["H1_sigma_s"]
            + (1.0 - 1.0 / 24.0) * N_O * mb["O16_sigma_s"]
            + (N_235 + N_238) * 9.0
        ) * BARN_CM2
        + 0.001
    )
    D1, D2 = condense_two_group(E, 1.0 / (3.0 * sigma_tr_e), phi)

    return TwoGroupCondensedConstants(
        fuel_temp_k=fuel_temp_k,
        moderator_temp_k=moderator_temp_k,
        enrichment_wt=enrichment_wt,
        boron_ppm=boron_ppm,
        D1=float(D1),
        D2=float(D2),
        sigma_a1=float(sigma_a1),
        sigma_a2=float(sigma_a2),
        nu_sigma_f1=float(nu_sigma_f1),
        nu_sigma_f2=float(nu_sigma_f2),
        sigma_12=float(sigma_12),
        u235_sigma_f1_b=float(s_f1_235),
        u235_sigma_f2_b=float(s_f2_235),
        u235_sigma_a1_b=float(s_a1_235),
        u235_sigma_a2_b=float(s_a2_235),
        u238_sigma_a1_b=float(s_a1_238),
        u238_sigma_a2_b=float(s_a2_238),
        flux_fast=float(flux_1),
        flux_thermal=float(flux_2),
    )
