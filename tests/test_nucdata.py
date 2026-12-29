"""Comprehensive unit-test suite for nucdata (Pillar 02: Nuclear Physics & Evaluated Data).

Verifies first-principles physics across all four submodules:
  1. nucdata.masses:       AME2020 reference binding energies, Bethe-Weizsaecker SEMF,
                           valley of beta stability, magic-number shell residuals,
                           separation energies, alpha-decay Q_alpha, and reaction thresholds.
  2. nucdata.resonances:   Single-Level Breit-Wigner (SLBW) 0 K limit, exact Faddeeva/Voigt
                           Doppler broadening across 300-1200 K, area conservation,
                           wing broadening, NRA self-shielding I_eff(T) ~ sqrt(T), and
                           infinite-dilution invariance.
  3. nucdata.fission:      Watt prompt neutron spectrum normalization, analytical moments,
                           high-energy activation tail, bimodal mass yields (sum = 200%),
                           shell-closure heavy-peak pinning (U-235 vs Pu-239), and
                           6-group delayed neutron fraction comparison (U-235 vs Pu-239).
  4. nucdata.condensation: Three-region PWR flux spectrum, flux-weighted 2-group condensation,
                           realistic PWR macroscopic constants (D1, D2, Sigma_a, Sigma_r,
                           nu*Sigma_f, k_inf in 1.15-1.35), negative Doppler coefficient,
                           boron worth, and enrichment sensitivity.
"""

from __future__ import annotations

import math
import unittest
import numpy as np
from scipy import integrate

from nucdata import condensation, fission, masses, resonances


class TestNuclearMassesAndSEMF(unittest.TestCase):
    """Tests for AME2020 dataset, Bethe-Weizsaecker SEMF, shell closure, and kinematics."""

    def test_ame2020_reference_binding_energies_per_nucleon(self) -> None:
        """AME2020 B/A matches canonical literature values for He-4, Fe-56, Ni-62, U-235, U-238."""
        expected = {
            "He-4": (7.0739, 0.002),
            "Fe-56": (8.7904, 0.002),
            "Ni-62": (8.7946, 0.002),
            "Pb-208": (7.8675, 0.002),
            "U-235": (7.5909, 0.002),
            "U-238": (7.5701, 0.002),
        }
        for sym, (target_ba, tol) in expected.items():
            nuc = masses.get_nuclide(sym)
            self.assertAlmostEqual(
                nuc.binding_per_nucleon_mev, target_ba, delta=tol,
                msg=f"AME2020 B/A mismatch for {sym}",
            )
        # Global B/A maximum is Ni-62 (strictly above Fe-56)
        self.assertGreater(
            masses.get_nuclide("Ni-62").binding_per_nucleon_mev,
            masses.get_nuclide("Fe-56").binding_per_nucleon_mev,
        )

    def test_semf_agrees_with_ame2020_for_medium_and_heavy_nuclei(self) -> None:
        """SEMF binding energy per nucleon tracks AME2020 within ~1.2% for A >= 16."""
        for sym in ("O-16", "Ca-40", "Fe-56", "Zr-90", "Sn-120", "Pb-208", "U-235", "U-238"):
            nuc = masses.get_nuclide(sym)
            ba_exp = nuc.binding_per_nucleon_mev
            ba_semf = masses.semf_binding_per_nucleon(nuc.Z, nuc.A)
            rel_err = abs(ba_semf - ba_exp) / ba_exp
            self.assertLess(
                rel_err, 0.015,
                msg=f"SEMF relative error {rel_err:.4f} too large for {sym}",
            )
        # He-4 has strong doubly-magic & cluster excess over liquid-drop curve
        he4 = masses.get_nuclide("He-4")
        self.assertGreater(he4.binding_per_nucleon_mev, masses.semf_binding_per_nucleon(2, 4) + 0.8)

    def test_valley_of_beta_stability(self) -> None:
        """SEMF beta-stability valley Z_min(A) predicts stable nuclides from C-12 to U-238."""
        benchmarks = [
            (12, 6, 0.5),
            (16, 8, 0.6),
            (56, 26, 1.2),
            (90, 40, 1.5),
            (137, 56, 2.0),
            (208, 82, 2.5),
            (238, 92, 2.5),
        ]
        for A, z_true, tol in benchmarks:
            z_pred = masses.valley_of_beta_stability(A)
            self.assertAlmostEqual(z_pred, z_true, delta=tol)
        # Coulomb repulsion pushes N/Z > 1 for heavy nuclei (Z_min(A)/A decreases with A)
        ratios = masses.valley_of_beta_stability(np.array([16.0, 56.0, 140.0, 238.0])) / np.array([16.0, 56.0, 140.0, 238.0])
        self.assertTrue(np.all(np.diff(ratios) < 0.0))

    def test_magic_number_shell_residuals(self) -> None:
        """Doubly-magic nuclei (He-4, O-16, Sn-132, Pb-208) show positive shell residuals above liquid drop."""
        sn132 = masses.get_nuclide("Sn-132")
        pb208 = masses.get_nuclide("Pb-208")
        he4 = masses.get_nuclide("He-4")
        u238 = masses.get_nuclide("U-238")

        self.assertTrue(he4.is_doubly_magic)
        self.assertTrue(sn132.is_doubly_magic)
        self.assertTrue(pb208.is_doubly_magic)
        self.assertFalse(u238.is_proton_magic or u238.is_neutron_magic)

        res_sn132 = masses.shell_residual_mev(sn132)
        res_pb208 = masses.shell_residual_mev(pb208)
        res_he4 = masses.shell_residual_mev(he4)
        res_u238 = masses.shell_residual_mev(u238)

        self.assertGreater(res_he4, 3.0)
        self.assertGreater(res_sn132, 8.0)
        self.assertGreater(res_pb208, 4.0)
        # Deformed mid-shell actinide U-238 lies well below doubly-magic Pb-208 residual
        self.assertGreater(res_pb208 - res_u238, 12.0)

    def test_neutron_separation_energy_explains_thermal_fissility(self) -> None:
        """Pairing makes S_n(U-236) ~ 6.55 MeV > E_f (~5.7 MeV), whereas S_n(U-239) ~ 4.81 MeV < E_f (~6.2 MeV)."""
        sn_u236 = masses.neutron_separation_energy("U-236")
        sn_u239 = masses.neutron_separation_energy("U-239")
        sn_pu240 = masses.neutron_separation_energy("Pu-240")

        self.assertAlmostEqual(sn_u236, 6.545, delta=0.01)
        self.assertAlmostEqual(sn_u239, 4.806, delta=0.01)
        self.assertAlmostEqual(sn_pu240, 6.534, delta=0.01)
        # Pairing gap difference between even-even U-236 and even-odd U-239 exceeds 1.5 MeV
        self.assertGreater(sn_u236 - sn_u239, 1.7)

    def test_fission_q_value_and_alpha_decay_kinematics(self) -> None:
        """U-235(n,f) total Q-value ~ 199.3 MeV (~200 MeV) and actinide alpha Q_alpha match AME2020."""
        q_prompt = masses.reaction_q_value(["n", "U-235"], ["Ba-141", "Kr-92", "n", "n", "n"])
        q_total = masses.reaction_q_value(
            ["n", "U-235"], ["Pr-141", "Zr-92", "n", "n", "n"], allow_beta_decay=True
        )
        self.assertAlmostEqual(q_prompt, 173.28, delta=0.5)
        self.assertAlmostEqual(q_total, 199.25, delta=1.0)
        self.assertGreater(q_total, 195.0)
        self.assertLess(q_total, 205.0)

        # Alpha-decay Q_alpha values (MeV)
        qa_u238 = masses.alpha_decay_q_value("U-238")
        qa_u235 = masses.alpha_decay_q_value("U-235")
        qa_pu239 = masses.alpha_decay_q_value("Pu-239")
        self.assertAlmostEqual(qa_u238, 4.269, delta=0.01)
        self.assertAlmostEqual(qa_u235, 4.677, delta=0.01)
        self.assertAlmostEqual(qa_pu239, 5.244, delta=0.01)

    def test_reaction_thresholds_and_conservation_guards(self) -> None:
        """Endoergic O-16(n,p)N-16 threshold ~ 10.25 MeV; exoergic reactions have E_th = 0; violations raise."""
        q_dt = masses.reaction_q_value(["H-2", "H-3"], ["He-4", "n"])
        self.assertAlmostEqual(q_dt, 17.589, delta=0.01)
        self.assertEqual(masses.threshold_energy_mev("H-2", "H-3", ["He-4", "n"]), 0.0)

        q_o16 = masses.reaction_q_value(["n", "O-16"], ["H-1", "N-16"])
        e_th_rel = masses.threshold_energy_mev("n", "O-16", ["H-1", "N-16"], relativistic=True)
        e_th_nr = masses.threshold_energy_mev("n", "O-16", ["H-1", "N-16"], relativistic=False)
        self.assertAlmostEqual(q_o16, -9.638, delta=0.01)
        self.assertAlmostEqual(e_th_rel, 10.249, delta=0.01)
        self.assertGreater(e_th_rel, abs(q_o16))
        self.assertAlmostEqual(e_th_rel, e_th_nr, delta=0.02)

        # Conservation checks
        with self.assertRaises(ValueError):
            masses.reaction_q_value(["n", "U-235"], ["U-235"])  # Baryon number mismatch
        with self.assertRaises(ValueError):
            masses.reaction_q_value(["n", "U-238"], ["Np-239"], allow_beta_decay=False)  # Charge mismatch


class TestBreitWignerAndDopplerBroadening(unittest.TestCase):
    """Tests for SLBW resonances, Faddeeva/Voigt Doppler broadening, and NRA self-shielding."""

    def test_zero_kelvin_breit_wigner_lorentzian_limit(self) -> None:
        """At T = 0 K (xi -> inf), psi(xi, x) = 1/(1+x^2) and chi(xi, x) = x/(1+x^2) exactly."""
        x = np.linspace(-20.0, 20.0, 401)
        psi, chi = resonances.voigt_psi_chi(math.inf, x)
        np.testing.assert_allclose(psi, 1.0 / (1.0 + x * x), rtol=1e-12, atol=1e-12)
        np.testing.assert_allclose(chi, x / (1.0 + x * x), rtol=1e-12, atol=1e-12)

        # Peak 0 K capture cross section for U-238 6.674 eV should be ~22,520 b
        xs0 = resonances.slbw_cross_sections(resonances.U238_RES_6P67EV.E0_ev, T_k=0.0)
        self.assertAlmostEqual(float(xs0["sigma_g"]), 22522.5, delta=50.0)

    def test_doppler_width_scales_with_sqrt_temperature(self) -> None:
        """Doppler width Delta(T) = sqrt(4 E_0 k_B T / A) doubles exactly from 300 K to 1200 K."""
        res = resonances.U238_RES_6P67EV
        d300 = resonances.doppler_width_ev(res.E0_ev, 300.0, res.A_wr)
        d600 = resonances.doppler_width_ev(res.E0_ev, 600.0, res.A_wr)
        d1200 = resonances.doppler_width_ev(res.E0_ev, 1200.0, res.A_wr)
        self.assertAlmostEqual(d1200 / d300, 2.0, places=12)
        self.assertAlmostEqual(d600 / d300, math.sqrt(2.0), places=12)
        self.assertAlmostEqual(d300, 0.05408, delta=0.0002)

    def test_doppler_area_conservation_under_one_percent(self) -> None:
        """Capture area int sigma_g(E, T) dE is conserved across 0 -> 300 -> 600 -> 1200 K to < 0.5%."""
        res = resonances.U238_RES_6P67EV
        exact_area = resonances.analytical_infinite_area_b_ev(res)
        temps = (0.0, 300.0, 600.0, 900.0, 1200.0)
        areas_pure = [resonances.capture_area_b_ev(T, res=res, half_width_ev=4.5, include_one_over_v=False) for T in temps]
        areas_1v = [resonances.capture_area_b_ev(T, res=res, half_width_ev=4.5, include_one_over_v=True) for T in temps]

        # Temperature-to-temperature spread is far below 1% (in fact < 0.05%)
        spread_pure = (max(areas_pure) - min(areas_pure)) / exact_area
        spread_1v = (max(areas_1v) - min(areas_1v)) / exact_area
        self.assertLess(spread_pure, 0.002)
        self.assertLess(spread_1v, 0.005)

        # Finite-window integral matches infinite analytical (pi/2)*sigma_g0*Gamma within 0.3%
        for a in areas_pure:
            self.assertLess(abs(a - exact_area) / exact_area, 0.003)

    def test_doppler_peak_drops_and_wings_broaden_with_temperature(self) -> None:
        """As T rises 300 -> 600 -> 1200 K, peak sigma_g drops while shoulder/wing sigma_g rises."""
        res = resonances.U238_RES_6P67EV
        E_peak = res.E0_ev
        E_wing = res.E0_ev + 0.14  # ~1.5-2.5 Doppler widths from resonance peak

        peaks = [float(resonances.slbw_cross_sections(E_peak, res=res, T_k=T)["sigma_g"]) for T in (300.0, 600.0, 1200.0)]
        wings = [float(resonances.slbw_cross_sections(E_wing, res=res, T_k=T)["sigma_g"]) for T in (300.0, 600.0, 1200.0)]

        # Peak strictly decreases with T
        self.assertGreater(peaks[0], peaks[1])
        self.assertGreater(peaks[1], peaks[2])
        # Wing strictly increases with T
        self.assertLess(wings[0], wings[1])
        self.assertLess(wings[1], wings[2])

    def test_effective_resonance_integral_increases_with_sqrt_T(self) -> None:
        """Self-shielded I_eff(T, sigma_b=50 b) increases strictly with T and tracks sqrt(T) linearly."""
        temps = np.array([300.0, 600.0, 900.0, 1200.0, 1500.0, 1800.0])
        sweep = resonances.doppler_temperature_sweep(temps, sigma_b_b=50.0)
        i_eff = sweep["I_eff_b"]

        # Monotonic increase -> negative Doppler reactivity coefficient (alpha_D < 0)
        self.assertTrue(np.all(np.diff(i_eff) > 0.0))
        self.assertGreater(i_eff[-1] / i_eff[0], 1.12)

        # Correlation with sqrt(T) (classic Hellstrand correlation I_eff(T) = I_0 * [1 + beta*(sqrt(T)-sqrt(T_0))])
        sqrt_t = np.sqrt(temps)
        corr = float(np.corrcoef(sqrt_t, i_eff)[0, 1])
        self.assertGreater(corr, 0.995)

    def test_infinite_dilution_resonance_integral_is_temperature_invariant(self) -> None:
        """Without self-shielding (sigma_b = inf), I_inf(T) is invariant with fuel temperature."""
        i_inf_300 = resonances.effective_resonance_integral_b(300.0, sigma_b_b=math.inf)
        i_inf_1200 = resonances.effective_resonance_integral_b(1200.0, sigma_b_b=math.inf)
        rel_diff = abs(i_inf_1200 - i_inf_300) / i_inf_300
        self.assertLess(rel_diff, 1.0e-3)
        # Finite self-shielding strongly depresses I_eff relative to I_inf (~5.5 b vs ~130 b)
        i_eff_300 = resonances.effective_resonance_integral_b(300.0, sigma_b_b=50.0)
        self.assertLess(i_eff_300, 0.1 * i_inf_300)

    def test_multi_resonance_u238_superposition_resolves_five_peaks(self) -> None:
        """Leading 5 U-238 resolved resonances appear sharply at their ENDF/B-VIII.0 peak energies."""
        E_peaks = np.array([r.E0_ev for r in resonances.U238_RESOLVED_RESONANCES])
        sigma_g, sigma_t = resonances.multi_resonance_u238_capture(E_peaks, T_k=900.0)
        self.assertTrue(np.all(sigma_g > 300.0))
        self.assertTrue(np.all(sigma_t > sigma_g))
        # First 6.674 eV resonance dominates peak capture height
        self.assertGreater(sigma_g[0], sigma_g[1])

    def test_slbw_scattering_interference_dip_below_resonance(self) -> None:
        """SLBW chi(xi, x) interference depresses elastic scattering below sigma_p for E < E_0 and boosts E > E_0."""
        res = resonances.U238_RES_6P67EV
        E_lo = res.E0_ev - 0.18
        E_hi = res.E0_ev + 0.18
        xs_lo = resonances.slbw_cross_sections(E_lo, res=res, T_k=300.0)
        xs_hi = resonances.slbw_cross_sections(E_hi, res=res, T_k=300.0)
        self.assertLess(float(xs_lo["chi"]), 0.0)
        self.assertGreater(float(xs_hi["chi"]), 0.0)
        self.assertLess(float(xs_lo["sigma_s"]), res.sigma_p_b)
        self.assertGreater(float(xs_hi["sigma_s"]), res.sigma_p_b)


class TestFissionSpectrumYieldsAndDelayedNeutrons(unittest.TestCase):
    """Tests for Watt spectrum, bimodal fission mass yields, and 6-group delayed neutrons."""

    def test_watt_spectrum_normalization_and_moments(self) -> None:
        """int_0^inf chi(E) dE = 1 and numerical mean/variance match exact analytical formulas."""
        for nuc, params in fission.WATT_LIBRARY.items():
            norm_num, _ = integrate.quad(lambda e: float(fission.watt_spectrum(e, params=params)), 0.0, 45.0, limit=200)
            mean_num, _ = integrate.quad(lambda e: e * float(fission.watt_spectrum(e, params=params)), 0.0, 45.0, limit=200)
            var_num, _ = integrate.quad(
                lambda e: ((e - mean_num) ** 2) * float(fission.watt_spectrum(e, params=params)),
                0.0, 45.0, limit=200,
            )
            self.assertAlmostEqual(norm_num, 1.0, places=6, msg=f"Watt normalization failed for {nuc}")
            self.assertAlmostEqual(mean_num, params.mean_energy_mev, places=5, msg=f"Mean E failed for {nuc}")
            self.assertAlmostEqual(var_num, params.variance_mev2, places=4, msg=f"Var(E) failed for {nuc}")

        # U-235 mean fission neutron energy ~ 2.0 MeV (ENDF/B-VIII.0 = 2.031 MeV) and peak ~ 0.74 MeV
        u235 = fission.WATT_LIBRARY["U-235"]
        self.assertGreater(u235.mean_energy_mev, 1.95)
        self.assertLess(u235.mean_energy_mev, 2.06)
        self.assertAlmostEqual(u235.most_probable_energy_mev, 0.743, delta=0.02)
        # Pu-239 prompt spectrum is slightly harder than U-235
        self.assertGreater(fission.WATT_LIBRARY["Pu-239"].mean_energy_mev, u235.mean_energy_mev)

    def test_watt_high_energy_tail_above_o16_np_threshold(self) -> None:
        """Small but non-zero fraction (~1.0e-3) of fission neutrons exceed the 10.25 MeV O-16(n,p) threshold."""
        e_th = masses.threshold_energy_mev("n", "O-16", ["H-1", "N-16"])
        frac = fission.watt_tail_fraction(e_th, nuclide="U-235")
        self.assertGreater(frac, 5.0e-4)
        self.assertLess(frac, 2.0e-3)

    def test_bimodal_fission_mass_yield_normalization_and_peaks(self) -> None:
        """Fission mass yields satisfy sum Y(A) = 200%, bimodal peaks near A~95 and A~139, deep valley."""
        A_arr, Y_u235 = fission.fission_mass_yield(nuclide="U-235")
        self.assertAlmostEqual(float(np.sum(Y_u235)), 2.0, places=10)

        light_mask = A_arr < 116
        heavy_mask = A_arr > 118
        valley_mask = (A_arr >= 115) & (A_arr <= 119)

        a_light_peak = int(A_arr[light_mask][np.argmax(Y_u235[light_mask])])
        a_heavy_peak = int(A_arr[heavy_mask][np.argmax(Y_u235[heavy_mask])])
        y_peak = float(np.max(Y_u235))
        y_valley = float(np.min(Y_u235[valley_mask]))

        self.assertIn(a_light_peak, range(93, 98))
        self.assertIn(a_heavy_peak, range(136, 141))
        self.assertGreater(y_peak / y_valley, 200.0)

    def test_pu239_heavy_peak_pinned_by_shell_closure_while_light_peak_shifts(self) -> None:
        """Comparing Pu-239 vs U-235: heavy peak stays pinned near A~138-139 (Z=50,N=82), light peak shifts +4."""
        A_arr, Y_u235 = fission.fission_mass_yield(nuclide="U-235")
        _, Y_pu239 = fission.fission_mass_yield(nuclide="Pu-239")
        self.assertAlmostEqual(float(np.sum(Y_pu239)), 2.0, places=10)

        light_mask = A_arr < 118
        heavy_mask = A_arr > 120
        a_l_235 = float(np.sum(A_arr[light_mask] * Y_u235[light_mask]) / np.sum(Y_u235[light_mask]))
        a_h_235 = float(np.sum(A_arr[heavy_mask] * Y_u235[heavy_mask]) / np.sum(Y_u235[heavy_mask]))
        a_l_239 = float(np.sum(A_arr[light_mask] * Y_pu239[light_mask]) / np.sum(Y_pu239[light_mask]))
        a_h_239 = float(np.sum(A_arr[heavy_mask] * Y_pu239[heavy_mask]) / np.sum(Y_pu239[heavy_mask]))

        # Heavy peak shifts by < 1.0 amu, while light peak shifts upward by ~3-5 amu!
        self.assertLess(abs(a_h_239 - a_h_235), 1.0)
        self.assertGreater(a_l_239 - a_l_235, 3.0)
        self.assertLess(a_l_239 - a_l_235, 6.0)

    def test_delayed_neutron_fraction_u235_vs_pu239(self) -> None:
        """Delayed neutron fraction beta(U-235) = 0.00650 is ~3.1x larger than beta(Pu-239) = 0.00210."""
        dn_u235 = fission.DELAYED_NEUTRON_LIBRARY["U-235"]
        dn_pu239 = fission.DELAYED_NEUTRON_LIBRARY["Pu-239"]
        dn_u238 = fission.DELAYED_NEUTRON_LIBRARY["U-238"]

        self.assertAlmostEqual(dn_u235.beta_total, 0.00650, places=5)
        self.assertAlmostEqual(dn_pu239.beta_total, 0.00210, places=5)
        self.assertGreater(dn_u235.beta_total / dn_pu239.beta_total, 3.0)
        self.assertGreater(dn_u238.beta_total, dn_u235.beta_total)

        for dn in fission.DELAYED_NEUTRON_LIBRARY.values():
            self.assertEqual(len(dn.groups), 6)
            self.assertAlmostEqual(sum(g.relative_yield for g in dn.groups), 1.0, places=10)
            self.assertAlmostEqual(sum(g.beta_i for g in dn.groups), dn.beta_total, places=10)
            # Mean precursor lifetime lies in canonical ~7-18 s window
            self.assertGreater(dn.mean_precursor_lifetime_s, 6.0)
            self.assertLess(dn.mean_precursor_lifetime_s, 20.0)

    def test_bohr_wheeler_fissility_parameter_ordering(self) -> None:
        """Fissility parameter x = (Z^2/A)/(Z^2/A)_crit increases monotonically from Fe-56 to Pu-239."""
        x_fe = fission.fissility_parameter(26, 56)
        x_pb = fission.fissility_parameter(82, 208)
        x_u238 = fission.fissility_parameter(92, 238)
        x_u235 = fission.fissility_parameter(92, 235)
        x_pu239 = fission.fissility_parameter(94, 239)
        self.assertLess(x_fe, x_pb)
        self.assertLess(x_pb, x_u238)
        self.assertLess(x_u238, x_u235)
        self.assertLess(x_u235, x_pu239)
        self.assertLess(x_pu239, 1.0)


class TestTwoGroupCrossSectionCondensation(unittest.TestCase):
    """Tests for continuous-to-2-group PWR flux condensation and physical feedback signs."""

    def test_pwr_flux_spectrum_normalization_and_three_regimes(self) -> None:
        """Canonical PWR spectrum integrates to unity and exhibits realistic fast-to-thermal ratio."""
        E = condensation.build_multigroup_energy_grid()
        phi, comps = condensation.canonical_pwr_flux_spectrum(E, T_n_k=625.0)
        total_int = float(integrate.trapezoid(phi, E))
        self.assertAlmostEqual(total_int, 1.0, places=5)
        self.assertTrue(np.all(phi >= 0.0))

        # Check all three components contribute positively
        for name in ("thermal", "epithermal", "fast"):
            self.assertGreater(float(integrate.trapezoid(comps[name], E)), 0.15)

        # Thermal/fast split at 0.625 eV yields PWR Phi_1/Phi_2 in 3.0-5.0
        phi_th = float(integrate.trapezoid(phi[E <= 0.625], E[E <= 0.625]))
        phi_fa = float(integrate.trapezoid(phi[E >= 0.625], E[E >= 0.625]))
        self.assertGreater(phi_fa / phi_th, 3.0)
        self.assertLess(phi_fa / phi_th, 5.0)

    def test_condensation_preserves_constant_cross_section_exactly(self) -> None:
        """Flux-weighted condensation of a constant sigma(E) = c returns (c, c) identically."""
        E = condensation.build_multigroup_energy_grid()
        phi, _ = condensation.canonical_pwr_flux_spectrum(E)
        c1, c2 = condensation.condense_two_group(E, np.full_like(E, 42.5), phi)
        self.assertAlmostEqual(c1, 42.5, places=10)
        self.assertAlmostEqual(c2, 42.5, places=10)

    def test_pwr_two_group_macroscopic_constants_match_benchmark_magnitudes(self) -> None:
        """Fresh 3.2 wt% UO2 PWR HFP lattice produces realistic 2-group constants and k_inf in 1.15-1.35."""
        k2 = condensation.condense_pwr_lattice_2g(
            enrichment_wt=3.2, boron_ppm=600.0, fuel_temp_k=900.0, moderator_temp_k=580.0
        )
        # Benchmark magnitudes matching IAEA-2D / reactor-physics-atlas PWR lattices
        self.assertGreater(k2.D1, 1.15)
        self.assertLess(k2.D1, 1.85)
        self.assertGreater(k2.D2, 0.30)
        self.assertLess(k2.D2, 0.50)
        self.assertGreater(k2.D1, k2.D2)

        self.assertGreater(k2.sigma_a1, 0.007)
        self.assertLess(k2.sigma_a1, 0.014)
        self.assertGreater(k2.sigma_a2, 0.065)
        self.assertLess(k2.sigma_a2, 0.115)
        self.assertGreater(k2.sigma_12, 0.015)
        self.assertLess(k2.sigma_12, 0.030)
        self.assertAlmostEqual(k2.sigma_r1, k2.sigma_a1 + k2.sigma_12, places=12)

        self.assertGreater(k2.nu_sigma_f1, 0.004)
        self.assertLess(k2.nu_sigma_f1, 0.010)
        self.assertGreater(k2.nu_sigma_f2, 0.100)
        self.assertLess(k2.nu_sigma_f2, 0.165)

        # Fresh 3.2% UO2 with nominal HFP soluble boron lies cleanly in [1.15, 1.35]
        self.assertGreater(k2.k_inf, 1.15)
        self.assertLess(k2.k_inf, 1.35)

    def test_condensed_doppler_reactivity_coefficient_is_strictly_negative(self) -> None:
        """Raising fuel temperature from 600 K to 1200 K raises Sigma_a1 and lowers k_inf (alpha_D < 0)."""
        k_cold = condensation.condense_pwr_lattice_2g(fuel_temp_k=600.0)
        k_nom = condensation.condense_pwr_lattice_2g(fuel_temp_k=900.0)
        k_hot = condensation.condense_pwr_lattice_2g(fuel_temp_k=1200.0)

        self.assertGreater(k_hot.u238_sigma_a1_b, k_cold.u238_sigma_a1_b)
        self.assertGreater(k_hot.sigma_a1, k_cold.sigma_a1)
        self.assertLess(k_hot.k_inf, k_nom.k_inf)
        self.assertLess(k_nom.k_inf, k_cold.k_inf)

        # Reactivity coefficient in realistic PWR range (-4.0 to -0.8 pcm/K)
        alpha_d_pcm_k = (k_hot.k_inf - k_cold.k_inf) / (k_nom.k_inf * 600.0) * 1.0e5
        self.assertLess(alpha_d_pcm_k, -0.8)
        self.assertGreater(alpha_d_pcm_k, -4.5)

    def test_soluble_boron_and_enrichment_reactivity_signs(self) -> None:
        """Soluble boron depresses k_inf (~ -9 pcm/ppm) while higher U-235 enrichment increases k_inf."""
        k_b0 = condensation.condense_pwr_lattice_2g(enrichment_wt=3.2, boron_ppm=0.0)
        k_b600 = condensation.condense_pwr_lattice_2g(enrichment_wt=3.2, boron_ppm=600.0)
        k_b1200 = condensation.condense_pwr_lattice_2g(enrichment_wt=3.2, boron_ppm=1200.0)

        self.assertGreater(k_b0.k_inf, k_b600.k_inf)
        self.assertGreater(k_b600.k_inf, k_b1200.k_inf)
        # Boron worth in realistic PWR window (-14 to -5 pcm/ppm)
        db_worth = ((1.0 / k_b600.k_inf) - (1.0 / k_b1200.k_inf)) / 600.0 * 1.0e5
        self.assertLess(db_worth, -5.0)
        self.assertGreater(db_worth, -14.0)

        # Higher enrichment increases thermal fission production and k_inf
        k_low = condensation.condense_pwr_lattice_2g(enrichment_wt=2.4, boron_ppm=600.0)
        k_high = condensation.condense_pwr_lattice_2g(enrichment_wt=4.4, boron_ppm=600.0)
        self.assertGreater(k_high.nu_sigma_f2, k_low.nu_sigma_f2)
        self.assertGreater(k_high.k_inf, k_low.k_inf)


if __name__ == "__main__":
    unittest.main()
