"""nucdata — First-Principles Microscopic Nuclear Structure & Evaluated Nuclear Data Package.

Pillar 02 of the Zephyr-zzf27 seven-repository nuclear engineering closed loop:
  01 mathematical-physics-map -> 02 nuclear-physics-data
      -> 03 reactor-physics-atlas & 04 neutron-montecarlo-lab

Submodules:
  - masses:       AME2020 atomic mass evaluation dataset, Bethe-Weizsaecker SEMF,
                  magic numbers, separation energies, and reaction Q-values / thresholds.
  - resonances:   Single-Level Breit-Wigner (SLBW) cross sections and exact Faddeeva/Voigt
                  Doppler broadening for ENDF/B-VIII.0 U-238 (6.674 eV) + self-shielding.
  - fission:      ENDF/B-VIII.0 Watt fission neutron spectra and bimodal mass yield Y(A).
  - condensation: Spectrum-weighted multi-group cross-section condensation bridging
                  microscopic ENDF data to 2-group PWR diffusion & Monte Carlo constants.
"""

from . import condensation, fission, masses, resonances

__all__ = ["masses", "resonances", "fission", "condensation"]
__version__ = "1.0.0"
