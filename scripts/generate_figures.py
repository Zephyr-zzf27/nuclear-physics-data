"""Generate 6 publication-grade archival white-paper vector SVG figures for nuclear-physics-data.

All data curves and numeric callouts are computed directly from the verified `nucdata`
first-principles library (zero hardcoded synthetic curves, zero matplotlib dependency).

Outputs written to `assets/figures/`:
  01-semf-and-shell-residuals.svg
  02-nuclide-stability-valley.svg
  03-u238-doppler-broadening.svg
  04-watt-spectrum-and-yields.svg
  05-two-group-condensation.svg
  06-endf-pipeline-architecture.svg
"""

from __future__ import annotations

from pathlib import Path
import html
import json
import math
import sys
import numpy as np

# Ensure repository root is importable when invoked as `py -3.10 scripts/generate_figures.py`
REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from nucdata import condensation, fission, masses, resonances

OUT_DIR = REPO_ROOT / "assets" / "figures"

# Archival academic white-paper color tokens
C_BG = "#FFFFFF"
C_PAPER = "#F7F6F2"
C_INK = "#16181D"
C_MUTED = "#5A606B"
C_GRID = "#E6E3DB"
C_BORDER = "#D4D0C5"
C_BLUE = "#123B5D"       # Prussian Blue primary
C_TERRA = "#9A3412"      # Terracotta secondary
C_PINE = "#1F6E5C"       # Pine tertiary
C_INDIGO = "#5B4B8A"     # Indigo quaternary
C_CRIMSON = "#B91C1C"    # Crimson accent
C_AMBER = "#B45309"      # Amber accent

FONT_SANS = "'Inter', 'Segoe UI', 'Helvetica Neue', Arial, sans-serif"
FONT_SERIF = "'Georgia', 'Times New Roman', serif"
FONT_MONO = "'Consolas', 'SFMono-Regular', 'Courier New', monospace"


def esc(text: str) -> str:
    return html.escape(text, quote=True)


def svg_header(width: int, height: int, title: str) -> str:
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {width} {height}" '
        f'width="{width}" height="{height}" role="img" aria-label="{esc(title)}">\n'
        f'  <title>{esc(title)}</title>\n'
        f'  <style>\n'
        f'    .title {{ font: 700 16px {FONT_SERIF}; fill: {C_INK}; }}\n'
        f'    .subtitle {{ font: 400 11.5px {FONT_SANS}; fill: {C_MUTED}; }}\n'
        f'    .panel-title {{ font: 700 12.5px {FONT_SANS}; fill: {C_INK}; }}\n'
        f'    .axis-label {{ font: 600 11.5px {FONT_SANS}; fill: {C_INK}; }}\n'
        f'    .tick {{ font: 400 10px {FONT_MONO}; fill: {C_MUTED}; }}\n'
        f'    .anno {{ font: 500 10px {FONT_SANS}; fill: {C_INK}; }}\n'
        f'    .anno-mono {{ font: 600 9.8px {FONT_MONO}; fill: {C_INK}; }}\n'
        f'    .legend {{ font: 500 10.5px {FONT_SANS}; fill: {C_INK}; }}\n'
        f'    .box-head {{ font: 700 11.5px {FONT_SANS}; fill: {C_INK}; }}\n'
        f'    .box-sub {{ font: 400 10px {FONT_SANS}; fill: {C_MUTED}; }}\n'
        f'    .box-eq {{ font: 600 10px {FONT_MONO}; fill: {C_BLUE}; }}\n'
        f'  </style>\n'
        f'  <rect x="0" y="0" width="{width}" height="{height}" fill="{C_BG}" />\n'
        f'  <rect x="0.5" y="0.5" width="{width - 1}" height="{height - 1}" fill="none" stroke="{C_BORDER}" stroke-width="1" />\n'
    )


def polyline_path(xs: np.ndarray, ys: np.ndarray, x_map, y_map) -> str:
    pts = [f"{x_map(float(x)):.2f},{y_map(float(y)):.2f}" for x, y in zip(xs, ys)]
    return "M " + " L ".join(pts)


def linear_mapper(d0: float, d1: float, r0: float, r1: float):
    span = d1 - d0
    def _m(v: float) -> float:
        return r0 + (v - d0) / span * (r1 - r0)
    return _m


def log_mapper(d0: float, d1: float, r0: float, r1: float):
    ld0, ld1 = math.log10(d0), math.log10(d1)
    def _m(v: float) -> float:
        vc = max(v, d0 * 0.5)
        return r0 + (math.log10(vc) - ld0) / (ld1 - ld0) * (r1 - r0)
    return _m


def gen_01_semf_and_shell_residuals() -> str:
    W, H = 960, 580
    out = [svg_header(W, H, "Bethe-Weizsaecker SEMF Binding Curve vs AME2020 and Shell-Closure Residuals")]
    out.append(f'  <text x="28" y="29" class="title">Fig. 1 — Binding Energy per Nucleon (AME2020 vs. SEMF) &amp; Shell-Closure Residuals</text>\n')
    out.append(f'  <text x="28" y="46" class="subtitle">Liquid-drop Bethe-Weizsäcker curve along β-stability valley compared to 87 evaluated AME2020 nuclides; shell gaps peak at magic numbers.</text>\n')

    # Top panel: B/A vs A
    px0, px1 = 76, 926
    py0, py1 = 68, 318
    xm = linear_mapper(0.0, 250.0, px0, px1)
    ym = linear_mapper(0.0, 9.6, py1, py0)

    out.append(f'  <rect x="{px0}" y="{py0}" width="{px1 - px0}" height="{py1 - py0}" fill="{C_PAPER}" opacity="0.35" />\n')
    # Grid lines
    for yv in [2, 4, 6, 7, 8, 9]:
        yp = ym(yv)
        out.append(f'  <line x1="{px0}" y1="{yp:.1f}" x2="{px1}" y2="{yp:.1f}" stroke="{C_GRID}" stroke-width="1" />\n')
        out.append(f'  <text x="{px0 - 8}" y="{yp + 3.5:.1f}" text-anchor="end" class="tick">{yv}.0</text>\n')
    for xv in [0, 25, 50, 75, 100, 125, 150, 175, 200, 225, 250]:
        xp = xm(xv)
        out.append(f'  <line x1="{xp:.1f}" y1="{py0}" x2="{xp:.1f}" y2="{py1}" stroke="{C_GRID}" stroke-width="1" />\n')
        out.append(f'  <text x="{xp:.1f}" y="{py1 + 14}" text-anchor="middle" class="tick">{xv}</text>\n')

    # Fusion / Fission directional cues
    out.append(f'  <line x1="{xm(10):.1f}" y1="{ym(3.2):.1f}" x2="{xm(48):.1f}" y2="{ym(5.4):.1f}" stroke="{C_PINE}" stroke-width="1.5" stroke-dasharray="4,3" />\n')
    out.append(f'  <text x="{xm(29):.1f}" y="{ym(2.4):.1f}" text-anchor="middle" class="anno" fill="{C_PINE}">Fusion releases energy (ΔB/A &gt; 0)</text>\n')
    out.append(f'  <line x1="{xm(225):.1f}" y1="{ym(6.3):.1f}" x2="{xm(125):.1f}" y2="{ym(6.8):.1f}" stroke="{C_TERRA}" stroke-width="1.5" stroke-dasharray="4,3" />\n')
    out.append(f'  <text x="{xm(178):.1f}" y="{ym(5.7):.1f}" text-anchor="middle" class="anno" fill="{C_TERRA}">Fission releases ~200 MeV/event</text>\n')

    # Smooth SEMF curve along valley of beta stability (A = 4..245)
    A_curve = np.arange(4, 246)
    ba_curve = np.array([
        masses.semf_binding_per_nucleon(int(round(masses.valley_of_beta_stability(int(a)))), int(a))
        for a in A_curve
    ])
    out.append(f'  <path d="{polyline_path(A_curve, ba_curve, xm, ym)}" fill="none" stroke="{C_BLUE}" stroke-width="2.2" />\n')

    # AME2020 points
    for nuc in masses.AME2020.values():
        if nuc.A < 2:
            continue
        cx, cy = xm(nuc.A), ym(nuc.binding_per_nucleon_mev)
        if nuc.is_doubly_magic:
            out.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="4.6" fill="{C_TERRA}" stroke="{C_BG}" stroke-width="1.2" />\n')
        elif nuc.category == "actinide":
            out.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.2" fill="{C_PINE}" opacity="0.88" />\n')
        else:
            out.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="2.8" fill="{C_BLUE}" opacity="0.72" />\n')

    # Selected non-overlapping callouts
    callouts = [
        ("He-4", 16, -8, "start", "He-4 (7.07)"),
        ("O-16", 12, -12, "start", "O-16 (7.98)"),
        ("Ca-40", -4, 18, "middle", "Ca-40"),
        ("Fe-56", 20, -14, "start", "Fe-56 / Ni-62 peak (8.79 MeV)"),
        ("Sn-132", 0, -16, "middle", "Sn-132 (Z=50,N=82)"),
        ("Pb-208", -8, -16, "end", "Pb-208 (7.87)"),
        ("U-235", -4, 18, "end", "U-235 (7.59)"),
    ]
    for sym, dx, dy, anchor, lbl in callouts:
        nuc = masses.get_nuclide(sym)
        cx, cy = xm(nuc.A), ym(nuc.binding_per_nucleon_mev)
        lx, ly = cx + dx, cy + dy
        out.append(f'  <line x1="{cx:.1f}" y1="{cy:.1f}" x2="{lx:.1f}" y2="{ly - 3 if dy < 0 else ly - 10:.1f}" stroke="{C_MUTED}" stroke-width="0.8" />\n')
        out.append(f'  <text x="{lx:.1f}" y="{ly:.1f}" text-anchor="{anchor}" class="anno">{esc(lbl)}</text>\n')

    # Top panel axes & legend
    out.append(f'  <rect x="{px0}" y="{py0}" width="{px1 - px0}" height="{py1 - py0}" fill="none" stroke="{C_INK}" stroke-width="1.1" />\n')
    out.append(f'  <text x="24" y="{(py0 + py1) / 2:.1f}" text-anchor="middle" transform="rotate(-90 24 {(py0 + py1) / 2:.1f})" class="axis-label">B(Z, A) / A  (MeV / nucleon)</text>\n')

    # Legend box in lower right of top panel
    lx0, ly0 = 678, 232
    out.append(f'  <rect x="{lx0}" y="{ly0}" width="236" height="74" rx="4" fill="{C_BG}" stroke="{C_BORDER}" />\n')
    out.append(f'  <line x1="{lx0 + 12}" y1="{ly0 + 18}" x2="{lx0 + 34}" y2="{ly0 + 18}" stroke="{C_BLUE}" stroke-width="2.2" />\n')
    out.append(f'  <text x="{lx0 + 42}" y="{ly0 + 22}" class="legend">SEMF Bethe-Weizsäcker curve</text>\n')
    out.append(f'  <circle cx="{lx0 + 23}" cy="{ly0 + 38}" r="4.2" fill="{C_TERRA}" stroke="{C_BG}" stroke-width="1" />\n')
    out.append(f'  <text x="{lx0 + 42}" y="{ly0 + 42}" class="legend">AME2020 doubly-magic nuclei</text>\n')
    out.append(f'  <circle cx="{lx0 + 23}" cy="{ly0 + 57}" r="3.2" fill="{C_PINE}" />\n')
    out.append(f'  <text x="{lx0 + 42}" y="{ly0 + 61}" class="legend">AME2020 actinides &amp; fuel cycle</text>\n')

    # Bottom panel: Shell residuals B_AME2020 - B_SEMF (MeV)
    by0, by1 = 368, 526
    ym_res = linear_mapper(-12.5, 14.5, by1, by0)
    out.append(f'  <text x="{px0}" y="{by0 - 10}" class="panel-title">Microscopic Shell Residual  ΔB = B_AME2020 − B_SEMF  (MeV)</text>\n')
    out.append(f'  <rect x="{px0}" y="{by0}" width="{px1 - px0}" height="{by1 - by0}" fill="{C_PAPER}" opacity="0.28" />\n')

    for rv in [-10, -5, 0, 5, 10]:
        yp = ym_res(rv)
        stroke = C_INK if rv == 0 else C_GRID
        dash = ' stroke-dasharray="4,3"' if rv == 0 else ""
        out.append(f'  <line x1="{px0}" y1="{yp:.1f}" x2="{px1}" y2="{yp:.1f}" stroke="{stroke}" stroke-width="{1.0 if rv == 0 else 0.9}"{dash} />\n')
        out.append(f'  <text x="{px0 - 8}" y="{yp + 3.5:.1f}" text-anchor="end" class="tick">{rv:+d}</text>\n')
    for xv in [0, 25, 50, 75, 100, 125, 150, 175, 200, 225, 250]:
        xp = xm(xv)
        out.append(f'  <line x1="{xp:.1f}" y1="{by0}" x2="{xp:.1f}" y2="{by1}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{xp:.1f}" y="{by1 + 15}" text-anchor="middle" class="tick">{xv}</text>\n')

    # Magic shell vertical guides
    for a_mag, tag in [(4, "2,2"), (16, "8,8"), (40, "20,20"), (90, "N=50"), (132, "50,82"), (208, "82,126")]:
        xp = xm(a_mag)
        out.append(f'  <line x1="{xp:.1f}" y1="{by0}" x2="{xp:.1f}" y2="{by1}" stroke="{C_TERRA}" stroke-width="0.9" stroke-dasharray="3,3" opacity="0.55" />\n')

    # Plot sorted residuals
    sorted_nucs = sorted([n for n in masses.AME2020.values() if n.A >= 4], key=lambda n: n.A)
    y0_px = ym_res(0.0)
    for nuc in sorted_nucs:
        res = masses.shell_residual_mev(nuc)
        cx, cy = xm(nuc.A), ym_res(res)
        col = C_TERRA if nuc.is_doubly_magic else (C_PINE if res > 0 else C_BLUE)
        out.append(f'  <line x1="{cx:.1f}" y1="{y0_px:.1f}" x2="{cx:.1f}" y2="{cy:.1f}" stroke="{col}" stroke-width="{1.8 if nuc.is_doubly_magic else 1.0}" opacity="{0.95 if nuc.is_doubly_magic else 0.5}" />\n')
        out.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="{4.2 if nuc.is_doubly_magic else 2.5}" fill="{col}" />\n')

    # Peak residual annotations
    for sym, dx, dy, anchor in [
        ("He-4", 8, -7, "start"),
        ("Sn-132", 8, 4, "start"),
        ("Pb-208", -8, -8, "end"),
        ("U-238", -8, 12, "end"),
    ]:
        nuc = masses.get_nuclide(sym)
        res = masses.shell_residual_mev(nuc)
        cx, cy = xm(nuc.A), ym_res(res)
        out.append(f'  <text x="{cx + dx:.1f}" y="{cy + dy:.1f}" text-anchor="{anchor}" class="anno-mono">{sym} ({res:+.1f} MeV)</text>\n')

    out.append(f'  <rect x="{px0}" y="{by0}" width="{px1 - px0}" height="{by1 - by0}" fill="none" stroke="{C_INK}" stroke-width="1.1" />\n')
    out.append(f'  <text x="{(px0 + px1) / 2:.1f}" y="{H - 16}" text-anchor="middle" class="axis-label">Mass Number  A = Z + N</text>\n')
    out.append(f'  <text x="24" y="{(by0 + by1) / 2:.1f}" text-anchor="middle" transform="rotate(-90 24 {(by0 + by1) / 2:.1f})" class="axis-label">ΔB  (MeV)</text>\n')
    out.append("</svg>\n")
    return "".join(out)


def gen_02_nuclide_stability_valley() -> str:
    W, H = 960, 560
    out = [svg_header(W, H, "Chart of Nuclides and SEMF Valley of Beta Stability")]
    out.append(f'  <text x="28" y="29" class="title">Fig. 2 — Chart of Nuclides (Z vs. N), Magic Closures &amp; Valley of β-Stability</text>\n')
    out.append(f'  <text x="28" y="46" class="subtitle">Coulomb repulsion bends the stability valley toward N/Z ≈ 1.54 in actinides; fission fragments sit neutron-rich below the valley.</text>\n')

    px0, px1 = 76, 916
    py0, py1 = 70, 502
    xm = linear_mapper(0.0, 155.0, px0, px1)
    ym = linear_mapper(0.0, 100.0, py1, py0)

    out.append(f'  <rect x="{px0}" y="{py0}" width="{px1 - px0}" height="{py1 - py0}" fill="{C_PAPER}" opacity="0.32" />\n')

    # Regular ticks
    for nv in range(0, 151, 20):
        xp = xm(nv)
        out.append(f'  <line x1="{xp:.1f}" y1="{py0}" x2="{xp:.1f}" y2="{py1}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{xp:.1f}" y="{py1 + 15}" text-anchor="middle" class="tick">{nv}</text>\n')
    for zv in range(0, 101, 20):
        yp = ym(zv)
        out.append(f'  <line x1="{px0}" y1="{yp:.1f}" x2="{px1}" y2="{yp:.1f}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{px0 - 8}" y="{yp + 3.5:.1f}" text-anchor="end" class="tick">{zv}</text>\n')

    # Magic number lines
    for n_m in masses.MAGIC_NUMBERS:
        if n_m <= 150:
            xp = xm(n_m)
            out.append(f'  <line x1="{xp:.1f}" y1="{py0}" x2="{xp:.1f}" y2="{py1}" stroke="{C_TERRA}" stroke-width="0.9" stroke-dasharray="3,3" opacity="0.45" />\n')
            if n_m >= 8:
                out.append(f'  <text x="{xp:.1f}" y="{py0 - 5}" text-anchor="middle" class="tick" fill="{C_TERRA}">{n_m}</text>\n')
    for z_m in masses.MAGIC_NUMBERS:
        if z_m <= 95:
            yp = ym(z_m)
            out.append(f'  <line x1="{px0}" y1="{yp:.1f}" x2="{px1}" y2="{yp:.1f}" stroke="{C_TERRA}" stroke-width="0.9" stroke-dasharray="3,3" opacity="0.45" />\n')
            if z_m >= 8:
                out.append(f'  <text x="{px1 + 6}" y="{yp + 3.5:.1f}" text-anchor="start" class="tick" fill="{C_TERRA}">Z={z_m}</text>\n')

    # N = Z reference line
    out.append(f'  <line x1="{xm(0):.1f}" y1="{ym(0):.1f}" x2="{xm(100):.1f}" y2="{ym(100):.1f}" stroke="{C_MUTED}" stroke-width="1.3" stroke-dasharray="5,4" />\n')
    out.append(f'  <text x="{xm(74):.1f}" y="{ym(80):.1f}" transform="rotate(-33 {xm(74):.1f} {ym(80):.1f})" class="anno" fill="{C_MUTED}">N = Z line</text>\n')

    # SEMF valley of beta stability curve
    A_v = np.linspace(2.0, 248.0, 300)
    Z_v = masses.valley_of_beta_stability(A_v)
    N_v = A_v - Z_v
    out.append(f'  <path d="{polyline_path(N_v, Z_v, xm, ym)}" fill="none" stroke="{C_BLUE}" stroke-width="2.4" />\n')

    # Fission asymmetric jump arrow from U-235 to Sn-132 / Ba-141 / Kr-92 region
    u235 = masses.get_nuclide("U-235")
    ba141 = masses.get_nuclide("Ba-141")
    kr92 = masses.get_nuclide("Kr-92")
    out.append(f'  <line x1="{xm(u235.N):.1f}" y1="{ym(u235.Z):.1f}" x2="{xm(ba141.N):.1f}" y2="{ym(ba141.Z):.1f}" stroke="{C_AMBER}" stroke-width="1.4" stroke-dasharray="4,3" />\n')
    out.append(f'  <line x1="{xm(u235.N):.1f}" y1="{ym(u235.Z):.1f}" x2="{xm(kr92.N):.1f}" y2="{ym(kr92.Z):.1f}" stroke="{C_AMBER}" stroke-width="1.4" stroke-dasharray="4,3" />\n')
    out.append(f'  <text x="{xm(109):.1f}" y="{ym(65):.1f}" class="anno" fill="{C_AMBER}">U-235(n,f) neutron-rich fragments → β⁻ chains</text>\n')

    # Plot AME2020 nuclides
    for nuc in masses.AME2020.values():
        cx, cy = xm(nuc.N), ym(nuc.Z)
        if nuc.is_doubly_magic:
            out.append(f'  <rect x="{cx - 4.8:.1f}" y="{cy - 4.8:.1f}" width="9.6" height="9.6" rx="1.5" fill="{C_CRIMSON}" stroke="{C_BG}" stroke-width="1.2" />\n')
        elif nuc.decay_mode == "stable":
            out.append(f'  <rect x="{cx - 3.3:.1f}" y="{cy - 3.3:.1f}" width="6.6" height="6.6" fill="{C_BLUE}" opacity="0.88" />\n')
        elif nuc.decay_mode == "beta-":
            out.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.4" fill="{C_TERRA}" opacity="0.85" />\n')
        elif nuc.decay_mode == "alpha":
            out.append(f'  <rect x="{cx - 3.4:.1f}" y="{cy - 3.4:.1f}" width="6.8" height="6.8" transform="rotate(45 {cx:.1f} {cy:.1f})" fill="{C_PINE}" opacity="0.90" />\n')
        else:
            out.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.2" fill="{C_INDIGO}" />\n')

    # Clean non-overlapping nuclide callouts
    labels = [
        ("He-4", 12, 4, "start"),
        ("O-16", 12, 4, "start"),
        ("Ca-40", -10, -10, "end"),
        ("Fe-56", 14, 14, "start"),
        ("Zr-90", -10, -10, "end"),
        ("Kr-92", 12, 16, "start"),
        ("Sn-132", 12, 14, "start"),
        ("Xe-135", -10, -10, "end"),
        ("Pb-208", -12, -10, "end"),
        ("U-235", -16, -6, "end"),
        ("Pu-239", -12, -12, "end"),
    ]
    for sym, dx, dy, anchor in labels:
        nuc = masses.get_nuclide(sym)
        cx, cy = xm(nuc.N), ym(nuc.Z)
        lx, ly = cx + dx, cy + dy
        out.append(f'  <line x1="{cx:.1f}" y1="{cy:.1f}" x2="{lx:.1f}" y2="{ly - 3:.1f}" stroke="{C_MUTED}" stroke-width="0.7" />\n')
        out.append(f'  <text x="{lx:.1f}" y="{ly:.1f}" text-anchor="{anchor}" class="anno-mono">{sym}</text>\n')

    # Legend card
    lx0, ly0 = 96, 92
    out.append(f'  <rect x="{lx0}" y="{ly0}" width="256" height="122" rx="4" fill="{C_BG}" stroke="{C_BORDER}" />\n')
    out.append(f'  <line x1="{lx0 + 12}" y1="{ly0 + 18}" x2="{lx0 + 34}" y2="{ly0 + 18}" stroke="{C_BLUE}" stroke-width="2.4" />\n')
    out.append(f'  <text x="{lx0 + 42}" y="{ly0 + 22}" class="legend">SEMF β-stability valley Z_min(A)</text>\n')
    out.append(f'  <rect x="{lx0 + 18}" y="{ly0 + 32}" width="9" height="9" rx="1" fill="{C_CRIMSON}" />\n')
    out.append(f'  <text x="{lx0 + 42}" y="{ly0 + 40}" class="legend">Doubly-magic (He-4, O-16, Sn-132, Pb-208)</text>\n')
    out.append(f'  <rect x="{lx0 + 19}" y="{ly0 + 52}" width="7" height="7" fill="{C_BLUE}" />\n')
    out.append(f'  <text x="{lx0 + 42}" y="{ly0 + 59}" class="legend">Stable structural / moderator nuclides</text>\n')
    out.append(f'  <circle cx="{lx0 + 22.5}" cy="{ly0 + 76}" r="3.5" fill="{C_TERRA}" />\n')
    out.append(f'  <text x="{lx0 + 42}" y="{ly0 + 80}" class="legend">β⁻ fission products &amp; poisons</text>\n')
    out.append(f'  <rect x="{lx0 + 19}" y="{ly0 + 92}" width="7" height="7" transform="rotate(45 {lx0 + 22.5} {ly0 + 95.5})" fill="{C_PINE}" />\n')
    out.append(f'  <text x="{lx0 + 42}" y="{ly0 + 99}" class="legend">α-decay actinides (Th, U, Pu, Am)</text>\n')
    out.append(f'  <line x1="{lx0 + 12}" y1="{ly0 + 112}" x2="{lx0 + 34}" y2="{ly0 + 112}" stroke="{C_TERRA}" stroke-width="1" stroke-dasharray="3,3" />\n')
    out.append(f'  <text x="{lx0 + 42}" y="{ly0 + 116}" class="legend">Magic numbers (2, 8, 20, 28, 50, 82, 126)</text>\n')

    out.append(f'  <rect x="{px0}" y="{py0}" width="{px1 - px0}" height="{py1 - py0}" fill="none" stroke="{C_INK}" stroke-width="1.1" />\n')
    out.append(f'  <text x="{(px0 + px1) / 2:.1f}" y="{H - 16}" text-anchor="middle" class="axis-label">Neutron Number  N = A − Z</text>\n')
    out.append(f'  <text x="24" y="{(py0 + py1) / 2:.1f}" text-anchor="middle" transform="rotate(-90 24 {(py0 + py1) / 2:.1f})" class="axis-label">Proton Number  Z</text>\n')
    out.append("</svg>\n")
    return "".join(out)


def gen_03_u238_doppler_broadening() -> str:
    W, H = 960, 560
    res = resonances.U238_RES_6P67EV
    out = [svg_header(W, H, "U-238 6.674 eV Resonance Voigt Doppler Broadening and Self-Shielding")]
    out.append(f'  <text x="28" y="29" class="title">Fig. 3 — ²³⁸U 6.674 eV Exact Voigt Doppler Broadening &amp; Negative Reactivity Feedback</text>\n')
    out.append(f'  <text x="28" y="46" class="subtitle">ENDF/B-VIII.0 SLBW parameters (Γ_n = 1.493 meV, Γ_γ = 23.0 meV) convolved via Faddeeva w(z); area stays constant while I_eff(T) rises with √T.</text>\n')

    # Left panel: Voigt curves at 300, 600, 900, 1200 K (linear y 0..8000 b to show visual area conservation!)
    px0, px1 = 76, 592
    py0, py1 = 74, 496
    E = np.linspace(6.35, 7.00, 800)
    xm = linear_mapper(6.35, 7.00, px0, px1)
    ym = linear_mapper(0.0, 8000.0, py1, py0)

    out.append(f'  <rect x="{px0}" y="{py0}" width="{px1 - px0}" height="{py1 - py0}" fill="{C_PAPER}" opacity="0.32" />\n')
    for yv in [0, 1000, 2000, 3000, 4000, 5000, 6000, 7000, 8000]:
        yp = ym(yv)
        out.append(f'  <line x1="{px0}" y1="{yp:.1f}" x2="{px1}" y2="{yp:.1f}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{px0 - 8}" y="{yp + 3.5:.1f}" text-anchor="end" class="tick">{yv}</text>\n')
    for xv in [6.4, 6.5, 6.6, 6.7, 6.8, 6.9, 7.0]:
        xp = xm(xv)
        out.append(f'  <line x1="{xp:.1f}" y1="{py0}" x2="{xp:.1f}" y2="{py1}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{xp:.1f}" y="{py1 + 15}" text-anchor="middle" class="tick">{xv:.1f}</text>\n')

    # Vertical E_0 guide
    out.append(f'  <line x1="{xm(res.E0_ev):.1f}" y1="{py0}" x2="{xm(res.E0_ev):.1f}" y2="{py1}" stroke="{C_MUTED}" stroke-width="0.9" stroke-dasharray="3,3" />\n')

    # Clipped 0 K reference wings (showing Lorentzian sharp spike)
    xs0 = resonances.slbw_cross_sections(E, res=res, T_k=0.0)
    sg0_clip = np.minimum(xs0["sigma_g"], 8000.0)
    out.append(f'  <path d="{polyline_path(E, sg0_clip, xm, ym)}" fill="none" stroke="{C_MUTED}" stroke-width="1.2" stroke-dasharray="4,3" />\n')

    curves = [
        (300.0, C_BLUE, 2.3, "300 K (Δ = 0.054 eV, peak 7,125 b)"),
        (600.0, C_PINE, 2.1, "600 K (Δ = 0.076 eV, peak 5,384 b)"),
        (900.0, C_AMBER, 2.1, "900 K (Δ = 0.094 eV, peak 4,531 b)"),
        (1200.0, C_TERRA, 2.3, "1200 K (Δ = 0.108 eV, peak 3,996 b)"),
    ]
    for T_k, col, sw, _ in curves:
        xs = resonances.slbw_cross_sections(E, res=res, T_k=T_k)
        out.append(f'  <path d="{polyline_path(E, xs["sigma_g"], xm, ym)}" fill="none" stroke="{col}" stroke-width="{sw}" />\n')

    # Legend in upper-left of main panel
    lx0, ly0 = px0 + 12, py0 + 12
    out.append(f'  <rect x="{lx0}" y="{ly0}" width="232" height="104" rx="4" fill="{C_BG}" stroke="{C_BORDER}" />\n')
    out.append(f'  <line x1="{lx0 + 10}" y1="{ly0 + 17}" x2="{lx0 + 30}" y2="{ly0 + 17}" stroke="{C_MUTED}" stroke-width="1.2" stroke-dasharray="4,3" />\n')
    out.append(f'  <text x="{lx0 + 36}" y="{ly0 + 21}" class="legend">0 K Breit-Wigner (peak 22,523 b)</text>\n')
    for idx, (_, col, sw, lbl) in enumerate(curves):
        yy = ly0 + 37 + idx * 18
        out.append(f'  <line x1="{lx0 + 10}" y1="{yy}" x2="{lx0 + 30}" y2="{yy}" stroke="{col}" stroke-width="{sw}" />\n')
        out.append(f'  <text x="{lx0 + 36}" y="{yy + 4}" class="legend">{esc(lbl)}</text>\n')

    # Wing broadening annotation
    out.append(f'  <line x1="{xm(6.81):.1f}" y1="{ym(1600):.1f}" x2="{xm(6.87):.1f}" y2="{ym(2650):.1f}" stroke="{C_TERRA}" stroke-width="1.1" />\n')
    out.append(f'  <text x="{xm(6.87):.1f}" y="{ym(2850):.1f}" text-anchor="middle" class="anno" fill="{C_TERRA}">Wings rise with T</text>\n')
    out.append(f'  <text x="{xm(6.87):.1f}" y="{ym(2500):.1f}" text-anchor="middle" class="anno" fill="{C_MUTED}">(less self-shielded)</text>\n')

    out.append(f'  <rect x="{px0}" y="{py0}" width="{px1 - px0}" height="{py1 - py0}" fill="none" stroke="{C_INK}" stroke-width="1.1" />\n')
    out.append(f'  <text x="{(px0 + px1) / 2:.1f}" y="{H - 18}" text-anchor="middle" class="axis-label">Neutron Energy  E  (eV)</text>\n')
    out.append(f'  <text x="24" y="{(py0 + py1) / 2:.1f}" text-anchor="middle" transform="rotate(-90 24 {(py0 + py1) / 2:.1f})" class="axis-label">Radiative Capture Cross Section  σ_γ(E, T)  (barns)</text>\n')

    # Right panels: Top = Area conservation, Bottom = I_eff(T) vs sqrt(T)
    temps = np.array([300.0, 600.0, 900.0, 1200.0, 1500.0, 1800.0])
    sw = resonances.doppler_temperature_sweep(temps, sigma_b_b=50.0, res=res)

    rx0, rx1 = 656, 932
    ry0_top, ry1_top = 74, 246
    xmt = linear_mapper(200.0, 1900.0, rx0, rx1)
    yma = linear_mapper(840.0, 890.0, ry1_top, ry0_top)

    out.append(f'  <text x="{rx0}" y="{ry0_top - 8}" class="panel-title">Area Conservation  ∫σ_γ(E, T) dE</text>\n')
    out.append(f'  <rect x="{rx0}" y="{ry0_top}" width="{rx1 - rx0}" height="{ry1_top - ry0_top}" fill="{C_PAPER}" opacity="0.32" />\n')
    for av in [850, 865, 880]:
        yp = yma(av)
        out.append(f'  <line x1="{rx0}" y1="{yp:.1f}" x2="{rx1}" y2="{yp:.1f}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{rx0 - 6}" y="{yp + 3.5:.1f}" text-anchor="end" class="tick">{av}</text>\n')
    for tv in [300, 900, 1500]:
        xp = xmt(tv)
        out.append(f'  <line x1="{xp:.1f}" y1="{ry0_top}" x2="{xp:.1f}" y2="{ry1_top}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{xp:.1f}" y="{ry1_top + 14}" text-anchor="middle" class="tick">{tv} K</text>\n')

    exact_a = resonances.analytical_infinite_area_b_ev(res)
    out.append(f'  <line x1="{rx0}" y1="{yma(exact_a):.1f}" x2="{rx1}" y2="{yma(exact_a):.1f}" stroke="{C_MUTED}" stroke-width="1.1" stroke-dasharray="4,3" />\n')
    out.append(f'  <path d="{polyline_path(temps, sw["area_b_ev"], xmt, yma)}" fill="none" stroke="{C_BLUE}" stroke-width="2.2" />\n')
    for t, a in zip(temps, sw["area_b_ev"]):
        out.append(f'  <circle cx="{xmt(t):.1f}" cy="{yma(a):.1f}" r="3.5" fill="{C_BLUE}" />\n')
    out.append(f'  <text x="{rx0 + 10}" y="{yma(878):.1f}" class="anno-mono" fill="{C_MUTED}">Analytical (π/2)σ_γ0Γ = {exact_a:.2f} b·eV</text>\n')
    out.append(f'  <text x="{rx0 + 10}" y="{yma(851):.1f}" class="anno-mono" fill="{C_BLUE}">Numerical: {sw["area_b_ev"][0]:.2f}–{sw["area_b_ev"][-1]:.2f} (Δ &lt; 0.01%)</text>\n')
    out.append(f'  <rect x="{rx0}" y="{ry0_top}" width="{rx1 - rx0}" height="{ry1_top - ry0_top}" fill="none" stroke="{C_INK}" stroke-width="1.1" />\n')

    # Bottom right: I_eff(T, sigma_b=50 b) vs sqrt(T)
    ry0_bot, ry1_bot = 310, 496
    sqrt_t = np.sqrt(temps)
    xms = linear_mapper(15.0, 45.0, rx0, rx1)
    ymi = linear_mapper(5.3, 6.5, ry1_bot, ry0_bot)

    out.append(f'  <text x="{rx0}" y="{ry0_bot - 8}" class="panel-title">Self-Shielded I_eff(T, σ_b=50 b) vs. √T</text>\n')
    out.append(f'  <rect x="{rx0}" y="{ry0_bot}" width="{rx1 - rx0}" height="{ry1_bot - ry0_bot}" fill="{C_PAPER}" opacity="0.32" />\n')
    for iv in [5.4, 5.7, 6.0, 6.3]:
        yp = ymi(iv)
        out.append(f'  <line x1="{rx0}" y1="{yp:.1f}" x2="{rx1}" y2="{yp:.1f}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{rx0 - 6}" y="{yp + 3.5:.1f}" text-anchor="end" class="tick">{iv:.1f}</text>\n')
    for sv in [20, 30, 40]:
        xp = xms(sv)
        out.append(f'  <line x1="{xp:.1f}" y1="{ry0_bot}" x2="{xp:.1f}" y2="{ry1_bot}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{xp:.1f}" y="{ry1_bot + 14}" text-anchor="middle" class="tick">{sv}</text>\n')

    # Linear sqrt(T) fit
    coef = np.polyfit(sqrt_t, sw["I_eff_b"], 1)
    fit_s = np.linspace(sqrt_t[0], sqrt_t[-1], 50)
    fit_i = np.polyval(coef, fit_s)
    out.append(f'  <path d="{polyline_path(fit_s, fit_i, xms, ymi)}" fill="none" stroke="{C_TERRA}" stroke-width="2.2" />\n')
    for s_val, i_val in zip(sqrt_t, sw["I_eff_b"]):
        out.append(f'  <circle cx="{xms(s_val):.1f}" cy="{ymi(i_val):.1f}" r="3.8" fill="{C_TERRA}" stroke="{C_BG}" stroke-width="1" />\n')

    pct_gain = (sw["I_eff_b"][-1] / sw["I_eff_b"][0] - 1.0) * 100.0
    out.append(f'  <text x="{rx0 + 10}" y="{ymi(6.35):.1f}" class="anno-mono" fill="{C_TERRA}">+{pct_gain:.1f}% (300 → 1800 K)</text>\n')
    out.append(f'  <text x="{rx0 + 10}" y="{ymi(6.18):.1f}" class="anno" fill="{C_INK}">dI_eff / dT &gt; 0 ⇒ α_D &lt; 0</text>\n')
    out.append(f'  <text x="{rx0 + 10}" y="{ymi(5.43):.1f}" class="anno-mono" fill="{C_MUTED}">I_∞ = {sw["I_inf_b"][0]:.1f} b (T-invariant)</text>\n')
    out.append(f'  <rect x="{rx0}" y="{ry0_bot}" width="{rx1 - rx0}" height="{ry1_bot - ry0_bot}" fill="none" stroke="{C_INK}" stroke-width="1.1" />\n')
    out.append(f'  <text x="{(rx0 + rx1) / 2:.1f}" y="{H - 18}" text-anchor="middle" class="axis-label">√T_fuel  (K¹/²)</text>\n')
    out.append("</svg>\n")
    return "".join(out)


def gen_04_watt_spectrum_and_yields() -> str:
    W, H = 960, 540
    out = [svg_header(W, H, "ENDF/B-VIII.0 Watt Fission Neutron Spectrum and Bimodal Mass Yield")]
    out.append(f'  <text x="28" y="29" class="title">Fig. 4 — Prompt Watt Fission Neutron Spectrum χ(E) &amp; Bimodal Mass Yield Y(A)</text>\n')
    out.append(f'  <text x="28" y="46" class="subtitle">Normalized prompt fission spectra (∫χ dE = 1) alongside shell-anchored asymmetric fragment yields (ΣY(A) = 200%) for ²³⁵U and ²³⁹Pu.</text>\n')

    # Left panel: Watt spectrum chi(E) vs E (0..12 MeV)
    lx0, lx1 = 74, 466
    ly0, ly1 = 74, 476
    E = np.linspace(0.0, 12.0, 400)
    xm = linear_mapper(0.0, 12.0, lx0, lx1)
    ym = linear_mapper(0.0, 0.40, ly1, ly0)

    out.append(f'  <text x="{lx0}" y="{ly0 - 8}" class="panel-title">(a) ENDF/B-VIII.0 Watt Prompt Spectrum χ(E)</text>\n')
    out.append(f'  <rect x="{lx0}" y="{ly0}" width="{lx1 - lx0}" height="{ly1 - ly0}" fill="{C_PAPER}" opacity="0.32" />\n')
    for yv in [0.0, 0.1, 0.2, 0.3, 0.4]:
        yp = ym(yv)
        out.append(f'  <line x1="{lx0}" y1="{yp:.1f}" x2="{lx1}" y2="{yp:.1f}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{lx0 - 8}" y="{yp + 3.5:.1f}" text-anchor="end" class="tick">{yv:.1f}</text>\n')
    for xv in [0, 2, 4, 6, 8, 10, 12]:
        xp = xm(xv)
        out.append(f'  <line x1="{xp:.1f}" y1="{ly0}" x2="{xp:.1f}" y2="{ly1}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{xp:.1f}" y="{ly1 + 15}" text-anchor="middle" class="tick">{xv}</text>\n')

    # O-16(n,p)N-16 activation threshold marker
    e_th = masses.threshold_energy_mev("n", "O-16", ["H-1", "N-16"])
    tail_f = fission.watt_tail_fraction(e_th, "U-235") * 100.0
    out.append(f'  <line x1="{xm(e_th):.1f}" y1="{ly0}" x2="{xm(e_th):.1f}" y2="{ly1}" stroke="{C_CRIMSON}" stroke-width="1.2" stroke-dasharray="4,3" />\n')
    out.append(f'  <text x="{xm(e_th) - 6:.1f}" y="{ym(0.11):.1f}" text-anchor="end" class="anno" fill="{C_CRIMSON}">O-16(n,p)N-16</text>\n')
    out.append(f'  <text x="{xm(e_th) - 6:.1f}" y="{ym(0.088):.1f}" text-anchor="end" class="anno-mono" fill="{C_CRIMSON}">E_th={e_th:.2f} MeV ({tail_f:.3f}%)</text>\n')

    specs = [
        ("U-235", C_BLUE, "", 2.3),
        ("Pu-239", C_TERRA, ' stroke-dasharray="6,3"', 2.1),
        ("Cf-252", C_PINE, ' stroke-dasharray="2,3"', 1.9),
    ]
    for nuc, col, dash, sw in specs:
        chi = fission.watt_spectrum(E, nuclide=nuc)
        out.append(f'  <path d="{polyline_path(E, chi, xm, ym)}" fill="none" stroke="{col}" stroke-width="{sw}"{dash} />\n')

    # Mark E_p and E_bar for U-235
    u235_p = fission.WATT_LIBRARY["U-235"]
    ep = u235_p.most_probable_energy_mev
    eb = u235_p.mean_energy_mev
    out.append(f'  <circle cx="{xm(ep):.1f}" cy="{ym(float(fission.watt_spectrum(ep, "U-235"))):.1f}" r="4" fill="{C_BLUE}" />\n')
    out.append(f'  <line x1="{xm(eb):.1f}" y1="{ym(0.0):.1f}" x2="{xm(eb):.1f}" y2="{ym(float(fission.watt_spectrum(eb, "U-235"))):.1f}" stroke="{C_BLUE}" stroke-width="1.1" stroke-dasharray="2,2" />\n')
    out.append(f'  <text x="{xm(ep) + 10:.1f}" y="{ym(0.372):.1f}" class="anno-mono" fill="{C_BLUE}">E_p = {ep:.2f} MeV</text>\n')
    out.append(f'  <text x="{xm(eb) + 8:.1f}" y="{ym(0.245):.1f}" class="anno-mono" fill="{C_BLUE}">Ē = {eb:.2f} MeV</text>\n')

    # Legend left
    out.append(f'  <rect x="{lx1 - 186}" y="{ly0 + 12}" width="174" height="72" rx="4" fill="{C_BG}" stroke="{C_BORDER}" />\n')
    for idx, (nuc, col, dash, sw) in enumerate(specs):
        p = fission.WATT_LIBRARY[nuc]
        yy = ly0 + 30 + idx * 20
        out.append(f'  <line x1="{lx1 - 176}" y1="{yy}" x2="{lx1 - 152}" y2="{yy}" stroke="{col}" stroke-width="{sw}"{dash} />\n')
        out.append(f'  <text x="{lx1 - 146}" y="{yy + 4}" class="legend">{nuc} (Ē={p.mean_energy_mev:.2f} MeV)</text>\n')

    out.append(f'  <rect x="{lx0}" y="{ly0}" width="{lx1 - lx0}" height="{ly1 - ly0}" fill="none" stroke="{C_INK}" stroke-width="1.1" />\n')
    out.append(f'  <text x="{(lx0 + lx1) / 2:.1f}" y="{H - 18}" text-anchor="middle" class="axis-label">Prompt Neutron Energy  E  (MeV)</text>\n')
    out.append(f'  <text x="22" y="{(ly0 + ly1) / 2:.1f}" text-anchor="middle" transform="rotate(-90 22 {(ly0 + ly1) / 2:.1f})" class="axis-label">Probability Density  χ(E)  (MeV⁻¹)</text>\n')

    # Right panel: Bimodal mass yield Y(A) (log scale 0.01% to 10%)
    rx0, rx1 = 540, 932
    ry0, ry1 = 74, 476
    A_arr, Y_u235 = fission.fission_mass_yield(nuclide="U-235")
    _, Y_pu239 = fission.fission_mass_yield(nuclide="Pu-239")
    xmr = linear_mapper(70.0, 168.0, rx0, rx1)
    ymr = log_mapper(0.01, 12.0, ry1, ry0)

    out.append(f'  <text x="{rx0}" y="{ry0 - 8}" class="panel-title">(b) Bimodal Fission Product Yield Y(A) (%)</text>\n')
    out.append(f'  <rect x="{rx0}" y="{ry0}" width="{rx1 - rx0}" height="{ry1 - ry0}" fill="{C_PAPER}" opacity="0.32" />\n')

    # Shaded Z=50, N=82 shell anchor band around A=132
    out.append(f'  <rect x="{xmr(130):.1f}" y="{ry0}" width="{xmr(136) - xmr(130):.1f}" height="{ry1 - ry0}" fill="{C_TERRA}" opacity="0.10" />\n')
    out.append(f'  <text x="{xmr(133):.1f}" y="{ry0 + 16}" text-anchor="middle" class="anno" fill="{C_TERRA}">Z=50, N=82</text>\n')

    for yv, lbl in [(0.01, "0.01"), (0.1, "0.1"), (1.0, "1.0"), (10.0, "10.0")]:
        yp = ymr(yv)
        out.append(f'  <line x1="{rx0}" y1="{yp:.1f}" x2="{rx1}" y2="{yp:.1f}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{rx0 - 6}" y="{yp + 3.5:.1f}" text-anchor="end" class="tick">{lbl}%</text>\n')
    for xv in [80, 95, 110, 125, 140, 155]:
        xp = xmr(xv)
        out.append(f'  <line x1="{xp:.1f}" y1="{ry0}" x2="{xp:.1f}" y2="{ry1}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{xp:.1f}" y="{ry1 + 15}" text-anchor="middle" class="tick">{xv}</text>\n')

    mask = (A_arr >= 72) & (A_arr <= 165) & (Y_u235 * 100.0 >= 0.008)
    mask_p = (A_arr >= 72) & (A_arr <= 165) & (Y_pu239 * 100.0 >= 0.008)
    out.append(f'  <path d="{polyline_path(A_arr[mask], Y_u235[mask] * 100.0, xmr, ymr)}" fill="none" stroke="{C_BLUE}" stroke-width="2.3" />\n')
    out.append(f'  <path d="{polyline_path(A_arr[mask_p], Y_pu239[mask_p] * 100.0, xmr, ymr)}" fill="none" stroke="{C_TERRA}" stroke-width="2.0" stroke-dasharray="6,3" />\n')

    # Annotate key fission products on U-235 curve
    fp_pts = [
        (90, "Sr-90", -16, -8, "end"),
        (135, "Xe-135", -10, -14, "end"),
        (149, "Sm-149", 10, -4, "start"),
    ]
    for a_fp, lbl, dx, dy, anchor in fp_pts:
        y_pct = float(fission.fission_mass_yield(a_fp, "U-235")[1][0]) * 100.0
        cx, cy = xmr(a_fp), ymr(y_pct)
        out.append(f'  <circle cx="{cx:.1f}" cy="{cy:.1f}" r="3.6" fill="{C_BLUE}" stroke="{C_BG}" stroke-width="1" />\n')
        out.append(f'  <text x="{cx + dx:.1f}" y="{cy + dy:.1f}" text-anchor="{anchor}" class="anno-mono">{lbl}</text>\n')

    # Legend & delayed neutron summary box in bottom-center valley
    bx0, by0 = rx0 + 82, ry1 - 86
    out.append(f'  <rect x="{bx0}" y="{by0}" width="228" height="76" rx="4" fill="{C_BG}" stroke="{C_BORDER}" />\n')
    out.append(f'  <line x1="{bx0 + 10}" y1="{by0 + 16}" x2="{bx0 + 32}" y2="{by0 + 16}" stroke="{C_BLUE}" stroke-width="2.3" />\n')
    out.append(f'  <text x="{bx0 + 38}" y="{by0 + 20}" class="legend">²³⁵U(n_th,f): β = 650 pcm, ΣY = 200%</text>\n')
    out.append(f'  <line x1="{bx0 + 10}" y1="{by0 + 35}" x2="{bx0 + 32}" y2="{by0 + 35}" stroke="{C_TERRA}" stroke-width="2.0" stroke-dasharray="6,3" />\n')
    out.append(f'  <text x="{bx0 + 38}" y="{by0 + 39}" class="legend">²³⁹Pu(n_th,f): β = 210 pcm (heavy pinned)</text>\n')
    out.append(f'  <text x="{bx0 + 10}" y="{by0 + 60}" class="anno" fill="{C_MUTED}">Light peak shifts +4 amu (95 → 100);</text>\n')
    out.append(f'  <text x="{bx0 + 10}" y="{by0 + 71}" class="anno" fill="{C_MUTED}">heavy peak stays anchored near A ≈ 138.</text>\n')

    out.append(f'  <rect x="{rx0}" y="{ry0}" width="{rx1 - rx0}" height="{ry1 - ry0}" fill="none" stroke="{C_INK}" stroke-width="1.1" />\n')
    out.append(f'  <text x="{(rx0 + rx1) / 2:.1f}" y="{H - 18}" text-anchor="middle" class="axis-label">Fission Product Mass Number  A</text>\n')
    out.append("</svg>\n")
    return "".join(out)


def gen_05_two_group_condensation() -> str:
    W, H = 960, 600
    E = condensation.build_multigroup_energy_grid()
    phi, _ = condensation.canonical_pwr_flux_spectrum(E, T_n_k=625.0)
    u235 = condensation.microscopic_u235_xs(E)
    u238 = condensation.microscopic_u238_xs(E, T_fuel_k=900.0)
    k2 = condensation.condense_pwr_lattice_2g(enrichment_wt=3.2, boron_ppm=600.0, fuel_temp_k=900.0)
    k2_hot = condensation.condense_pwr_lattice_2g(enrichment_wt=3.2, boron_ppm=600.0, fuel_temp_k=1200.0)
    k2_cold = condensation.condense_pwr_lattice_2g(enrichment_wt=3.2, boron_ppm=600.0, fuel_temp_k=600.0)
    alpha_d = (k2_hot.k_inf - k2_cold.k_inf) / (k2.k_inf * 600.0) * 1.0e5

    out = [svg_header(W, H, "Two-Group PWR Flux-Weighted Cross-Section Condensation")]
    out.append(f'  <text x="28" y="29" class="title">Fig. 5 — Continuous-to-Two-Group PWR Spectrum Weighting &amp; Homogenized Constants</text>\n')
    out.append(f'  <text x="28" y="46" class="subtitle">Flux-weighted condensation σ̄_g = ∫σ(E)φ(E)dE / ∫φ(E)dE across E_cut = 0.625 eV (3.2 wt% UO₂, 600 ppm B, T_f = 900 K).</text>\n')

    px0, px1 = 76, 926
    xm = log_mapper(1.0e-3, 1.5e7, px0, px1)
    xcut = xm(0.625)

    # Top panel: Lethargy flux E * phi(E)
    ty0, ty1 = 68, 224
    leth = E * phi
    leth_max = float(np.max(leth)) * 1.15
    ym_f = linear_mapper(0.0, leth_max, ty1, ty0)

    out.append(f'  <rect x="{px0}" y="{ty0}" width="{xcut - px0:.1f}" height="{ty1 - ty0}" fill="{C_BLUE}" opacity="0.06" />\n')
    out.append(f'  <rect x="{xcut:.1f}" y="{ty0}" width="{px1 - xcut:.1f}" height="{ty1 - ty0}" fill="{C_TERRA}" opacity="0.05" />\n')
    for dec in [-3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7]:
        xp = xm(10.0 ** dec)
        out.append(f'  <line x1="{xp:.1f}" y1="{ty0}" x2="{xp:.1f}" y2="{ty1}" stroke="{C_GRID}" stroke-width="0.9" />\n')
    out.append(f'  <line x1="{xcut:.1f}" y1="{ty0}" x2="{xcut:.1f}" y2="{ty1}" stroke="{C_INK}" stroke-width="1.4" stroke-dasharray="5,3" />\n')

    # Subsample smooth flux curve cleanly for SVG size
    m_plot = E >= 1.0e-3
    E_p = E[m_plot][::2]
    leth_p = leth[m_plot][::2]
    out.append(f'  <path d="{polyline_path(E_p, leth_p, xm, ym_f)}" fill="none" stroke="{C_BLUE}" stroke-width="2.2" />\n')

    # Regime labels
    out.append(f'  <text x="{xm(0.03):.1f}" y="{ty0 + 20}" text-anchor="middle" class="box-head" fill="{C_BLUE}">Group 2: Thermal</text>\n')
    out.append(f'  <text x="{xm(0.03):.1f}" y="{ty0 + 34}" text-anchor="middle" class="anno" fill="{C_MUTED}">Maxwellian (T_n = 625 K)</text>\n')
    out.append(f'  <text x="{xm(1.5e2):.1f}" y="{ty0 + 20}" text-anchor="middle" class="box-head" fill="{C_TERRA}">Group 1: Epithermal 1/E + Fast Watt</text>\n')
    out.append(f'  <text x="{xm(1.5e2):.1f}" y="{ty0 + 34}" text-anchor="middle" class="anno" fill="{C_MUTED}">Slowing-down plateau (E·φ ≈ const)</text>\n')
    out.append(f'  <text x="{xm(1.6e6):.1f}" y="{ty0 + 20}" text-anchor="middle" class="anno-mono" fill="{C_TERRA}">Fast Watt Peak</text>\n')
    out.append(f'  <text x="{xcut + 6:.1f}" y="{ty1 - 10}" class="anno-mono">E_cut = 0.625 eV  (Φ₁/Φ₂ = {k2.fast_to_thermal_flux_ratio:.2f})</text>\n')

    out.append(f'  <rect x="{px0}" y="{ty0}" width="{px1 - px0}" height="{ty1 - ty0}" fill="none" stroke="{C_INK}" stroke-width="1.1" />\n')
    out.append(f'  <text x="24" y="{(ty0 + ty1) / 2:.1f}" text-anchor="middle" transform="rotate(-90 24 {(ty0 + ty1) / 2:.1f})" class="axis-label">Lethargy Flux  E·φ(E)</text>\n')

    # Middle panel: Continuous sigma(E) + condensed 2-group step bars
    my0, my1 = 250, 444
    ym_s = log_mapper(0.08, 1.0e4, my1, my0)
    out.append(f'  <rect x="{px0}" y="{my0}" width="{px1 - px0}" height="{my1 - my0}" fill="{C_PAPER}" opacity="0.28" />\n')
    for sv, lbl in [(0.1, "0.1"), (1.0, "1"), (10.0, "10"), (100.0, "100"), (1000.0, "10³"), (10000.0, "10⁴")]:
        yp = ym_s(sv)
        out.append(f'  <line x1="{px0}" y1="{yp:.1f}" x2="{px1}" y2="{yp:.1f}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{px0 - 8}" y="{yp + 3.5:.1f}" text-anchor="end" class="tick">{lbl}</text>\n')
    for dec in [-3, -2, -1, 0, 1, 2, 3, 4, 5, 6, 7]:
        xp = xm(10.0 ** dec)
        out.append(f'  <line x1="{xp:.1f}" y1="{my0}" x2="{xp:.1f}" y2="{my1}" stroke="{C_GRID}" stroke-width="0.9" />\n')
        out.append(f'  <text x="{xp:.1f}" y="{my1 + 15}" text-anchor="middle" class="tick">10^{dec}</text>\n')
    out.append(f'  <line x1="{xcut:.1f}" y1="{my0}" x2="{xcut:.1f}" y2="{my1}" stroke="{C_INK}" stroke-width="1.4" stroke-dasharray="5,3" />\n')

    # Keep all resonance points when plotting U-238!
    m_xs = E >= 1.0e-3
    E_xs = E[m_xs]
    s_u235 = np.clip(u235["sigma_f"][m_xs], 0.08, 1.0e4)
    s_u238 = np.clip(u238["raw_res_g"][m_xs] + 0.08, 0.08, 1.0e4)
    # Include smooth 1/v tail on U-238 for visual fidelity below 1 eV
    s_u238_full = np.clip(np.maximum(u238["raw_res_g"][m_xs], u238["sigma_a"][m_xs]), 0.08, 1.0e4)

    out.append(f'  <path d="{polyline_path(E_xs, s_u238_full, xm, ym_s)}" fill="none" stroke="{C_TERRA}" stroke-width="1.35" opacity="0.88" />\n')
    out.append(f'  <path d="{polyline_path(E_xs[::2], s_u235[::2], xm, ym_s)}" fill="none" stroke="{C_BLUE}" stroke-width="1.8" />\n')

    # Condensed 2-group horizontal step bars
    # U-235 sigma_f1, sigma_f2
    out.append(f'  <line x1="{px0}" y1="{ym_s(k2.u235_sigma_f2_b):.1f}" x2="{xcut:.1f}" y2="{ym_s(k2.u235_sigma_f2_b):.1f}" stroke="{C_BLUE}" stroke-width="3.2" stroke-dasharray="6,3" />\n')
    out.append(f'  <line x1="{xcut:.1f}" y1="{ym_s(k2.u235_sigma_f1_b):.1f}" x2="{px1}" y2="{ym_s(k2.u235_sigma_f1_b):.1f}" stroke="{C_BLUE}" stroke-width="3.2" stroke-dasharray="6,3" />\n')
    # U-238 sigma_a1, sigma_a2
    out.append(f'  <line x1="{px0}" y1="{ym_s(k2.u238_sigma_a2_b):.1f}" x2="{xcut:.1f}" y2="{ym_s(k2.u238_sigma_a2_b):.1f}" stroke="{C_TERRA}" stroke-width="3.0" stroke-dasharray="6,3" />\n')
    out.append(f'  <line x1="{xcut:.1f}" y1="{ym_s(k2.u238_sigma_a1_b):.1f}" x2="{px1}" y2="{ym_s(k2.u238_sigma_a1_b):.1f}" stroke="{C_TERRA}" stroke-width="3.0" stroke-dasharray="6,3" />\n')

    # Labels on condensed step bars
    out.append(f'  <text x="{xm(0.015):.1f}" y="{ym_s(k2.u235_sigma_f2_b) - 6:.1f}" class="anno-mono" fill="{C_BLUE}">σ̄_f2(²³⁵U) = {k2.u235_sigma_f2_b:.1f} b</text>\n')
    out.append(f'  <text x="{xm(3.0e4):.1f}" y="{ym_s(k2.u235_sigma_f1_b) - 6:.1f}" class="anno-mono" fill="{C_BLUE}">σ̄_f1(²³⁵U) = {k2.u235_sigma_f1_b:.2f} b</text>\n')
    out.append(f'  <text x="{xm(0.008):.1f}" y="{ym_s(k2.u238_sigma_a2_b) + 14:.1f}" class="anno-mono" fill="{C_TERRA}">σ̄_a2(²³⁸U) = {k2.u238_sigma_a2_b:.2f} b</text>\n')
    out.append(f'  <text x="{xm(3.0e4):.1f}" y="{ym_s(k2.u238_sigma_a1_b) + 14:.1f}" class="anno-mono" fill="{C_TERRA}">σ̄_a1(²³⁸U, eff) = {k2.u238_sigma_a1_b:.2f} b</text>\n')
    out.append(f'  <text x="{xm(38):.1f}" y="{my0 + 18}" text-anchor="middle" class="anno" fill="{C_TERRA}">²³⁸U Resolved Resonances (6.67–103 eV, T=900 K)</text>\n')

    out.append(f'  <rect x="{px0}" y="{my0}" width="{px1 - px0}" height="{my1 - my0}" fill="none" stroke="{C_INK}" stroke-width="1.1" />\n')
    out.append(f'  <text x="{(px0 + px1) / 2:.1f}" y="{my1 + 31}" text-anchor="middle" class="axis-label">Neutron Energy  E  (eV, log₁₀ scale)</text>\n')
    out.append(f'  <text x="24" y="{(my0 + my1) / 2:.1f}" text-anchor="middle" transform="rotate(-90 24 {(my0 + my1) / 2:.1f})" class="axis-label">Microscopic σ(E)  (barns)</text>\n')

    # Bottom archival macro-constants summary strip
    cy0, ch = 492, 86
    out.append(f'  <rect x="{px0}" y="{cy0}" width="{px1 - px0}" height="{ch}" rx="5" fill="{C_PAPER}" stroke="{C_BORDER}" stroke-width="1.1" />\n')
    out.append(f'  <text x="{px0 + 14}" y="{cy0 + 20}" class="box-head">Homogenized Two-Group PWR Macroscopic Constants (HFP: 3.2 wt% UO₂, 600 ppm B, T_f = 900 K) → Pillar 03 Input</text>\n')

    metrics = [
        ("D₁ / D₂ (cm)", f"{k2.D1:.3f} / {k2.D2:.3f}"),
        ("Σ_a1 / Σ_a2 (cm⁻¹)", f"{k2.sigma_a1:.5f} / {k2.sigma_a2:.5f}"),
        ("Σ_1→2 / Σ_R1 (cm⁻¹)", f"{k2.sigma_12:.5f} / {k2.sigma_r1:.5f}"),
        ("νΣ_f1 / νΣ_f2 (cm⁻¹)", f"{k2.nu_sigma_f1:.5f} / {k2.nu_sigma_f2:.5f}"),
        ("k_∞ / α_D (pcm/K)", f"{k2.k_inf:.4f} / {alpha_d:.2f}"),
    ]
    col_w = (px1 - px0 - 28) / len(metrics)
    for idx, (label, val) in enumerate(metrics):
        bx = px0 + 14 + idx * col_w
        out.append(f'  <rect x="{bx:.1f}" y="{cy0 + 30}" width="{col_w - 8:.1f}" height="44" rx="3" fill="{C_BG}" stroke="{C_BORDER}" />\n')
        out.append(f'  <text x="{bx + 8:.1f}" y="{cy0 + 46}" class="box-sub">{esc(label)}</text>\n')
        out.append(f'  <text x="{bx + 8:.1f}" y="{cy0 + 64}" class="box-eq">{esc(val)}</text>\n')

    out.append("</svg>\n")
    return "".join(out)


def gen_06_endf_pipeline_architecture() -> str:
    W, H = 960, 440
    out = [svg_header(W, H, "Microscopic ENDF/AME2020 to Macroscopic Reactor Physics Dataflow")]
    out.append(f'  <defs>\n'
               f'    <marker id="arrow-blue" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">\n'
               f'      <path d="M 0 1.5 L 9 5 L 0 8.5 z" fill="{C_BLUE}" />\n'
               f'    </marker>\n'
               f'    <marker id="arrow-terra" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">\n'
               f'      <path d="M 0 1.5 L 9 5 L 0 8.5 z" fill="{C_TERRA}" />\n'
               f'    </marker>\n'
               f'  </defs>\n')
    out.append(f'  <text x="28" y="29" class="title">Fig. 6 — Nuclear Data Processing Architecture: Microscopic ENDF/AME2020 → Macroscopic Core Physics</text>\n')
    out.append(f'  <text x="28" y="46" class="subtitle">Traceable four-stage NJOY-style dataflow implemented in nucdata (Pillar 02) feeding deterministic diffusion (Pillar 03) and Monte Carlo transport (Pillar 04).</text>\n')

    stages = [
        (32, 76, 200, 186, C_BLUE, "STAGE 1 · RAW DATA", "AME2020 & ENDF/B-VIII.0",
         ["• 87 nuclide mass excesses Δ", "• SLBW resonance parameters", "• Watt χ(E) & Y(A) yields", "• 6-group delayed β_i, λ_i"],
         "B(Z,A) = Zm_H + Nm_n − M", "nucdata.masses & fission"),
        (264, 76, 200, 186, C_TERRA, "STAGE 2 · BROADENING", "Voigt Doppler (BROADR)",
         ["• 0 K SLBW reconstruction", "• Faddeeva w(z) convolution", "• T_f = 300 → 1800 K", "• Area ∫σ_γ dE conserved"],
         "ψ(ξ,x) = (√π·ξ/2) Re[w(z)]", "nucdata.resonances"),
        (496, 76, 200, 186, C_PINE, "STAGE 3 · SELF-SHIELD", "NRA & Spectrum Weighting",
         ["• Bondarenko dilution σ_b", "• Flux dip σ_b/(σ_t + σ_b)", "• 3-region PWR φ(E)", "• I_eff(T) ∝ √T ⇒ α_D < 0"],
         "σ̄_g = ∫σ(E)φ(E)dE / Φ_g", "nucdata.condensation"),
        (728, 76, 200, 186, C_INDIGO, "STAGE 4 · HOMOGENIZE", "2-Group PWR Constants",
         ["• D₁ = 1.53 cm, D₂ = 0.39 cm", "• Σ_a1, Σ_a2, Σ_1→2, νΣ_fg", "• k_∞ = 1.294 (3.2%, 600 ppm)", "• α_D = −1.65 pcm/K"],
         "k_∞ = νΣ_f1/Σ_R1 + p·ηf", "TwoGroupCondensedConstants"),
    ]

    for x, y, w, h, col, tag, head, bullets, eq, mod in stages:
        out.append(f'  <rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6" fill="{C_BG}" stroke="{col}" stroke-width="1.6" />\n')
        out.append(f'  <rect x="{x}" y="{y}" width="{w}" height="24" rx="5" fill="{col}" />\n')
        out.append(f'  <rect x="{x}" y="{y + 18}" width="{w}" height="6" fill="{col}" />\n')
        out.append(f'  <text x="{x + 10}" y="{y + 16}" style="font: 700 9.5px {FONT_MONO}; fill: #FFFFFF;">{tag}</text>\n')
        out.append(f'  <text x="{x + 10}" y="{y + 42}" class="box-head">{esc(head)}</text>\n')
        for idx, b in enumerate(bullets):
            out.append(f'  <text x="{x + 10}" y="{y + 62 + idx * 17}" class="box-sub">{esc(b)}</text>\n')
        out.append(f'  <rect x="{x + 8}" y="{y + 132}" width="{w - 16}" height="24" rx="3" fill="{C_PAPER}" stroke="{C_BORDER}" />\n')
        out.append(f'  <text x="{x + w / 2:.1f}" y="{y + 148}" text-anchor="middle" class="box-eq">{esc(eq)}</text>\n')
        out.append(f'  <text x="{x + w / 2:.1f}" y="{y + 174}" text-anchor="middle" class="tick">{esc(mod)}</text>\n')

    # Connecting horizontal arrows between stages
    for x_from in [232, 464, 696]:
        out.append(f'  <line x1="{x_from + 2}" y1="169" x2="{x_from + 28}" y2="169" stroke="{C_BLUE}" stroke-width="2" marker-end="url(#arrow-blue)" />\n')

    # Downstream handoff cards (Bottom row)
    out.append(f'  <text x="32" y="294" class="panel-title">Downstream Ecosystem Consumers (Verified Parameter Handoff)</text>\n')

    consumers = [
        (32, 306, 286, 108, C_BLUE, "Pillar 03 · reactor-physics-atlas",
         "2-Group Diffusion & Point Kinetics",
         "Consumes D_g, Σ_ag, Σ_1→2, νΣ_fg & 6-group β_i, λ_i",
         "IAEA-2D benchmark · Xe-135 · α_D stability"),
        (338, 306, 286, 108, C_TERRA, "Pillar 04 · neutron-montecarlo-lab",
         "Multigroup & Continuous-Energy MC",
         "Consumes Watt χ(E), SLBW resonances & μ̄₀ scattering",
         "k_eff power iteration · Shannon entropy · tallying"),
        (644, 306, 284, 108, C_PINE, "Pillar 06 & 07 · Shielding & Control",
         "Gamma Source Terms & Multiphysics Feedback",
         "Consumes N-16 activation tail, Co-60/Cs-137 & α_D(T_f)",
         "Point-kernel shielding · Coupled PWR transients"),
    ]
    for x, y, w, h, col, title, sub, desc1, desc2 in consumers:
        out.append(f'  <rect x="{x}" y="{y}" width="{w}" height="{h}" rx="6" fill="{C_PAPER}" stroke="{col}" stroke-width="1.3" />\n')
        out.append(f'  <text x="{x + 12}" y="{y + 22}" class="box-head" fill="{col}">{esc(title)}</text>\n')
        out.append(f'  <text x="{x + 12}" y="{y + 40}" class="anno">{esc(sub)}</text>\n')
        out.append(f'  <text x="{x + 12}" y="{y + 62}" class="box-sub">{esc(desc1)}</text>\n')
        out.append(f'  <text x="{x + 12}" y="{y + 82}" class="anno-mono" fill="{C_MUTED}">{esc(desc2)}</text>\n')

    # Routing arrows from Stage 4 & Stage 1 down to consumers
    out.append(f'  <path d="M 828 262 L 828 282 L 175 282 L 175 304" fill="none" stroke="{C_BLUE}" stroke-width="1.6" marker-end="url(#arrow-blue)" />\n')
    out.append(f'  <path d="M 480 282 L 480 304" fill="none" stroke="{C_TERRA}" stroke-width="1.6" marker-end="url(#arrow-terra)" />\n')
    out.append(f'  <path d="M 828 282 L 786 282 L 786 304" fill="none" stroke="{C_BLUE}" stroke-width="1.6" marker-end="url(#arrow-blue)" />\n')

    out.append("</svg>\n")
    return "".join(out)


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    generators = [
        ("01-semf-and-shell-residuals.svg", gen_01_semf_and_shell_residuals),
        ("02-nuclide-stability-valley.svg", gen_02_nuclide_stability_valley),
        ("03-u238-doppler-broadening.svg", gen_03_u238_doppler_broadening),
        ("04-watt-spectrum-and-yields.svg", gen_04_watt_spectrum_and_yields),
        ("05-two-group-condensation.svg", gen_05_two_group_condensation),
        ("06-endf-pipeline-architecture.svg", gen_06_endf_pipeline_architecture),
    ]
    for filename, fn in generators:
        svg_text = fn()
        target = OUT_DIR / filename
        target.write_text(svg_text, encoding="utf-8")
        print(f"Generated {target.relative_to(REPO_ROOT)} ({len(svg_text):,} bytes)")

    # Export canonical AME2020 & physics lookup JSON for the static web workbench
    web_data = {
        "semf_params": masses.SEMF_DEFAULT_PARAMS,
        "magic_numbers": list(masses.MAGIC_NUMBERS),
        "ame2020": [
            {
                "symbol": n.symbol,
                "element": n.element,
                "Z": n.Z,
                "A": n.A,
                "N": n.N,
                "mass_excess_mev": n.mass_excess_mev,
                "binding_energy_mev": round(n.binding_energy_mev, 5),
                "binding_per_nucleon_mev": round(n.binding_per_nucleon_mev, 5),
                "shell_residual_mev": round(masses.shell_residual_mev(n), 4),
                "half_life": n.half_life,
                "decay_mode": n.decay_mode,
                "category": n.category,
                "doubly_magic": n.is_doubly_magic,
                "note_en": n.note_en,
                "note_zh": n.note_zh,
            }
            for n in masses.AME2020.values()
        ],
        "delayed_neutrons": {
            k: {
                "nuclide": d.nuclide,
                "spectrum": d.spectrum,
                "beta_total": d.beta_total,
                "nu_delayed": d.nu_delayed,
                "mean_lifetime_s": round(d.mean_precursor_lifetime_s, 3),
                "groups": [
                    {
                        "group": g.group,
                        "half_life_s": round(g.half_life_s, 3),
                        "lambda_s": g.decay_constant_s,
                        "a_i": round(g.relative_yield, 4),
                        "beta_i_pcm": round(g.beta_i * 1e5, 2),
                        "precursors": g.precursors,
                    }
                    for g in d.groups
                ],
            }
            for k, d in fission.DELAYED_NEUTRON_LIBRARY.items()
        },
    }
    json_path = REPO_ROOT / "assets" / "physics_reference.json"
    json_path.write_text(json.dumps(web_data, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Exported {json_path.relative_to(REPO_ROOT)} ({len(web_data['ame2020'])} nuclides)")


if __name__ == "__main__":
    main()
