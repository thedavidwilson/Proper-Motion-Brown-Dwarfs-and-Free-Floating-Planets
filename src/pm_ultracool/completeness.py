"""Monte Carlo completeness & selection-function grid C(F129, mu) and effective survey volume."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

import numpy as np
import polars as pl

from pm_ultracool.kinematics import compute_two_epoch_proper_motion

DEFAULT_MAG_GRID = (20.5, 22.0, 23.5, 24.5, 25.5, 26.2)
DEFAULT_PM_GRID = (5.0, 15.0, 40.0, 100.0, 250.0, 450.0)


def astrometric_sigma_mas(mag_f129: float, *, epoch: int) -> float:
    """Empirical centroid uncertainty (mas) vs. AB magnitude for archival (1) & Roman (2)."""
    if epoch == 1:
        # Archival HST/VISTA floor (~8 mas) + faint-end photon noise rising past AB ~ 23.5
        return math.hypot(8.5, 3.5 * 10.0 ** (0.28 * max(mag_f129 - 22.5, 0.0)))
    # Roman WFI 0.11''/pix floor (~4.5 mas) + photon noise rising past AB ~ 25.0
    return math.hypot(4.5, 2.2 * 10.0 ** (0.30 * max(mag_f129 - 24.0, 0.0)))


def render_completeness_heatmap_svg(
    grid_df: pl.DataFrame,
    out_path: Path,
    *,
    title: str = "Two-Epoch Selection Completeness C(F129, mu) [dt = 12 yr]",
) -> Path:
    """Render a publication-grade SVG heatmap of completeness C(F129, mu)."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    mags = sorted(grid_df["mag_f129"].unique().to_list())
    pms = sorted(grid_df["pm_mas_yr"].unique().to_list())

    cell_w, cell_h = 84, 46
    pad_l, pad_r, pad_t, pad_b = 95, 40, 60, 72
    width = pad_l + len(pms) * cell_w + pad_r
    height = pad_t + len(mags) * cell_h + pad_b

    lookup = {
        (float(r["mag_f129"]), float(r["pm_mas_yr"])): float(r["completeness"])
        for r in grid_df.to_dicts()
    }

    def color_for(c: float) -> str:
        # Viridis-inspired clean ramp: slate -> teal -> emerald -> bright gold
        if c >= 0.90:
            return "#16a34a"
        if c >= 0.70:
            return "#65a30d"
        if c >= 0.45:
            return "#ca8a04"
        if c >= 0.20:
            return "#ea580c"
        return "#334155"

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="Segoe UI, Arial, sans-serif">',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="{width / 2:.1f}" y="30" text-anchor="middle" font-size="15" '
        f'font-weight="bold" fill="#111827">{title}</text>',
    ]

    for r_idx, mag in enumerate(mags):
        cy = pad_t + r_idx * cell_h
        lines.append(
            f'<text x="{pad_l - 12}" y="{cy + cell_h / 2 + 4:.1f}" text-anchor="end" '
            f'font-size="12" fill="#374151">{mag:.1f}</text>'
        )
        for c_idx, pm in enumerate(pms):
            cx = pad_l + c_idx * cell_w
            comp = lookup.get((float(mag), float(pm)), 0.0)
            fill = color_for(comp)
            lines.append(
                f'<rect x="{cx}" y="{cy}" width="{cell_w - 2}" height="{cell_h - 2}" '
                f'rx="4" fill="{fill}" stroke="#ffffff" stroke-width="1.5"/>'
            )
            lines.append(
                f'<text x="{cx + cell_w / 2:.1f}" y="{cy + cell_h / 2 + 5:.1f}" '
                f'text-anchor="middle" font-size="12" font-weight="bold" fill="#ffffff">'
                f"{comp * 100:.0f}%</text>"
            )

    for c_idx, pm in enumerate(pms):
        cx = pad_l + c_idx * cell_w + cell_w / 2
        lines.append(
            f'<text x="{cx:.1f}" y="{pad_t + len(mags) * cell_h + 22}" text-anchor="middle" '
            f'font-size="12" fill="#374151">{pm:.0f}</text>'
        )

    lines.append(
        f'<text x="{pad_l + (len(pms) * cell_w) / 2:.1f}" y="{height - 16}" text-anchor="middle" '
        f'font-size="13" fill="#111827">Injected Proper Motion mu (mas/yr)</text>'
    )
    lines.append(
        f'<text x="24" y="{pad_t + (len(mags) * cell_h) / 2:.1f}" text-anchor="middle" '
        f'font-size="13" fill="#111827" transform="rotate(-90 24 {pad_t + (len(mags) * cell_h) / 2:.1f})">'
        f"Roman F129 (AB mag)</text>"
    )
    lines.append("</svg>")
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


def run_completeness_grid(
    *,
    out_dir: Path,
    figures_dir: Path,
    mag_grid: tuple[float, ...] = DEFAULT_MAG_GRID,
    pm_grid: tuple[float, ...] = DEFAULT_PM_GRID,
    dt_yr: float = 12.0,
    max_sep_arcsec: float = 3.5,
    stationary_veto_arcsec: float = 0.12,
    min_snr_pm: float = 5.0,
    detection_limit_mag: float = 26.0,
    n_trials: int = 50,
    seed: int = 20261229,
) -> dict[str, Any]:
    """Compute empirical completeness C(F129, mu) and effective volume per deg^2."""
    rng = np.random.default_rng(seed)
    rows: list[dict[str, Any]] = []

    for mag in mag_grid:
        sig1 = astrometric_sigma_mas(mag, epoch=1)
        sig2 = astrometric_sigma_mas(mag, epoch=2)
        # Logistic detection efficiency rolling off at detection_limit_mag
        p_det = 1.0 / (1.0 + math.exp((mag - detection_limit_mag) / 0.25))

        for pm_true in pm_grid:
            recovered = 0
            for _ in range(n_trials):
                if rng.random() > p_det:
                    continue
                pa = rng.uniform(0.0, 2.0 * math.pi)
                pm_ra_true = pm_true * math.cos(pa)
                pm_dec_true = pm_true * math.sin(pa)

                dra_mas = pm_ra_true * dt_yr + rng.normal(0.0, math.hypot(sig1, sig2))
                ddec_mas = pm_dec_true * dt_yr + rng.normal(0.0, math.hypot(sig1, sig2))
                sep_arcsec = math.hypot(dra_mas, ddec_mas) / 1000.0
                if sep_arcsec < stationary_veto_arcsec or sep_arcsec > max_sep_arcsec:
                    continue

                meas = compute_two_epoch_proper_motion(
                    ra1_deg=53.0,
                    dec1_deg=-27.8,
                    t1_jyear=2026.8 - dt_yr,
                    ra2_deg=53.0 + (dra_mas / 3_600_000.0) / math.cos(math.radians(-27.8)),
                    dec2_deg=-27.8 + (ddec_mas / 3_600_000.0),
                    t2_jyear=2026.8,
                    sigma_ra1_mas=sig1,
                    sigma_dec1_mas=sig1,
                    sigma_ra2_mas=sig2,
                    sigma_dec2_mas=sig2,
                )
                if math.isfinite(meas.snr_pm) and meas.snr_pm >= min_snr_pm:
                    recovered += 1

            comp = recovered / max(n_trials, 1)
            rows.append(
                {
                    "mag_f129": mag,
                    "pm_mas_yr": pm_true,
                    "dt_yr": dt_yr,
                    "sigma_e1_mas": round(sig1, 2),
                    "sigma_e2_mas": round(sig2, 2),
                    "n_trials": n_trials,
                    "n_recovered": recovered,
                    "completeness": round(comp, 4),
                }
            )

    grid_df = pl.DataFrame(rows)

    # Effective survey volume per deg^2 (sr = (pi/180)^2) for fiducial populations
    omega_per_deg2_sr = (math.pi / 180.0) ** 2
    fiducial_populations = [
        {"name": "T8_thin_disk", "abs_mag_j": 16.5, "v_tan_km_s": 35.0},
        {"name": "Y1_ultracold", "abs_mag_j": 20.5, "v_tan_km_s": 35.0},
        {"name": "FFP_8Mjup", "abs_mag_j": 19.5, "v_tan_km_s": 25.0},
        {"name": "Halo_T_subdwarf", "abs_mag_j": 17.0, "v_tan_km_s": 200.0},
    ]
    volume_summary: list[dict[str, Any]] = []
    for pop in fiducial_populations:
        # Distance horizon at F129 = 25.0 where completeness remains high
        d_max_pc = 10.0 ** ((25.0 - pop["abs_mag_j"]) / 5.0 + 1.0)
        mu_at_dmax = (pop["v_tan_km_s"] / (4.74047 * d_max_pc)) * 1000.0
        vol_pc3_per_deg2 = (omega_per_deg2_sr / 3.0) * (d_max_pc**3)
        volume_summary.append(
            {
                "population": pop["name"],
                "abs_mag_j": pop["abs_mag_j"],
                "v_tan_km_s": pop["v_tan_km_s"],
                "d_max_pc_at_25mag": round(d_max_pc, 1),
                "mu_at_dmax_mas_yr": round(mu_at_dmax, 1),
                "volume_pc3_per_deg2": round(vol_pc3_per_deg2, 2),
            }
        )

    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = out_dir / "completeness_grid.csv"
    json_path = out_dir / "completeness_grid.json"
    svg_path = figures_dir / "completeness_heatmap.svg"

    grid_df.write_csv(csv_path)
    render_completeness_heatmap_svg(grid_df, svg_path)

    mid_regime = grid_df.filter(
        (pl.col("mag_f129") <= 24.5) & (pl.col("pm_mas_yr") >= 15.0) & (pl.col("pm_mas_yr") <= 250.0)
    )
    mean_mid_comp = float(mid_regime["completeness"].mean()) if not mid_regime.is_empty() else 0.0

    summary = {
        "dt_yr": dt_yr,
        "n_grid_cells": grid_df.height,
        "n_trials_per_cell": n_trials,
        "mean_completeness_core_regime": round(mean_mid_comp, 4),
        "fiducial_volumes_per_deg2": volume_summary,
        "artifacts": {
            "grid_csv": str(csv_path),
            "grid_json": str(json_path),
            "heatmap_svg": str(svg_path),
        },
    }
    json_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary
