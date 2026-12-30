"""End-to-end proper-motion brown dwarf & free-floating planet pipeline CLI.

Executes all four selection-funnel stages:
1. Field ingestion (synthetic benchmark, local Parquet pair, or live Roman S3 probe).
2. Local WCS frame registration, two-epoch cross-matching, and +/-30'' null controls.
3. Substellar color / reduced-proper-motion (H_J) classification & Gaia DR4 CPM matching.
4. Candidate catalog export (CSV + Zstd Parquet), cutout manifest, summary JSON, and
   publication-grade SVG diagnostic figure (H_J vs. F129 - F158).
"""

from __future__ import annotations

import argparse
import json
import math
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import polars as pl

from pm_ultracool.archive_cache import ArchiveQueryCache, save_parquet_zstd
from pm_ultracool.completeness import run_completeness_grid
from pm_ultracool.crossmatch import (
    crossmatch_two_epoch,
    match_cpm_hosts,
    register_local_wcs_frame,
    run_shifted_epoch_null_control,
)
from pm_ultracool.cutouts import generate_cutout_gallery
from pm_ultracool.ingestion import (
    generate_synthetic_overlap_field,
    list_roman_public_catalogs,
    load_roman_l4_catalog,
    merge_roman_bands,
    query_archival_cone,
    query_gaia_dr4_cone,
)
from pm_ultracool.vetting import (
    build_cutout_request_manifest,
    check_candidate_novelty,
    classify_substellar_candidates,
    vet_candidates_with_router,
)


def render_rpm_diagram_svg(
    movers_df: pl.DataFrame,
    out_path: Path,
    *,
    title: str = "Reduced Proper Motion Diagram (H_J vs. F129 - F158)",
) -> Path:
    """Render a clean vector SVG diagnostic plot of H_J vs. (F129 - F158)."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    width, height = 760, 480
    pad_l, pad_r, pad_t, pad_b = 75, 195, 55, 65
    plot_w = width - pad_l - pad_r
    plot_h = height - pad_t - pad_b

    x_min, x_max = -1.2, 1.0  # F129 - F158
    y_min, y_max = 15.0, 26.5  # H_J (inverted astronomical axis: brighter at top)

    def sx(val: float) -> float:
        return pad_l + (val - x_min) / (x_max - x_min) * plot_w

    def sy(val: float) -> float:
        return pad_t + (val - y_min) / (y_max - y_min) * plot_h

    palette = {
        "T_dwarf_candidate": ("#1f77b4", "T dwarf"),
        "Y_dwarf_candidate": ("#6a3d9a", "Y dwarf"),
        "halo_subdwarf_candidate": ("#d95f02", "Halo subdwarf"),
        "ffp_candidate": ("#e31a1c", "FFP analog"),
        "cpm_ultracool_companion": ("#2ca02c", "CPM companion"),
        "REVIEW": ("#bcbd22", "Review"),
        "REJECT": ("#7f7f7f", "Rejected mover"),
    }

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="Segoe UI, Arial, sans-serif">',
        f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
        f'<text x="{pad_l + plot_w / 2:.1f}" y="30" text-anchor="middle" '
        f'font-size="16" font-weight="bold" fill="#111827">{title}</text>',
        # Shaded substellar methane locus
        f'<rect x="{sx(-1.15):.1f}" y="{sy(18.0):.1f}" '
        f'width="{sx(0.20) - sx(-1.15):.1f}" height="{sy(26.2) - sy(18.0):.1f}" '
        f'fill="#eff6ff" stroke="#93c5fd" stroke-dasharray="5,4" stroke-width="1.2"/>',
        f'<text x="{sx(-1.10):.1f}" y="{sy(18.5):.1f}" font-size="11" fill="#1d4ed8">'
        f"Substellar CH4 / H_J Selection Locus</text>",
        # Axes frame
        f'<rect x="{pad_l}" y="{pad_t}" width="{plot_w}" height="{plot_h}" '
        f'fill="none" stroke="#374151" stroke-width="1.4"/>',
    ]

    # X ticks
    for xv in [-1.0, -0.5, 0.0, 0.5, 1.0]:
        px = sx(xv)
        lines.append(
            f'<line x1="{px:.1f}" y1="{pad_t + plot_h}" x2="{px:.1f}" y2="{pad_t + plot_h + 6}" '
            f'stroke="#374151" stroke-width="1"/>'
        )
        lines.append(
            f'<text x="{px:.1f}" y="{pad_t + plot_h + 22}" text-anchor="middle" '
            f'font-size="12" fill="#374151">{xv:+.1f}</text>'
        )

    # Y ticks
    for yv in [16, 18, 20, 22, 24, 26]:
        py = sy(float(yv))
        lines.append(
            f'<line x1="{pad_l - 6}" y1="{py:.1f}" x2="{pad_l}" y2="{py:.1f}" '
            f'stroke="#374151" stroke-width="1"/>'
        )
        lines.append(
            f'<text x="{pad_l - 12}" y="{py + 4:.1f}" text-anchor="end" '
            f'font-size="12" fill="#374151">{yv}</text>'
        )

    # Axis labels
    lines.append(
        f'<text x="{pad_l + plot_w / 2:.1f}" y="{height - 16}" text-anchor="middle" '
        f'font-size="13" fill="#111827">Roman NIR Color: F129 - F158 (AB mag)</text>'
    )
    lines.append(
        f'<text x="22" y="{pad_t + plot_h / 2:.1f}" text-anchor="middle" '
        f'font-size="13" fill="#111827" transform="rotate(-90 22 {pad_t + plot_h / 2:.1f})">'
        f"Reduced Proper Motion H_J (mag)</text>"
    )

    # Plot points
    if not movers_df.is_empty():
        for row in movers_df.to_dicts():
            xv = float(row.get("color_f129_f158", math.nan))
            yv = float(row.get("reduced_pm_hj", math.nan))
            if not (math.isfinite(xv) and math.isfinite(yv)):
                continue
            cls = str(row.get("candidate_class", "REJECT"))
            color, _ = palette.get(cls, ("#7f7f7f", cls))
            cx = min(max(sx(xv), pad_l + 4), pad_l + plot_w - 4)
            cy = min(max(sy(yv), pad_t + 4), pad_t + plot_h - 4)
            r = 6.0 if cls != "REJECT" else 4.0
            lines.append(
                f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.1f}" fill="{color}" '
                f'stroke="#111827" stroke-width="0.9" opacity="0.92"/>'
            )
            if cls != "REJECT":
                short_id = str(row["roman_id"]).replace("ROMAN_INJ_", "")
                lines.append(
                    f'<text x="{cx + 9:.1f}" y="{cy + 4:.1f}" font-size="10" fill="#111827">'
                    f"{short_id}</text>"
                )

    # Legend
    leg_x = pad_l + plot_w + 18
    leg_y = pad_t + 16
    lines.append(
        f'<text x="{leg_x}" y="{leg_y}" font-size="12" font-weight="bold" fill="#111827">Classes</text>'
    )
    for i, (_key, (color, label)) in enumerate(palette.items()):
        yy = leg_y + 22 + i * 22
        lines.append(
            f'<circle cx="{leg_x + 6}" cy="{yy - 4}" r="5" fill="{color}" stroke="#111827" stroke-width="0.8"/>'
        )
        lines.append(f'<text x="{leg_x + 18}" y="{yy}" font-size="11" fill="#374151">{label}</text>')

    lines.append("</svg>")
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


def run_benchmark_pipeline(
    *,
    out_dir: Path,
    figures_dir: Path,
    seed: int = 20261229,
) -> dict[str, Any]:
    """Execute the full four-stage pipeline on the deterministic synthetic overlap field."""
    bundle = generate_synthetic_overlap_field(seed=seed)

    # Stage 1->2: Local WCS registration + two-epoch cross-match + null control
    e1_reg, reg_stats = register_local_wcs_frame(bundle.epoch1, bundle.epoch2)
    extra_sys = math.hypot(reg_stats.sigma_sys_ra_mas, reg_stats.sigma_sys_dec_mas) * 0.5
    movers = crossmatch_two_epoch(e1_reg, bundle.epoch2, extra_sys_mas=extra_sys)
    null_stats = run_shifted_epoch_null_control(
        e1_reg,
        bundle.epoch2,
        n_observed_movers=movers.height,
        extra_sys_mas=extra_sys,
    )

    # Stage 3: Gaia DR4 CPM host matching + substellar color-kinematic classification
    movers_cpm = match_cpm_hosts(movers, bundle.gaia_hosts)
    classified = classify_substellar_candidates(movers_cpm)
    passing = (
        classified.filter(pl.col("vet_status") == "PASS_CANDIDATE")
        if not classified.is_empty()
        else pl.DataFrame()
    )

    # Stage 4: Cutout manifest, deterministic vetting, artifacts, and SVG figure
    manifest = build_cutout_request_manifest(classified)
    vet_decisions = vet_candidates_with_router(classified, router=None)

    # Compute injection-recovery accuracy against synthetic ground truth
    truth_science = set(
        bundle.injected_truth.filter(pl.col("is_science_target"))["roman_id"].to_list()
    )
    truth_contam = set(
        bundle.injected_truth.filter(~pl.col("is_science_target"))["roman_id"].to_list()
    )
    recovered_ids = set(passing["roman_id"].to_list()) if not passing.is_empty() else set()
    true_positives = len(truth_science & recovered_ids)
    false_positives_injected = len(truth_contam & recovered_ids)

    out_dir.mkdir(parents=True, exist_ok=True)
    candidates_csv = out_dir / "benchmark_candidates.csv"
    candidates_parquet = out_dir / "benchmark_candidates.parquet"
    manifest_json = out_dir / "benchmark_cutout_manifest.json"
    summary_json = out_dir / "benchmark_pipeline_summary.json"
    rpm_svg = figures_dir / "benchmark_rpm_diagram.svg"

    if not classified.is_empty():
        classified.write_csv(candidates_csv)
        save_parquet_zstd(classified, candidates_parquet)
    else:
        candidates_csv.write_text("roman_id,vet_status\n", encoding="utf-8")

    manifest_json.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    render_rpm_diagram_svg(classified, rpm_svg)

    summary: dict[str, Any] = {
        "mode": "synthetic_benchmark",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "field_name": bundle.field_name,
        "area_deg2": round(bundle.area_deg2, 4),
        "n_fields_indexed": 1,
        "n_epoch1_sources": bundle.epoch1.height,
        "n_epoch2_sources": bundle.epoch2.height,
        "n_gaia_hosts": bundle.gaia_hosts.height,
        "injected_wcs_offset_mas": list(bundle.injected_wcs_offset_mas),
        "registration": asdict(reg_stats),
        "null_control": asdict(null_stats),
        "funnel": {
            "stage1_overlap_fields": 1,
            "stage2_high_snr_movers": movers.height,
            "stage3_substellar_candidates": passing.height,
            "stage4_vetted_candidates": sum(1 for d in vet_decisions if d["decision"] == "KEEP"),
        },
        "injection_recovery": {
            "n_injected_science_targets": len(truth_science),
            "n_recovered_science_targets": true_positives,
            "recall": true_positives / max(len(truth_science), 1),
            "n_injected_contaminants": len(truth_contam),
            "n_contaminants_passed": false_positives_injected,
        },
        "artifacts": {
            "candidates_csv": str(candidates_csv),
            "candidates_parquet": str(candidates_parquet),
            "cutout_manifest_json": str(manifest_json),
            "rpm_diagram_svg": str(rpm_svg),
        },
    }
    summary_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def run_local_parquet_pipeline(
    *,
    epoch1_path: Path,
    epoch2_path: Path,
    gaia_path: Path | None,
    out_dir: Path,
    figures_dir: Path,
) -> dict[str, Any]:
    """Run the four-stage pipeline on user-supplied Epoch-1 & Roman L4 Parquet files."""
    e1 = pl.read_parquet(epoch1_path)
    e2 = load_roman_l4_catalog(epoch2_path)
    gaia = pl.read_parquet(gaia_path) if gaia_path and gaia_path.exists() else pl.DataFrame()

    e1_reg, reg_stats = register_local_wcs_frame(e1, e2)
    extra_sys = math.hypot(reg_stats.sigma_sys_ra_mas, reg_stats.sigma_sys_dec_mas) * 0.5
    movers = crossmatch_two_epoch(e1_reg, e2, extra_sys_mas=extra_sys)
    null_stats = run_shifted_epoch_null_control(
        e1_reg,
        e2,
        n_observed_movers=movers.height,
        extra_sys_mas=extra_sys,
    )
    movers_cpm = match_cpm_hosts(movers, gaia)
    classified = classify_substellar_candidates(movers_cpm)
    passing = (
        classified.filter(pl.col("vet_status") == "PASS_CANDIDATE")
        if not classified.is_empty()
        else pl.DataFrame()
    )

    out_dir.mkdir(parents=True, exist_ok=True)
    candidates_csv = out_dir / "candidates.csv"
    if not classified.is_empty():
        classified.write_csv(candidates_csv)
    render_rpm_diagram_svg(classified, figures_dir / "rpm_diagram.svg")

    summary = {
        "mode": "local_parquet",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "registration": asdict(reg_stats),
        "null_control": asdict(null_stats),
        "funnel": {
            "stage1_overlap_fields": 1,
            "stage2_high_snr_movers": movers.height,
            "stage3_substellar_candidates": passing.height,
            "stage4_vetted_candidates": passing.height,
        },
    }
    (out_dir / "pipeline_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Proper-Motion Brown Dwarfs & Free-Floating Planets pipeline runner."
    )
    parser.add_argument(
        "--mode",
        choices=("benchmark", "local", "s3-probe", "live", "cutouts", "completeness"),
        default="benchmark",
        help="Execution mode: benchmark, local Parquet pair, s3-probe, live S3+TAP sweep, cutouts, or completeness.",
    )
    parser.add_argument("--epoch1", type=Path, help="Local Epoch-1 archival Parquet file (local mode)")
    parser.add_argument("--epoch2", type=Path, help="Local Epoch-2 Roman L4 Parquet file (local mode)")
    parser.add_argument("--gaia", type=Path, help="Optional local Gaia DR4 Parquet file (local mode)")
    parser.add_argument("--roman-uri", type=str, help="Public Roman L4 S3/HTTPS URI (live mode)")
    parser.add_argument("--survey", type=str, default="VHS", help="Archival Epoch-1 survey for live mode")
    parser.add_argument(
        "--manifest",
        type=Path,
        default=Path("data/benchmark_cutout_manifest.json"),
        help="Cutout manifest JSON (cutouts mode)",
    )
    parser.add_argument(
        "--check-novelty",
        action="store_true",
        help="Run Stage-4 SIMBAD and arXiv/Zenodo prior-discovery clearance on passing candidates.",
    )
    parser.add_argument("--out-dir", type=Path, default=Path("data"), help="Output directory for catalogs/JSON")
    parser.add_argument("--figures-dir", type=Path, default=Path("figures"), help="Output directory for SVG figures")
    parser.add_argument("--seed", type=int, default=20261229, help="RNG seed for benchmark/completeness mode")
    args = parser.parse_args(argv)

    if args.mode == "benchmark":
        summary = run_benchmark_pipeline(
            out_dir=args.out_dir,
            figures_dir=args.figures_dir,
            seed=args.seed,
        )
        print(json.dumps(summary, indent=2))
        return 0

    if args.mode == "local":
        if not args.epoch1 or not args.epoch2:
            parser.error("--epoch1 and --epoch2 are required in --mode local")
        summary = run_local_parquet_pipeline(
            epoch1_path=args.epoch1,
            epoch2_path=args.epoch2,
            gaia_path=args.gaia,
            out_dir=args.out_dir,
            figures_dir=args.figures_dir,
        )
        print(json.dumps(summary, indent=2))
        return 0

    if args.mode == "cutouts":
        manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
        gallery = generate_cutout_gallery(manifest, out_dir=args.figures_dir / "cutouts")
        print(json.dumps(gallery, indent=2))
        return 0

    if args.mode == "completeness":
        comp_summary = run_completeness_grid(
            out_dir=args.out_dir,
            figures_dir=args.figures_dir,
            seed=args.seed,
        )
        print(json.dumps(comp_summary, indent=2))
        return 0

    if args.mode == "live":
        if not args.roman_uri:
            parser.error("--roman-uri is required in --mode live")
        cache = ArchiveQueryCache(args.out_dir / "cache" / "archive_cache.sqlite")
        uris = [u.strip() for u in args.roman_uri.split(",") if u.strip()]
        band_dfs = [load_roman_l4_catalog(uri, min_stellarity=0.80) for uri in uris]
        e2 = merge_roman_bands(band_dfs)
        ra_c = float(e2["ra_deg"].median())
        dec_c = float(e2["dec_deg"].median())
        e1 = query_archival_cone(
            ra_deg=ra_c, dec_deg=dec_c, radius_arcmin=10.0, survey=args.survey, cache=cache
        )
        gaia_status = "ok"
        try:
            gaia = query_gaia_dr4_cone(ra_deg=ra_c, dec_deg=dec_c, radius_arcmin=10.0, cache=cache)
        except Exception as exc:
            gaia = pl.DataFrame()
            gaia_status = f"unavailable ({type(exc).__name__})"
        e1_reg, reg_stats = register_local_wcs_frame(e1, e2)
        extra_sys = math.hypot(reg_stats.sigma_sys_ra_mas, reg_stats.sigma_sys_dec_mas) * 0.5
        movers = crossmatch_two_epoch(e1_reg, e2, extra_sys_mas=extra_sys)
        null_stats = run_shifted_epoch_null_control(
            e1_reg,
            e2,
            n_observed_movers=movers.height,
            extra_sys_mas=extra_sys,
        )
        classified = classify_substellar_candidates(match_cpm_hosts(movers, gaia))
        novelty_reports = check_candidate_novelty(classified) if args.check_novelty else []
        args.out_dir.mkdir(parents=True, exist_ok=True)
        if not classified.is_empty():
            classified.write_csv(args.out_dir / "live_sweep_movers.csv")
        live_summary = {
            "mode": "live",
            "generated_at_utc": datetime.now(timezone.utc).isoformat(),
            "roman_uris": uris,
            "survey": args.survey,
            "center_ra_deg": round(ra_c, 5),
            "center_dec_deg": round(dec_c, 5),
            "n_roman_point_sources": e2.height,
            "n_archival_sources": e1.height,
            "n_gaia_sources": gaia.height,
            "gaia_status": gaia_status,
            "registration": asdict(reg_stats),
            "null_control": asdict(null_stats),
            "n_movers": movers.height,
            "n_classified": classified.height,
            "n_pass_candidates": (
                classified.filter(pl.col("vet_status") == "PASS_CANDIDATE").height
                if not classified.is_empty()
                else 0
            ),
            "novelty_reports": novelty_reports,
        }
        (args.out_dir / "live_sweep_summary.json").write_text(
            json.dumps(live_summary, indent=2), encoding="utf-8"
        )
        print(json.dumps(live_summary, indent=2))
        return 0

    # s3-probe mode
    entries = list_roman_public_catalogs(max_programs=15, max_per_program=10)
    print(json.dumps({"n_catalogs_found": len(entries), "sample": entries[:10]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
