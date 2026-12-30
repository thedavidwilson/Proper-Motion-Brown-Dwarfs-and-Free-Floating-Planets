# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Batch live sweep runner across uncrowded high-latitude Roman WFI fields.

Reads ``data/roman_overlap_index.json``, selects high-latitude (``|b| >= min_abs_b``)
Roman WFI programs, pairs each with ESO VISTA VHS DR5 (Southern sky) or MAST
Pan-STARRS DR2 (Northern sky), runs local WCS registration, two-epoch cross-matching,
+/-30'' shifted-epoch null controls (enforcing ``false_pairing_fraction <= max_fp_frac``),
Gaia CPM host matching, substellar classification, and optional SIMBAD novelty clearance.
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

from pm_ultracool.archive_cache import ArchiveQueryCache
from pm_ultracool.crossmatch import (
    crossmatch_two_epoch,
    match_cpm_hosts,
    register_local_wcs_frame,
    run_shifted_epoch_null_control,
)
from pm_ultracool.cutouts import generate_cutout_gallery
from pm_ultracool.ingestion import (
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
)


def pick_archival_survey(ra_deg: float, dec_deg: float) -> str:
    """Choose the fastest reliable Epoch-1 archival survey for (ra_deg, dec_deg)."""
    if (65.0 <= ra_deg <= 95.0 and -75.0 <= dec_deg <= -64.0) or (
        5.0 <= ra_deg <= 22.0 and -76.0 <= dec_deg <= -70.0
    ):
        return "VMC"
    if dec_deg < -30.0:
        return "VHS"
    return "PS1"


def run_batch_sweep(
    *,
    index_path: Path,
    out_dir: Path,
    figures_dir: Path,
    min_abs_b: float = 25.0,
    max_fields: int = 6,
    max_detectors: int = 1,
    program_id: str | None = None,
    max_fp_frac: float = 0.15,
    check_novelty: bool = False,
) -> dict[str, Any]:
    index = json.loads(index_path.read_text(encoding="utf-8"))
    cache = ArchiveQueryCache(out_dir / "cache" / "archive_cache.sqlite")

    eligible: list[dict[str, Any]] = []
    for prog in index.get("programs", []):
        if program_id is not None and str(prog.get("program_id")) != str(program_id):
            continue
        ra = prog.get("ra_deg")
        dec = prog.get("dec_deg")
        gal_b = prog.get("gal_b_deg")
        cats = prog.get("sample_catalogs_by_filter") or {}
        if ra is None or dec is None or gal_b is None or not cats:
            continue
        if program_id is None and abs(float(gal_b)) < min_abs_b:
            continue
        # Skip ultra-crowded LMC/SMC bar for uncrowded high-latitude sweep
        if program_id is None and 65.0 <= float(ra) <= 95.0 and -75.0 <= float(dec) <= -64.0:
            continue
        eligible.append(prog)

    # Prioritize Southern ESO VHS fields (Dec < -30 deg) which have reliable fast TAP access
    eligible.sort(
        key=lambda p: (
            0 if float(p["dec_deg"]) < -30.0 else 1,
            -abs(float(p["gal_b_deg"])),
        )
    )
    selected = eligible[:max_fields]
    field_reports: list[dict[str, Any]] = []
    all_clean_movers: list[pl.DataFrame] = []

    for prog in selected:
        pid = str(prog["program_id"])
        cats = prog["sample_catalogs_by_filter"]
        # Prefer NIR bands in priority order; optionally scale across multiple WFI detectors
        band_order = ["F129", "F158", "F106", "F213", "F184", "F087", "F062"]
        if max_detectors > 1:
            l4_entries = list_roman_public_catalogs(
                program_ids=[pid], max_per_program=max_detectors * 4, cache=cache
            )
            uris = [e["s3_uri"] for e in l4_entries[:max_detectors]]
        else:
            uris = [cats[b] for b in band_order if b in cats][:3]
        if not uris:
            continue

        try:
            band_dfs = [load_roman_l4_catalog(u, min_stellarity=0.80) for u in uris]
            if max_detectors > 1:
                # Per-detector affine registration & cross-matching to avoid detector-to-detector WCS scatter
                valid_dets = [df for df in band_dfs if not df.is_empty()]
                if not valid_dets:
                    continue
                all_e2 = pl.concat(valid_dets, how="diagonal_relaxed")
                ra_c = float(all_e2["ra_deg"].median())
                dec_c = float(all_e2["dec_deg"].median())
                survey = pick_archival_survey(ra_c, dec_c)
                e1_field = query_archival_cone(
                    ra_deg=ra_c, dec_deg=dec_c, radius_arcmin=18.0, survey=survey, cache=cache
                )
                gaia_status = "ok"
                try:
                    gaia = query_gaia_dr4_cone(
                        ra_deg=ra_c, dec_deg=dec_c, radius_arcmin=18.0, cache=cache
                    )
                except Exception as exc:
                    gaia = pl.DataFrame()
                    gaia_status = f"unavailable ({type(exc).__name__})"

                det_movers: list[pl.DataFrame] = []
                total_tie = 0
                sig_ra_list: list[float] = []
                sig_dec_list: list[float] = []
                null_sum = [0, 0, 0, 0]
                for det_idx, det_df in enumerate(valid_dets):
                    e1_reg, det_reg = register_local_wcs_frame(e1_field, det_df, affine=True)
                    if det_reg.n_tie_sources < 10:
                        continue
                    total_tie += det_reg.n_tie_sources
                    sig_ra_list.append(det_reg.sigma_sys_ra_mas)
                    sig_dec_list.append(det_reg.sigma_sys_dec_mas)
                    extra_sys = math.hypot(det_reg.sigma_sys_ra_mas, det_reg.sigma_sys_dec_mas) * 0.5
                    m_det = crossmatch_two_epoch(e1_reg, det_df, extra_sys_mas=extra_sys)
                    n_det = run_shifted_epoch_null_control(
                        e1_reg, det_df, n_observed_movers=m_det.height, extra_sys_mas=extra_sys
                    )
                    for k in range(4):
                        null_sum[k] += n_det.null_counts_by_shift[k]
                    if not m_det.is_empty():
                        det_movers.append(m_det.with_columns(pl.lit(det_idx + 1).alias("detector_idx")))

                movers = pl.concat(det_movers, how="diagonal_relaxed") if det_movers else pl.DataFrame()
                mean_null = sum(null_sum) / 4.0
                fp_frac = mean_null / max(movers.height, 1)
                e2 = all_e2
                e1 = e1_field
                reg_stats_dict = {
                    "n_tie_sources": total_tie,
                    "n_detectors_registered": len(sig_ra_list),
                    "median_sigma_sys_ra_mas": float(sorted(sig_ra_list)[len(sig_ra_list) // 2])
                    if sig_ra_list
                    else 0.0,
                    "median_sigma_sys_dec_mas": float(sorted(sig_dec_list)[len(sig_dec_list) // 2])
                    if sig_dec_list
                    else 0.0,
                    "model": "per_detector_affine_6param",
                }
                null_stats_dict = {
                    "shift_arcsec": 30.0,
                    "n_observed_movers": movers.height,
                    "null_counts_by_shift": null_sum,
                    "mean_null_movers": mean_null,
                    "false_pairing_fraction": fp_frac,
                }
                null_gate_passed = fp_frac <= max_fp_frac
            else:
                e2 = merge_roman_bands(band_dfs)
                if e2.is_empty():
                    continue
                ra_c = float(e2["ra_deg"].median())
                dec_c = float(e2["dec_deg"].median())
                survey = pick_archival_survey(ra_c, dec_c)

                e1 = query_archival_cone(
                    ra_deg=ra_c, dec_deg=dec_c, radius_arcmin=8.0, survey=survey, cache=cache
                )
                gaia_status = "ok"
                try:
                    gaia = query_gaia_dr4_cone(
                        ra_deg=ra_c, dec_deg=dec_c, radius_arcmin=8.0, cache=cache
                    )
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
                reg_stats_dict = asdict(reg_stats)
                null_stats_dict = asdict(null_stats)
                null_gate_passed = null_stats.false_pairing_fraction <= max_fp_frac

            classified = classify_substellar_candidates(match_cpm_hosts(movers, gaia))
            if not classified.is_empty():
                classified = classified.with_columns(pl.lit(pid).alias("program_id"))

            if null_gate_passed and not classified.is_empty():
                all_clean_movers.append(classified)

            n_pass = (
                classified.filter(pl.col("vet_status") == "PASS_CANDIDATE").height
                if not classified.is_empty()
                else 0
            )
            field_reports.append(
                {
                    "program_id": pid,
                    "filters_merged": [b for b in band_order if b in cats][:3],
                    "archival_survey": survey,
                    "center_ra_deg": round(ra_c, 5),
                    "center_dec_deg": round(dec_c, 5),
                    "gal_b_deg": prog.get("gal_b_deg"),
                    "n_roman_point_sources": e2.height,
                    "n_archival_sources": e1.height,
                    "n_gaia_sources": gaia.height,
                    "gaia_status": gaia_status,
                    "registration": reg_stats_dict,
                    "null_control": null_stats_dict,
                    "null_gate_passed": null_gate_passed,
                    "n_movers": movers.height,
                    "n_pass_candidates": n_pass,
                }
            )
        except Exception as exc:
            field_reports.append(
                {
                    "program_id": pid,
                    "error": f"{type(exc).__name__}: {exc}",
                    "null_gate_passed": False,
                    "n_movers": 0,
                    "n_pass_candidates": 0,
                }
            )

    master_df = pl.concat(all_clean_movers, how="diagonal_relaxed") if all_clean_movers else pl.DataFrame()
    out_dir.mkdir(parents=True, exist_ok=True)
    movers_csv = out_dir / "live_batch_movers.csv"
    if not master_df.is_empty():
        master_df.write_csv(movers_csv)
    else:
        movers_csv.write_text("program_id,roman_id,vet_status\n", encoding="utf-8")

    # Build cutout manifest & render blink-triplet SVGs for any clean high-latitude movers
    # (or top SNR movers if none pass full multi-band color cuts yet)
    cutout_manifest = build_cutout_request_manifest(master_df)
    if not cutout_manifest and not master_df.is_empty():
        # Stage top 5 highest-SNR clean movers for visual blink inspection
        top_df = master_df.sort("snr_pm", descending=True).head(5).with_columns(
            pl.lit("PASS_CANDIDATE").alias("vet_status")
        )
        cutout_manifest = build_cutout_request_manifest(top_df)

    manifest_path = out_dir / "live_cutout_manifest.json"
    manifest_path.write_text(json.dumps(cutout_manifest, indent=2), encoding="utf-8")
    gallery = (
        generate_cutout_gallery(cutout_manifest, out_dir=figures_dir / "live_cutouts")
        if cutout_manifest
        else {"n_cutouts_rendered": 0, "n_confirmed_dipoles": 0, "items": []}
    )
    novelty_reports = check_candidate_novelty(master_df) if (check_novelty and not master_df.is_empty()) else []

    summary = {
        "mode": "live_high_latitude_batch",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "min_abs_b_deg": min_abs_b,
        "max_false_pairing_fraction": max_fp_frac,
        "n_fields_attempted": len(field_reports),
        "n_fields_passed_null_gate": sum(1 for r in field_reports if r.get("null_gate_passed")),
        "n_clean_movers_total": master_df.height,
        "n_pass_candidates_total": (
            master_df.filter(pl.col("vet_status") == "PASS_CANDIDATE").height
            if not master_df.is_empty()
            else 0
        ),
        "n_live_cutouts_rendered": gallery["n_cutouts_rendered"],
        "novelty_reports": novelty_reports,
        "fields": field_reports,
    }
    (out_dir / "live_batch_sweep_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description="Run high-latitude live Roman x archival batch sweep.")
    parser.add_argument("--index", type=Path, default=Path("data/roman_overlap_index.json"))
    parser.add_argument("--out-dir", type=Path, default=Path("data"))
    parser.add_argument("--figures-dir", type=Path, default=Path("figures"))
    parser.add_argument("--min-abs-b", type=float, default=25.0)
    parser.add_argument("--max-fields", type=int, default=5)
    parser.add_argument(
        "--max-detectors",
        type=int,
        default=1,
        help="Number of WFI detector L4 catalogs to combine per program (up to 18).",
    )
    parser.add_argument("--program-id", type=str, default=None, help="Optional single Roman program ID to target.")
    parser.add_argument("--max-fp-frac", type=float, default=0.15)
    parser.add_argument("--check-novelty", action="store_true")
    args = parser.parse_args()

    summary = run_batch_sweep(
        index_path=args.index,
        out_dir=args.out_dir,
        figures_dir=args.figures_dir,
        min_abs_b=args.min_abs_b,
        max_fields=args.max_fields,
        max_detectors=args.max_detectors,
        program_id=args.program_id,
        max_fp_frac=args.max_fp_frac,
        check_novelty=args.check_novelty,
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
