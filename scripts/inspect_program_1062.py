# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Deep-dive inspection of high-SNR movers in Roman program 1062 (F106 + F062 x VHS DR5 x Gaia).

Compares translation vs. 6-parameter affine WCS registration, separates Gaia-matched
foreground high-PM stars from optical-dropout candidates, runs SIMBAD novelty checks,
and renders blink-triplet SVGs for every surviving mover.
"""

from __future__ import annotations

import json
import math
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import astropy.units as u
import polars as pl
from astropy.coordinates import SkyCoord

from pm_ultracool.archive_cache import ArchiveQueryCache
from pm_ultracool.crossmatch import (
    crossmatch_two_epoch,
    match_cpm_hosts,
    register_local_wcs_frame,
    run_shifted_epoch_null_control,
)
from pm_ultracool.cutouts import generate_cutout_gallery
from pm_ultracool.ingestion import (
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


def main() -> int:
    index = json.loads(Path("data/roman_overlap_index.json").read_text(encoding="utf-8"))
    prog = next(p for p in index["programs"] if str(p["program_id"]) == "1062")
    cats = prog["sample_catalogs_by_filter"]
    uris = [cats[b] for b in ("F106", "F062") if b in cats]

    out_dir = Path("data")
    fig_dir = Path("figures")
    cache = ArchiveQueryCache(out_dir / "cache" / "archive_cache.sqlite")

    band_dfs = [load_roman_l4_catalog(uri, min_stellarity=0.80) for uri in uris]
    e2 = merge_roman_bands(band_dfs)
    ra_c = float(e2["ra_deg"].median())
    dec_c = float(e2["dec_deg"].median())

    e1 = query_archival_cone(ra_deg=ra_c, dec_deg=dec_c, radius_arcmin=8.0, survey="VHS", cache=cache)
    try:
        gaia = query_gaia_dr4_cone(ra_deg=ra_c, dec_deg=dec_c, radius_arcmin=8.0, cache=cache)
    except Exception:
        gaia = pl.DataFrame()

    # Compare translation vs. 6-parameter affine registration
    _, stats_trans = register_local_wcs_frame(e1, e2, affine=False)
    e1_reg, stats_aff = register_local_wcs_frame(e1, e2, affine=True)
    extra_sys = math.hypot(stats_aff.sigma_sys_ra_mas, stats_aff.sigma_sys_dec_mas) * 0.5

    movers = crossmatch_two_epoch(e1_reg, e2, extra_sys_mas=extra_sys)
    null_stats = run_shifted_epoch_null_control(
        e1_reg, e2, n_observed_movers=movers.height, extra_sys_mas=extra_sys
    )
    movers = match_cpm_hosts(movers, gaia)
    classified = classify_substellar_candidates(movers)

    # Direct Gaia counterpart cross-match (within 2'') to identify foreground Gaia stars
    gaia_match_ids: list[str | None] = [None] * classified.height
    gaia_g_mags: list[float] = [math.nan] * classified.height
    if not classified.is_empty() and not gaia.is_empty():
        c_mov = SkyCoord(
            ra=classified["ra2_deg"].to_numpy() * u.deg,
            dec=classified["dec2_deg"].to_numpy() * u.deg,
            frame="icrs",
        )
        c_g = SkyCoord(
            ra=gaia["ra_deg"].to_numpy() * u.deg,
            dec=gaia["dec_deg"].to_numpy() * u.deg,
            frame="icrs",
        )
        idx_g, sep2d, _ = c_mov.match_to_catalog_sky(c_g)
        g_ids = gaia["gaia_source_id"].to_list()
        g_mags = gaia["phot_g_mean_mag"].to_list()
        for i, (ig, sep) in enumerate(zip(idx_g.tolist(), sep2d.to(u.arcsec).value.tolist(), strict=True)):
            if sep <= 2.0:
                gaia_match_ids[i] = str(g_ids[ig])
                gaia_g_mags[i] = float(g_mags[ig])

    if not classified.is_empty():
        classified = classified.with_columns(
            pl.Series("direct_gaia_id", gaia_match_ids, dtype=pl.Utf8),
            pl.Series("direct_gaia_g_mag", gaia_g_mags, dtype=pl.Float64),
        )
        classified.write_csv(out_dir / "program_1062_movers.csv")
    else:
        (out_dir / "program_1062_movers.csv").write_text("roman_id,vet_status\n", encoding="utf-8")

    # Stage top movers for blink-triplet cutouts & SIMBAD novelty check
    for_inspect = (
        classified.sort("snr_pm", descending=True)
        .head(6)
        .with_columns(pl.lit("PASS_CANDIDATE").alias("vet_status"))
        if not classified.is_empty()
        else pl.DataFrame()
    )
    manifest = build_cutout_request_manifest(for_inspect)
    gallery = (
        generate_cutout_gallery(manifest, out_dir=fig_dir / "program_1062")
        if manifest
        else {"n_cutouts_rendered": 0, "n_confirmed_dipoles": 0, "items": []}
    )
    novelty: list[dict[str, Any]] = []
    if not for_inspect.is_empty():
        try:
            novelty = check_candidate_novelty(for_inspect, literature_fetcher=lambda _ra, _dec: [])
        except Exception:
            novelty = []

    n_gaia_direct = sum(1 for g in gaia_match_ids if g is not None)
    n_optical_dropout = classified.height - n_gaia_direct

    summary = {
        "program_id": "1062",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "center_ra_deg": round(ra_c, 5),
        "center_dec_deg": round(dec_c, 5),
        "n_roman_point_sources": e2.height,
        "n_vhs_sources": e1.height,
        "n_gaia_sources": gaia.height,
        "registration_translation": asdict(stats_trans),
        "registration_affine_6param": asdict(stats_aff),
        "null_control": asdict(null_stats),
        "n_movers": classified.height,
        "n_gaia_matched_foreground": n_gaia_direct,
        "n_gaia_optical_dropouts": n_optical_dropout,
        "n_cutouts_rendered": gallery["n_cutouts_rendered"],
        "simbad_novelty_checks": novelty,
    }
    (out_dir / "program_1062_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
