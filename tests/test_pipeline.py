"""Offline unit and end-to-end integration tests for the pm_ultracool pipeline."""

from __future__ import annotations

import json
import math
from pathlib import Path
from types import SimpleNamespace

import polars as pl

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
    load_roman_l4_catalog,
    merge_roman_bands,
)
from pm_ultracool.model_router import ModelRouter
from pm_ultracool.pipeline import run_benchmark_pipeline
from pm_ultracool.vetting import (
    build_cutout_request_manifest,
    check_candidate_novelty,
    classify_substellar_candidates,
    vet_candidates_with_router,
)


def test_load_roman_l4_catalog_normalizes_stsci_aliases(tmp_path: Path) -> None:
    raw = pl.DataFrame(
        {
            "label": [101, 102],
            "ra": [53.10, 53.11],
            "dec": [-27.80, -27.81],
            "f106_abmag": [23.1, 24.5],
            "f129_abmag": [21.9, 23.8],
            "f158_abmag": [22.4, 23.9],
            "class_star": [0.97, 0.30],
        }
    )
    pq_path = tmp_path / "roman_l4_cat.parquet"
    raw.write_parquet(pq_path)

    loaded = load_roman_l4_catalog(pq_path, min_stellarity=0.8)
    assert loaded.height == 1
    assert loaded["roman_id"][0] == "101"
    assert math.isclose(loaded["mag_f129"][0], 21.9, rel_tol=1e-9)
    assert math.isclose(loaded["epoch_jyear"][0], 2026.9, rel_tol=1e-9)


def test_local_wcs_registration_recovers_injected_offset() -> None:
    bundle = generate_synthetic_overlap_field(
        wcs_offset_mas=(34.0, -21.0),
        seed=42,
    )
    _, stats = register_local_wcs_frame(bundle.epoch1, bundle.epoch2)
    assert stats.model == "affine_6param"
    assert stats.n_tie_sources >= 300
    assert abs(stats.delta_ra_cosdec_mas - 34.0) < 3.0
    assert abs(stats.delta_dec_mas - (-21.0)) < 3.0


def test_affine_wcs_registration_removes_linear_scale_gradient() -> None:
    bundle = generate_synthetic_overlap_field(wcs_offset_mas=(15.0, -10.0), seed=99)
    # Inject a linear 8 mas/arcmin scale/rotation gradient into Epoch 1
    ra0 = float(bundle.epoch1["ra_deg"].median())
    dec0 = float(bundle.epoch1["dec_deg"].median())
    cos0 = math.cos(math.radians(dec0))
    x_arcmin = (bundle.epoch1["ra_deg"].to_numpy() - ra0) * cos0 * 60.0
    y_arcmin = (bundle.epoch1["dec_deg"].to_numpy() - dec0) * 60.0
    e1_warped = bundle.epoch1.with_columns(
        pl.Series("ra_deg", bundle.epoch1["ra_deg"].to_numpy() + (8.0 * x_arcmin / 3_600_000.0) / cos0),
        pl.Series("dec_deg", bundle.epoch1["dec_deg"].to_numpy() - (6.0 * y_arcmin / 3_600_000.0)),
    )
    _, stats_trans = register_local_wcs_frame(e1_warped, bundle.epoch2, affine=False)
    _, stats_aff = register_local_wcs_frame(e1_warped, bundle.epoch2, affine=True)
    assert stats_aff.sigma_sys_ra_mas < stats_trans.sigma_sys_ra_mas * 0.5
    assert stats_aff.sigma_sys_dec_mas < stats_trans.sigma_sys_dec_mas * 0.5


def test_crossmatch_null_control_and_cpm_classification() -> None:
    bundle = generate_synthetic_overlap_field(seed=20261229)
    e1_reg, reg_stats = register_local_wcs_frame(bundle.epoch1, bundle.epoch2)
    extra_sys = math.hypot(reg_stats.sigma_sys_ra_mas, reg_stats.sigma_sys_dec_mas) * 0.5

    movers = crossmatch_two_epoch(e1_reg, bundle.epoch2, extra_sys_mas=extra_sys)
    assert movers.height >= 5

    null_stats = run_shifted_epoch_null_control(
        e1_reg,
        bundle.epoch2,
        n_observed_movers=movers.height,
        extra_sys_mas=extra_sys,
    )
    assert null_stats.false_pairing_fraction < 0.25

    with_cpm = match_cpm_hosts(movers, bundle.gaia_hosts)
    classified = classify_substellar_candidates(with_cpm)

    passing = classified.filter(pl.col("vet_status") == "PASS_CANDIDATE")
    passed_classes = dict(
        zip(passing["roman_id"].to_list(), passing["candidate_class"].to_list(), strict=True)
    )

    assert passed_classes == {
        "ROMAN_INJ_T8_THINDISK": "T_dwarf_candidate",
        "ROMAN_INJ_Y1_ULTRACOLD": "Y_dwarf_candidate",
        "ROMAN_INJ_HALO_TSUBDWARF": "halo_subdwarf_candidate",
        "ROMAN_INJ_FFP_8MJUP": "ffp_candidate",
        "ROMAN_INJ_CPM_COMPANION": "cpm_ultracool_companion",
    }

    # Verify CPM host separation (~1800 AU) and chi2
    cpm_row = passing.filter(pl.col("roman_id") == "ROMAN_INJ_CPM_COMPANION").to_dicts()[0]
    assert cpm_row["cpm_host_gaia_id"] == "GAIA4_999900001800"
    assert abs(cpm_row["cpm_proj_sep_au"] - 1800.0) < 25.0
    assert cpm_row["cpm_chi2"] < 2.0

    # Verify contaminants were rejected
    passed_ids = set(passed_classes)
    assert "ROMAN_CONTAM_Z7_DROPOUT" not in passed_ids
    assert "ROMAN_CONTAM_EXTENDED_ARTIFACT" not in passed_ids
    assert "ROMAN_CONTAM_WARM_MDWARF" not in passed_ids

    manifest = build_cutout_request_manifest(classified)
    assert len(manifest) == 5
    assert all(m["roman_bands"] == ["F106", "F129", "F158"] for m in manifest)


def test_vet_candidates_with_mocked_router(tmp_path: Path) -> None:
    bundle = generate_synthetic_overlap_field(seed=7)
    e1_reg, _ = register_local_wcs_frame(bundle.epoch1, bundle.epoch2)
    movers = crossmatch_two_epoch(e1_reg, bundle.epoch2)
    classified = classify_substellar_candidates(match_cpm_hosts(movers, bundle.gaia_hosts))

    class _FakeInteractions:
        def create(self, **kwargs: object) -> object:
            return SimpleNamespace(
                output_text=json.dumps(
                    {"decision": "KEEP", "confidence": 0.97, "rationale": "Clean mover"}
                ),
                usage=SimpleNamespace(
                    total_input_tokens=40,
                    total_output_tokens=12,
                    total_cached_tokens=0,
                ),
            )

    router = ModelRouter(cache_path=tmp_path / "cache.sqlite")
    fake_client = SimpleNamespace(interactions=_FakeInteractions())
    router._clients["v1"] = fake_client
    router._clients["v1beta"] = fake_client

    decisions = vet_candidates_with_router(classified, router=router)
    assert len(decisions) == 5
    assert all(d["decision"] == "KEEP" for d in decisions)
    assert all(d["source"].startswith("gemini:") for d in decisions)


def test_end_to_end_benchmark_pipeline_writes_artifacts(tmp_path: Path) -> None:
    out_dir = tmp_path / "data"
    fig_dir = tmp_path / "figures"
    summary = run_benchmark_pipeline(out_dir=out_dir, figures_dir=fig_dir, seed=20261229)

    assert summary["injection_recovery"]["recall"] == 1.0
    assert summary["injection_recovery"]["n_contaminants_passed"] == 0
    assert summary["funnel"]["stage3_substellar_candidates"] == 5
    assert (out_dir / "benchmark_candidates.csv").exists()
    assert (out_dir / "benchmark_candidates.parquet").exists()
    assert (out_dir / "benchmark_pipeline_summary.json").exists()
    assert (out_dir / "benchmark_cutout_manifest.json").exists()
    svg_text = (fig_dir / "benchmark_rpm_diagram.svg").read_text(encoding="utf-8")
    assert svg_text.startswith("<svg")
    assert "Substellar CH4" in svg_text


def test_load_roman_l4_live_stsci_schema(tmp_path: Path) -> None:
    raw = pl.DataFrame(
        {
            "label": [1, 2],
            "ra": [80.50, 80.51],
            "dec": [-69.33, -69.34],
            "ra_psf": [float("nan"), 80.5101],
            "dec_psf": [float("nan"), -69.3401],
            "kron_abmag": [15.2, 22.4],
            "is_extended": [True, False],
            "warning_flags": [0, 0],
        }
    )
    pq_path = tmp_path / "r01006_wfi01_f158_cat.parquet"
    raw.write_parquet(pq_path)

    loaded = load_roman_l4_catalog(pq_path, min_stellarity=0.8)
    assert loaded.height == 1
    assert loaded["roman_id"][0] == "2"
    assert math.isclose(loaded["ra_deg"][0], 80.5101, rel_tol=1e-9)
    assert math.isclose(loaded["mag_f158"][0], 22.4, rel_tol=1e-9)


def test_cutout_gallery_and_completeness_grid(tmp_path: Path) -> None:
    out_dir = tmp_path / "data"
    fig_dir = tmp_path / "figures"
    run_benchmark_pipeline(out_dir=out_dir, figures_dir=fig_dir, seed=20261229)

    manifest = json.loads((out_dir / "benchmark_cutout_manifest.json").read_text(encoding="utf-8"))
    gallery = generate_cutout_gallery(manifest, out_dir=fig_dir / "cutouts")
    assert gallery["n_cutouts_rendered"] == 5
    assert gallery["n_confirmed_dipoles"] == 5
    assert (fig_dir / "cutouts" / "cutout_gallery_index.json").exists()

    comp = run_completeness_grid(
        out_dir=out_dir,
        figures_dir=fig_dir,
        n_trials=20,
        seed=123,
    )
    assert comp["n_grid_cells"] == 36
    assert comp["mean_completeness_core_regime"] > 0.90
    assert (out_dir / "completeness_grid.csv").exists()
    assert (fig_dir / "completeness_heatmap.svg").exists()


def test_merge_roman_bands_combines_single_filter_catalogs(tmp_path: Path) -> None:
    cat_f106 = pl.DataFrame(
        {
            "label": [10, 11],
            "ra": [81.10, 81.11],
            "dec": [-69.70, -69.71],
            "kron_abmag": [23.1, 24.0],
            "is_extended": [False, False],
        }
    )
    cat_f158 = pl.DataFrame(
        {
            "label": [20, 21],
            "ra": [81.10001, 81.20],
            "dec": [-69.70001, -69.80],
            "kron_abmag": [22.4, 21.0],
            "is_extended": [False, False],
        }
    )
    p106 = tmp_path / "r01047_wfi18_f106_cat.parquet"
    p158 = tmp_path / "r01047_wfi18_f158_cat.parquet"
    cat_f106.write_parquet(p106)
    cat_f158.write_parquet(p158)

    merged = merge_roman_bands([load_roman_l4_catalog(p106), load_roman_l4_catalog(p158)])
    assert merged.height == 2
    assert math.isclose(merged["mag_f106"][0], 23.1, rel_tol=1e-9)
    assert math.isclose(merged["mag_f158"][0], 22.4, rel_tol=1e-9)
    assert math.isnan(merged["mag_f158"][1])


def test_check_candidate_novelty_classifies_simbad_and_clear() -> None:
    bundle = generate_synthetic_overlap_field(seed=20261229)
    e1_reg, _ = register_local_wcs_frame(bundle.epoch1, bundle.epoch2)
    movers = crossmatch_two_epoch(e1_reg, bundle.epoch2)
    classified = classify_substellar_candidates(match_cpm_hosts(movers, bundle.gaia_hosts))

    def _fake_simbad(ra: float, dec: float, radius: float) -> list[dict[str, str]]:
        if abs(ra - 53.0124) < 0.01:
            return [{"main_id": "2MASS J03320297-2743187", "otype": "BD*"}]
        return []

    def _fake_lit(ra: float, dec: float) -> list[dict[str, object]]:
        return []

    reports = check_candidate_novelty(
        classified,
        simbad_fetcher=_fake_simbad,
        literature_fetcher=_fake_lit,
    )
    assert len(reports) == 5
    by_id = {r["roman_id"]: r["novelty_status"] for r in reports}
    assert by_id["ROMAN_INJ_T8_THINDISK"] == "KNOWN_SIMBAD"
    assert by_id["ROMAN_INJ_Y1_ULTRACOLD"] == "CLEAR"
