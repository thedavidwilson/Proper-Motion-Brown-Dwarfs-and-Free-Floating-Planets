"""Offline unit tests for pm_bd_ffp.plate_pm_check."""

from __future__ import annotations

import math
from pathlib import Path

from pm_bd_ffp.plate_pm_check import (
    PlateMetadata,
    backpropagate_position,
    is_eligible_for_plate_vetting,
    verify_plate_passband,
    verify_plate_timestamp,
    vet_candidate_on_historical_plate,
)
from pm_ultracool.archive_cache import ArchiveQueryCache


def _synthetic_gaia_stars(slope: float, offset: float = 0.0) -> list[dict[str, float]]:
    """Build synthetic Gaia field stars with known d(plate_mag - G)/d(BP - RP) slope."""
    stars: list[dict[str, float]] = []
    for i in range(12):
        bprp = 0.6 + 0.22 * i
        g_mag = 14.0 + 0.3 * i
        plate_mag = g_mag + offset + slope * bprp
        stars.append({"bp_rp": bprp, "g_mag": g_mag, "plate_mag": plate_mag})
    return stars


def test_eligibility_skips_y_dwarf_ffp_and_faint_objects() -> None:
    ok_l, _ = is_eligible_for_plate_vetting(mag_i=18.4, mag_r=21.2, candidate_class="L_dwarf_candidate")
    ok_wd, _ = is_eligible_for_plate_vetting(mag_i=20.1, mag_r=19.9, candidate_class="cool_wd_candidate")
    skip_y, _ = is_eligible_for_plate_vetting(mag_i=19.0, candidate_class="Y_dwarf_candidate")
    skip_ffp, _ = is_eligible_for_plate_vetting(mag_r=20.0, candidate_class="ffp_candidate")
    skip_faint, _ = is_eligible_for_plate_vetting(mag_i=22.4, mag_r=24.1, candidate_class="T_dwarf_candidate")

    assert ok_l is True
    assert ok_wd is True
    assert skip_y is False
    assert skip_ffp is False
    assert skip_faint is False

    # End-to-end skip for ultra-faint Y dwarf
    meta = PlateMetadata("UKST", "S1234", "I", "1991-11-15T14:30:00", 1991.87)
    res = vet_candidate_on_historical_plate(
        candidate_id="ROMAN_Y1_FAINT",
        ra_modern_deg=58.9,
        dec_modern_deg=-49.4,
        t_modern_jyear=2026.9,
        pm_ra_mas_yr=-140.0,
        pm_dec_mas_yr=90.0,
        mag_i=24.5,
        candidate_class="Y_dwarf_candidate",
        plate_meta=meta,
        gaia_field_stars=_synthetic_gaia_stars(slope=-0.38),
        plate_sources=[],
    )
    assert res.status == "SKIPPED_BELOW_PLATE_LIMIT"
    assert res.eligible is False


def test_backpropagation_and_confirmed_high_pm_on_ukst_plate() -> None:
    # Real Siding Spring night: Nov 15, 1991 14:30 UTC (local ~00:30 AEST), target RA=58.9, Dec=-49.4 transiting high
    meta = PlateMetadata(
        survey="UKST",
        plate_id="UKST_I_1991",
        claimed_band="I",
        obs_utc_iso="1991-11-15T14:30:00",
        epoch_jyear=1991.87,
    )
    ra_bp, dec_bp, disp = backpropagate_position(
        ra_modern_deg=58.90,
        dec_modern_deg=-49.40,
        t_modern_jyear=2026.90,
        pm_ra_mas_yr=180.0,
        pm_dec_mas_yr=-120.0,
        t_plate_jyear=1991.87,
    )
    # 35.03 yr * hypot(180, 120) = 35.03 * 216.33 mas = 7.578 arcsec
    assert math.isclose(disp, 7.578, abs_tol=0.05)

    # Source is present at back-propagated 1991 position and absent at modern 2026 position
    plate_sources = [{"ra_deg": ra_bp + 0.00005, "dec_deg": dec_bp - 0.00005, "plate_mag": 18.6}]
    res = vet_candidate_on_historical_plate(
        candidate_id="NEARBY_L3_DWARF",
        ra_modern_deg=58.90,
        dec_modern_deg=-49.40,
        t_modern_jyear=2026.90,
        pm_ra_mas_yr=180.0,
        pm_dec_mas_yr=-120.0,
        mag_i=18.5,
        candidate_class="L_dwarf_candidate",
        plate_meta=meta,
        gaia_field_stars=_synthetic_gaia_stars(slope=-0.38),
        plate_sources=plate_sources,
    )
    assert res.status == "CONFIRMED_HIGH_PM"
    assert res.present_at_backprop is True
    assert res.present_at_modern is False
    assert res.integrity is not None
    assert res.integrity.passed is True
    assert "3.93 min" in res.integrity.timing_note
    assert res.integrity.empirical_band == "I"


def test_rejects_stationary_background_blend_at_modern_position() -> None:
    meta = PlateMetadata("UKST", "UKST_I_1991", "I", "1991-11-15T14:30:00", 1991.87)
    # Stationary background galaxy sitting right at the modern 2026 coordinates on the 1991 plate
    plate_sources = [{"ra_deg": 58.9001, "dec_deg": -49.4001, "plate_mag": 18.9}]
    res = vet_candidate_on_historical_plate(
        candidate_id="STATIONARY_BLEND_IMPOSTOR",
        ra_modern_deg=58.90,
        dec_modern_deg=-49.40,
        t_modern_jyear=2026.90,
        pm_ra_mas_yr=150.0,
        pm_dec_mas_yr=-90.0,
        mag_i=18.8,
        plate_meta=meta,
        gaia_field_stars=_synthetic_gaia_stars(slope=-0.35),
        plate_sources=plate_sources,
    )
    assert res.status == "REJECT_STATIONARY_BLEND"
    assert res.present_at_modern is True


def test_timestamp_integrity_rejects_daytime_and_accepts_palomar_night() -> None:
    # Palomar night: Nov 15, 1993 07:30 UTC (local 23:30 PST), target RA=55.0, Dec=+25.0 high in sky
    good_poss = PlateMetadata("POSS-II", "POSS2_R_1993", "R", "1993-11-15T07:30:00", 1993.87)
    ok, _utc, sun_alt, tgt_alt, _note = verify_plate_timestamp(
        meta=good_poss, ra_deg=55.0, dec_deg=25.0
    )
    assert ok is True
    assert sun_alt < -18.0
    assert tgt_alt > 40.0

    # Corrupt daytime timestamp at Palomar: Nov 15, 1993 20:00 UTC (local noon PST)
    bad_day = PlateMetadata("POSS-II", "POSS2_BAD", "R", "1993-11-15T20:00:00", 1993.87)
    ok_bad, _utc2, sun_alt2, _tgt_alt2, _note2 = verify_plate_timestamp(
        meta=bad_day, ra_deg=55.0, dec_deg=25.0
    )
    assert ok_bad is False
    assert sun_alt2 > 0.0


def test_passband_integrity_rejects_mislabelled_blue_plate() -> None:
    # Header claims I-band, but Gaia field stars show a strong positive B-band slope (+0.55)
    ok, emp, slope, note = verify_plate_passband(
        claimed_band="I",
        gaia_field_stars=_synthetic_gaia_stars(slope=0.55),
    )
    assert ok is False
    assert emp == "B"
    assert slope > 0.50
    assert "mismatch" in note.lower()

    # End-to-end vetting must fail plate integrity rather than reporting an I-band non-detection
    meta = PlateMetadata("UKST", "UKST_MISLABELLED_B", "I", "1991-11-15T14:30:00", 1991.87)
    res = vet_candidate_on_historical_plate(
        candidate_id="COOL_L5_CANDIDATE",
        ra_modern_deg=58.90,
        dec_modern_deg=-49.40,
        t_modern_jyear=2026.90,
        pm_ra_mas_yr=140.0,
        pm_dec_mas_yr=-80.0,
        mag_i=19.0,
        plate_meta=meta,
        gaia_field_stars=_synthetic_gaia_stars(slope=0.55),
        plate_sources=[],
    )
    assert res.status == "FAILED_PLATE_INTEGRITY"
    assert res.integrity is not None
    assert res.integrity.filter_valid is False
    assert res.integrity.empirical_band == "B"


def test_plate_vetting_uses_archive_cache(tmp_path: Path) -> None:
    cache = ArchiveQueryCache(tmp_path / "plate_cache.sqlite")
    calls = {"n": 0}

    def _fetcher(ra: float, dec: float, rad: float, band: str) -> list[dict[str, float]]:
        def _inner() -> list[dict[str, float]]:
            calls["n"] += 1
            return [{"ra_deg": ra - 0.002, "dec_deg": dec + 0.001, "plate_mag": 18.5}]

        return list(
            cache.get_or_fetch(
                "supercosmos_cone",
                {"ra": round(ra, 4), "dec": round(dec, 4), "rad": round(rad, 1), "band": band},
                _inner,
            )
        )

    meta = PlateMetadata("UKST", "UKST_I_1991", "I", "1991-11-15T14:30:00", 1991.87)
    for _ in range(2):
        vet_candidate_on_historical_plate(
            candidate_id="CACHED_CAND",
            ra_modern_deg=58.90,
            dec_modern_deg=-49.40,
            t_modern_jyear=2026.90,
            pm_ra_mas_yr=140.0,
            pm_dec_mas_yr=-80.0,
            mag_i=18.9,
            plate_meta=meta,
            gaia_field_stars=_synthetic_gaia_stars(slope=-0.38),
            plate_source_fetcher=_fetcher,
        )
    assert calls["n"] == 1
