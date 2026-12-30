"""Optional historical POSS-II / UKST plate vetting for brighter nearby substellar & WD candidates.

Designed for brighter nearby late-M/L dwarfs and cool white dwarfs (I <= 19.5 or
R <= 20.5) while explicitly skipping ultra-faint Y-dwarf and free-floating-planet
candidates below photographic plate sensitivity.

Implements:
1. Back-propagation of modern coordinates to exact 1980s-1990s POSS-II / UKST plate
   epochs to confirm genuine high proper motion (present at back-propagated position,
   absent at modern position) and reject stationary background blends.
2. Mandatory Plate Timestamp & Filter Integrity Gate (per Color Blind Date++ and
   Skydex ``misdated-historical-images`` audits):
   - Accounts for POSS-I/II (+/-1 day UT rollover, +/-0.01 hr truncation) and
     STScI DSS2 UKST (+3.93 min) header errors.
   - Verifies physical nighttime observability (Sun below twilight, target above
     horizon) at Palomar or Siding Spring via ``astropy.coordinates.AltAz``.
   - Empirically confirms the plate passband (I vs R vs B) via the color slope
     d(m_plate - G) / d(BP - RP) on Gaia DR3/DR4 field stars so a mislabelled blue
     plate is never treated as an I-band non-detection.
3. Persistent SQLite archive query caching via ``pm_ultracool.archive_cache.ArchiveQueryCache``.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass
from typing import Any

import astropy.units as u
import numpy as np
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_sun
from astropy.time import Time

from pm_ultracool.archive_cache import ArchiveQueryCache

# Observatory geodetic coordinates
PALOMAR_LOCATION = EarthLocation(lat=33.3563 * u.deg, lon=-116.8650 * u.deg, height=1712.0 * u.m)
SIDING_SPRING_LOCATION = EarthLocation(lat=-31.2770 * u.deg, lon=149.0661 * u.deg, height=1165.0 * u.m)

# Known header timing systematics (Color Blind Date++ / Skydex misdated-historical-images)
UKST_DSS2_HEADER_OFFSET_MIN = 3.93
POSS_TRUNCATION_ERROR_MIN = 0.60  # 0.01 hr = 36 s

# Default plate sensitivity cutoffs (skip Y dwarfs / FFPs fainter than these)
DEFAULT_MAX_I_MAG = 19.5
DEFAULT_MAX_R_MAG = 20.5
SKIP_CLASSES = frozenset({"Y_dwarf_candidate", "ffp_candidate"})


@dataclass(frozen=True)
class PlateMetadata:
    """Header metadata for a historical POSS-I/II or UKST photographic plate."""

    survey: str  # "POSS-II", "POSS-I", or "UKST"
    plate_id: str
    claimed_band: str  # "I", "R", or "B"
    obs_utc_iso: str  # Header UTC timestamp (ISO-8601)
    epoch_jyear: float


@dataclass(frozen=True)
class PlateIntegrityReport:
    """Outcome of the mandatory Plate Timestamp & Filter Integrity Gate."""

    passed: bool
    timestamp_valid: bool
    filter_valid: bool
    corrected_utc_iso: str
    timing_note: str
    sun_alt_deg: float
    target_alt_deg: float
    empirical_band: str
    color_slope_mag_per_bprp: float
    filter_note: str


@dataclass(frozen=True)
class PlateVettingResult:
    """Structured historical plate vetting outcome for one candidate."""

    candidate_id: str
    status: str  # CONFIRMED_HIGH_PM | REJECT_STATIONARY_BLEND | SKIPPED_BELOW_PLATE_LIMIT | FAILED_PLATE_INTEGRITY | INCONCLUSIVE_*
    eligible: bool
    plate_epoch_jyear: float | None
    backprop_ra_deg: float | None
    backprop_dec_deg: float | None
    expected_displacement_arcsec: float | None
    present_at_backprop: bool | None
    present_at_modern: bool | None
    backprop_match_sep_arcsec: float | None
    modern_match_sep_arcsec: float | None
    integrity: PlateIntegrityReport | None
    notes: str


def is_eligible_for_plate_vetting(
    *,
    mag_i: float | None = None,
    mag_r: float | None = None,
    candidate_class: str | None = None,
    max_i_mag: float = DEFAULT_MAX_I_MAG,
    max_r_mag: float = DEFAULT_MAX_R_MAG,
) -> tuple[bool, str]:
    """Check whether a candidate is bright enough for POSS-II / UKST plate vetting.

    Skips ultra-faint Y-dwarf and free-floating-planet classes and objects fainter
    than ``I <= 19.5`` and ``R <= 20.5``.
    """
    if candidate_class and candidate_class in SKIP_CLASSES:
        return False, f"Skipped class {candidate_class!r} (below historical plate sensitivity)."

    i_ok = mag_i is not None and math.isfinite(mag_i) and mag_i <= max_i_mag
    r_ok = mag_r is not None and math.isfinite(mag_r) and mag_r <= max_r_mag
    if i_ok or r_ok:
        return True, f"Eligible for plate vetting (I={mag_i}, R={mag_r})."
    return (
        False,
        f"Skipped below plate sensitivity (I={mag_i} > {max_i_mag} and R={mag_r} > {max_r_mag}).",
    )


def backpropagate_position(
    *,
    ra_modern_deg: float,
    dec_modern_deg: float,
    t_modern_jyear: float,
    pm_ra_mas_yr: float,
    pm_dec_mas_yr: float,
    t_plate_jyear: float,
) -> tuple[float, float, float]:
    """Back-propagate a modern sky coordinate to ``t_plate_jyear``.

    Returns ``(ra_plate_deg, dec_plate_deg, total_displacement_arcsec)``.
    """
    dt_yr = t_plate_jyear - t_modern_jyear  # negative when going back in time
    cos_dec = max(math.cos(math.radians(dec_modern_deg)), 1e-6)
    dra_deg = (pm_ra_mas_yr * dt_yr / 3_600_000.0) / cos_dec
    ddec_deg = pm_dec_mas_yr * dt_yr / 3_600_000.0

    ra_plate = (ra_modern_deg + dra_deg) % 360.0
    dec_plate = dec_modern_deg + ddec_deg
    disp_arcsec = math.hypot(pm_ra_mas_yr * dt_yr, pm_dec_mas_yr * dt_yr) / 1000.0
    return ra_plate, dec_plate, disp_arcsec


def _observatory_for_survey(survey: str) -> EarthLocation:
    s = survey.upper()
    if "UKST" in s or "AAO" in s or "SERC" in s:
        return SIDING_SPRING_LOCATION
    return PALOMAR_LOCATION


def verify_plate_timestamp(
    *,
    meta: PlateMetadata,
    ra_deg: float,
    dec_deg: float,
    max_sun_alt_deg: float = -12.0,
    min_target_alt_deg: float = 15.0,
) -> tuple[bool, str, float, float, str]:
    """Verify physical nighttime observability, accounting for known POSS/UKST header errors.

    - For UKST (STScI DSS2), subtracts the documented ``+3.93 min`` header bias.
    - For POSS-I/II, tests ``{0, -1, +1} day`` UT-rollover shifts (plus notes
      hundredths-of-an-hour truncation uncertainty) if the raw header fails night/horizon.

    Returns ``(valid, corrected_utc_iso, sun_alt_deg, target_alt_deg, timing_note)``.
    """
    location = _observatory_for_survey(meta.survey)
    target = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")

    try:
        t_raw = Time(meta.obs_utc_iso, format="isot", scale="utc")
    except Exception:
        t_raw = Time(meta.obs_utc_iso, scale="utc")

    survey_up = meta.survey.upper()
    is_ukst = "UKST" in survey_up or "AAO" in survey_up or "SERC" in survey_up

    if is_ukst:
        # Remove known STScI DSS2 UKST +3.93 min header offset
        t_base = t_raw - UKST_DSS2_HEADER_OFFSET_MIN * u.min
        day_shifts = (0,)
        base_note = f"Applied STScI DSS2 UKST -{UKST_DSS2_HEADER_OFFSET_MIN:.2f} min correction"
    else:
        t_base = t_raw
        day_shifts = (0, -1, 1)
        base_note = f"POSS header checked (truncation floor +/-{POSS_TRUNCATION_ERROR_MIN:.2f} min)"

    best_sun = 90.0
    best_alt = -90.0
    for dshift in day_shifts:
        t_test = t_base + dshift * u.day
        frame = AltAz(obstime=t_test, location=location)
        sun_alt = float(get_sun(t_test).transform_to(frame).alt.deg)
        tgt_alt = float(target.transform_to(frame).alt.deg)
        if dshift == 0:
            best_sun, best_alt = sun_alt, tgt_alt
        if sun_alt <= max_sun_alt_deg and tgt_alt >= min_target_alt_deg:
            note = base_note
            if dshift != 0:
                note = f"{base_note}; recovered via {dshift:+d} day POSS UT-rollover correction"
            return True, str(t_test.isot), sun_alt, tgt_alt, note

    return (
        False,
        str(t_base.isot),
        best_sun,
        best_alt,
        (
            f"Timestamp failed physical observability at {meta.survey} "
            f"(sun_alt={best_sun:+.1f} deg, target_alt={best_alt:+.1f} deg)."
        ),
    )


def verify_plate_passband(
    *,
    claimed_band: str,
    gaia_field_stars: list[dict[str, float]],
    min_stars: int = 8,
) -> tuple[bool, str, float, str]:
    """Empirically confirm photographic plate passband (I vs R vs B) via Gaia BP - RP.

    Each element in ``gaia_field_stars`` must provide ``bp_rp``, ``g_mag``, and
    ``plate_mag``. Fits the linear color slope ``s = d(plate_mag - g_mag) / d(bp_rp)``:
    - ``I``-band: ``s <= -0.22`` (red stars markedly brighter in I than Gaia G)
    - ``R``-band: ``-0.22 < s <= +0.18``
    - ``B``-band: ``s > +0.18`` (red stars markedly fainter in B than Gaia G)
    """
    pts = [
        (float(r["bp_rp"]), float(r["plate_mag"]) - float(r["g_mag"]))
        for r in gaia_field_stars
        if all(
            k in r and r[k] is not None and math.isfinite(float(r[k]))
            for k in ("bp_rp", "g_mag", "plate_mag")
        )
    ]
    if len(pts) < min_stars:
        return (
            False,
            "UNKNOWN",
            math.nan,
            f"Insufficient Gaia calibration stars ({len(pts)} < {min_stars}) to confirm passband.",
        )

    x = np.array([p[0] for p in pts], dtype=np.float64)
    y = np.array([p[1] for p in pts], dtype=np.float64)
    if float(np.std(x)) < 0.15:
        return (
            False,
            "UNKNOWN",
            math.nan,
            f"Gaia BP-RP color baseline too narrow (std={np.std(x):.2f}) to separate passbands.",
        )

    slope, _intercept = np.polyfit(x, y, 1)
    slope_f = float(slope)

    if slope_f <= -0.22:
        empirical = "I"
    elif slope_f <= 0.18:
        empirical = "R"
    else:
        empirical = "B"

    claimed = claimed_band.strip().upper()[:1]
    if empirical == claimed:
        return (
            True,
            empirical,
            slope_f,
            f"Confirmed empirical {empirical}-band passband (slope={slope_f:+.3f} mag/mag on {len(pts)} Gaia stars).",
        )
    return (
        False,
        empirical,
        slope_f,
        (
            f"Passband mismatch: header claims {claimed}-band but Gaia color slope "
            f"({slope_f:+.3f} mag/mag) indicates {empirical}-band plate."
        ),
    )


def query_supercosmos_cone(
    *,
    ra_deg: float,
    dec_deg: float,
    radius_arcsec: float = 15.0,
    band: str = "I",
    cache: ArchiveQueryCache | None = None,
) -> list[dict[str, Any]]:
    """Query SuperCOSMOS Science Archive (POSS-II / UKST) via VizieR with SQLite caching."""
    band_up = band.strip().upper()[:1]

    def _fetch() -> list[dict[str, Any]]:
        from astroquery.vizier import Vizier

        coord = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
        v = Vizier(columns=["*"], row_limit=200)
        tables = v.query_region(coord, radius=radius_arcsec * u.arcsec, catalog="I/305/out")
        if not tables:
            return []
        tbl = tables[0]
        mag_col = {"I": "Imag", "R": "R2mag", "B": "Bmag"}.get(band_up, "Imag")
        rows: list[dict[str, Any]] = []
        for row in tbl:
            rows.append(
                {
                    "ra_deg": float(row["RAJ2000"]),
                    "dec_deg": float(row["DEJ2000"]),
                    "plate_mag": float(row[mag_col]) if mag_col in tbl.colnames else math.nan,
                    "epoch_jyear": float(row["Epoch"]) if "Epoch" in tbl.colnames else 1991.0,
                }
            )
        return rows

    params = {
        "ra_deg": round(ra_deg, 5),
        "dec_deg": round(dec_deg, 5),
        "radius_arcsec": round(radius_arcsec, 2),
        "band": band_up,
    }
    if cache is not None:
        return list(cache.get_or_fetch("supercosmos_cone", params, _fetch))
    return _fetch()


def query_skyview_plate_header(
    *,
    ra_deg: float,
    dec_deg: float,
    survey_name: str = "DSS2 IR",
    cache: ArchiveQueryCache | None = None,
) -> dict[str, Any]:
    """Fetch DSS2/POSS-II/UKST plate FITS header metadata via ``astroquery.skyview`` (cached)."""

    def _fetch() -> dict[str, Any]:
        from astroquery.skyview import SkyView

        coord = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
        images = SkyView.get_images(position=coord, survey=[survey_name], pixels=64)
        if not images:
            return {}
        hdr = images[0][0].header
        return {
            "survey": survey_name,
            "plate_id": str(hdr.get("PLATEID", hdr.get("PLTLABEL", "UNKNOWN"))),
            "date_obs": str(hdr.get("DATE-OBS", "")),
            "epoch": float(hdr.get("EPOCH", hdr.get("EQUINOX", 1990.0))),
            "band": str(hdr.get("BANDPASS", hdr.get("FILTER", ""))),
        }

    params = {"ra_deg": round(ra_deg, 4), "dec_deg": round(dec_deg, 4), "survey": survey_name}
    if cache is not None:
        return dict(cache.get_or_fetch("skyview_header", params, _fetch))
    return _fetch()


def vet_candidate_on_historical_plate(
    *,
    candidate_id: str,
    ra_modern_deg: float,
    dec_modern_deg: float,
    t_modern_jyear: float,
    pm_ra_mas_yr: float,
    pm_dec_mas_yr: float,
    mag_i: float | None = None,
    mag_r: float | None = None,
    candidate_class: str | None = None,
    plate_meta: PlateMetadata,
    gaia_field_stars: list[dict[str, float]],
    plate_sources: list[dict[str, Any]] | None = None,
    plate_source_fetcher: Callable[[float, float, float, str], list[dict[str, Any]]] | None = None,
    cache: ArchiveQueryCache | None = None,
    match_radius_arcsec: float = 2.0,
    min_displacement_arcsec: float = 1.5,
) -> PlateVettingResult:
    """Run the full historical plate vetting check on one candidate.

    Steps:
    1. Sensitivity gate: skip Y-dwarf / FFP / faint objects below plate limits.
    2. Mandatory Plate Timestamp & Filter Integrity Gate (observability + Gaia passband).
    3. Back-propagate modern coordinate to exact plate epoch and check source presence
       at the back-propagated position vs. the modern position.
    """
    eligible, elig_msg = is_eligible_for_plate_vetting(
        mag_i=mag_i, mag_r=mag_r, candidate_class=candidate_class
    )
    if not eligible:
        return PlateVettingResult(
            candidate_id=candidate_id,
            status="SKIPPED_BELOW_PLATE_LIMIT",
            eligible=False,
            plate_epoch_jyear=None,
            backprop_ra_deg=None,
            backprop_dec_deg=None,
            expected_displacement_arcsec=None,
            present_at_backprop=None,
            present_at_modern=None,
            backprop_match_sep_arcsec=None,
            modern_match_sep_arcsec=None,
            integrity=None,
            notes=elig_msg,
        )

    # Mandatory Plate Timestamp & Filter Integrity Gate
    ts_ok, corr_utc, sun_alt, tgt_alt, ts_note = verify_plate_timestamp(
        meta=plate_meta, ra_deg=ra_modern_deg, dec_deg=dec_modern_deg
    )
    filt_ok, emp_band, slope, filt_note = verify_plate_passband(
        claimed_band=plate_meta.claimed_band, gaia_field_stars=gaia_field_stars
    )
    integrity = PlateIntegrityReport(
        passed=(ts_ok and filt_ok),
        timestamp_valid=ts_ok,
        filter_valid=filt_ok,
        corrected_utc_iso=corr_utc,
        timing_note=ts_note,
        sun_alt_deg=round(sun_alt, 2),
        target_alt_deg=round(tgt_alt, 2),
        empirical_band=emp_band,
        color_slope_mag_per_bprp=round(slope, 4) if math.isfinite(slope) else math.nan,
        filter_note=filt_note,
    )
    if not integrity.passed:
        return PlateVettingResult(
            candidate_id=candidate_id,
            status="FAILED_PLATE_INTEGRITY",
            eligible=True,
            plate_epoch_jyear=plate_meta.epoch_jyear,
            backprop_ra_deg=None,
            backprop_dec_deg=None,
            expected_displacement_arcsec=None,
            present_at_backprop=None,
            present_at_modern=None,
            backprop_match_sep_arcsec=None,
            modern_match_sep_arcsec=None,
            integrity=integrity,
            notes=f"Plate integrity gate failed: {ts_note} | {filt_note}",
        )

    ra_bp, dec_bp, disp_arcsec = backpropagate_position(
        ra_modern_deg=ra_modern_deg,
        dec_modern_deg=dec_modern_deg,
        t_modern_jyear=t_modern_jyear,
        pm_ra_mas_yr=pm_ra_mas_yr,
        pm_dec_mas_yr=pm_dec_mas_yr,
        t_plate_jyear=plate_meta.epoch_jyear,
    )
    if disp_arcsec < min_displacement_arcsec:
        return PlateVettingResult(
            candidate_id=candidate_id,
            status="INCONCLUSIVE_UNRESOLVED_MOTION",
            eligible=True,
            plate_epoch_jyear=plate_meta.epoch_jyear,
            backprop_ra_deg=round(ra_bp, 6),
            backprop_dec_deg=round(dec_bp, 6),
            expected_displacement_arcsec=round(disp_arcsec, 3),
            present_at_backprop=None,
            present_at_modern=None,
            backprop_match_sep_arcsec=None,
            modern_match_sep_arcsec=None,
            integrity=integrity,
            notes=f"Expected displacement ({disp_arcsec:.2f}'') < plate resolution floor ({min_displacement_arcsec:.2f}'').",
        )

    # Fetch plate sources (cached SuperCOSMOS by default, or caller-supplied list/fetcher)
    if plate_sources is not None:
        sources = plate_sources
    elif plate_source_fetcher is not None:
        sources = plate_source_fetcher(
            ra_modern_deg, dec_modern_deg, max(disp_arcsec + 10.0, 15.0), plate_meta.claimed_band
        )
    else:
        sources = query_supercosmos_cone(
            ra_deg=ra_modern_deg,
            dec_deg=dec_modern_deg,
            radius_arcsec=max(disp_arcsec + 10.0, 15.0),
            band=plate_meta.claimed_band,
            cache=cache,
        )

    c_mod = SkyCoord(ra=ra_modern_deg * u.deg, dec=dec_modern_deg * u.deg, frame="icrs")
    c_bp = SkyCoord(ra=ra_bp * u.deg, dec=dec_bp * u.deg, frame="icrs")

    bp_sep: float | None = None
    mod_sep: float | None = None
    if sources:
        c_src = SkyCoord(
            ra=[float(s["ra_deg"]) for s in sources] * u.deg,
            dec=[float(s["dec_deg"]) for s in sources] * u.deg,
            frame="icrs",
        )
        bp_sep = float(np.min(c_bp.separation(c_src).to(u.arcsec).value))
        mod_sep = float(np.min(c_mod.separation(c_src).to(u.arcsec).value))

    present_bp = bp_sep is not None and bp_sep <= match_radius_arcsec
    present_mod = mod_sep is not None and mod_sep <= match_radius_arcsec

    if present_mod:
        status = "REJECT_STATIONARY_BLEND"
        note = (
            f"Stationary background source present at modern coordinates on {plate_meta.epoch_jyear:.1f} "
            f"plate (sep={mod_sep:.2f}'')."
        )
    elif present_bp:
        status = "CONFIRMED_HIGH_PM"
        note = (
            f"Confirmed high proper motion: detected at back-propagated {plate_meta.epoch_jyear:.1f} "
            f"position (sep={bp_sep:.2f}'', disp={disp_arcsec:.2f}'') and absent at modern position."
        )
    else:
        status = "INCONCLUSIVE_NOT_DETECTED"
        note = f"No plate detection within {match_radius_arcsec:.1f}'' at either back-propagated or modern position."

    return PlateVettingResult(
        candidate_id=candidate_id,
        status=status,
        eligible=True,
        plate_epoch_jyear=plate_meta.epoch_jyear,
        backprop_ra_deg=round(ra_bp, 6),
        backprop_dec_deg=round(dec_bp, 6),
        expected_displacement_arcsec=round(disp_arcsec, 3),
        present_at_backprop=present_bp,
        present_at_modern=present_mod,
        backprop_match_sep_arcsec=round(bp_sep, 3) if bp_sep is not None else None,
        modern_match_sep_arcsec=round(mod_sep, 3) if mod_sep is not None else None,
        integrity=integrity,
        notes=note,
    )
