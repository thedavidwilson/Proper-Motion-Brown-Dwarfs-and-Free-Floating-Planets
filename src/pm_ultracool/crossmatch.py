"""Local WCS registration, two-epoch cross-matching, null controls, and Gaia CPM matching.

All spherical separations and nearest-neighbor sky matches delegate to
``astropy.coordinates.SkyCoord``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import astropy.units as u
import numpy as np
import polars as pl
from astropy.coordinates import SkyCoord

from pm_ultracool.kinematics import (
    ProperMotionMeasurement,
    compute_two_epoch_proper_motion,
    cpm_chi2_and_projected_au,
    reduced_proper_motion,
)


@dataclass(frozen=True)
class RegistrationStats:
    """Summary of local tangent-plane WCS frame tie between Epoch 1 and Epoch 2."""

    n_tie_sources: int
    delta_ra_cosdec_mas: float
    delta_dec_mas: float
    sigma_sys_ra_mas: float
    sigma_sys_dec_mas: float
    model: str = "translation"


@dataclass(frozen=True)
class NullControlSummary:
    """Empirical false-pairing rate from four-direction shifted-epoch null tests."""

    shift_arcsec: float
    n_observed_movers: int
    null_counts_by_shift: tuple[int, int, int, int]
    mean_null_movers: float
    false_pairing_fraction: float


def register_local_wcs_frame(
    epoch1_df: pl.DataFrame,
    epoch2_df: pl.DataFrame,
    *,
    match_radius_arcsec: float = 0.35,
    sigma_clip: float = 3.0,
    affine: bool = True,
) -> tuple[pl.DataFrame, RegistrationStats]:
    """Tie Epoch 1 coordinates locally onto the Epoch 2 (Gaia/ICRS) frame.

    Matches stationary background sources within ``match_radius_arcsec`` and
    removes either a sigma-clipped 6-parameter tangent-plane affine model
    (translation + rotation/scale/shear, when ``affine=True`` and at least 12
    inlier tie sources exist) or a median translation, returning the corrected
    Epoch 1 DataFrame and residual MAD astrometric scatter.
    """
    if epoch1_df.is_empty() or epoch2_df.is_empty():
        return epoch1_df, RegistrationStats(0, 0.0, 0.0, 0.0, 0.0)

    c1 = SkyCoord(
        ra=epoch1_df["ra_deg"].to_numpy() * u.deg,
        dec=epoch1_df["dec_deg"].to_numpy() * u.deg,
        frame="icrs",
    )
    c2 = SkyCoord(
        ra=epoch2_df["ra_deg"].to_numpy() * u.deg,
        dec=epoch2_df["dec_deg"].to_numpy() * u.deg,
        frame="icrs",
    )
    idx2, sep2d, _ = c1.match_to_catalog_sky(c2)
    mask = sep2d < (match_radius_arcsec * u.arcsec)
    if int(np.sum(mask)) < 5:
        return epoch1_df, RegistrationStats(int(np.sum(mask)), 0.0, 0.0, 0.0, 0.0)

    # Tangent-plane offset: Epoch 1 minus Epoch 2 (so subtracting removes the offset)
    dra_off, ddec_off = c2[idx2[mask]].spherical_offsets_to(c1[mask])
    dra_mas = dra_off.to(u.mas).value
    ddec_mas = ddec_off.to(u.mas).value

    med_ra = float(np.median(dra_mas))
    med_dec = float(np.median(ddec_mas))
    mad_ra = float(1.4826 * np.median(np.abs(dra_mas - med_ra)))
    mad_dec = float(1.4826 * np.median(np.abs(ddec_mas - med_dec)))

    keep = (np.abs(dra_mas - med_ra) <= max(sigma_clip * mad_ra, 15.0)) & (
        np.abs(ddec_mas - med_dec) <= max(sigma_clip * mad_dec, 15.0)
    )

    ra1_all = epoch1_df["ra_deg"].to_numpy()
    dec1_all = epoch1_df["dec_deg"].to_numpy()
    cos_dec_all = np.clip(np.cos(np.radians(dec1_all)), 1e-6, 1.0)

    n_inliers = int(np.sum(keep))
    if affine and n_inliers >= 12:
        ra_tie = ra1_all[mask][keep]
        dec_tie = dec1_all[mask][keep]
        ra0 = float(np.median(ra_tie))
        dec0 = float(np.median(dec_tie))
        cos0 = max(math.cos(math.radians(dec0)), 1e-6)

        # Tangent-plane position (arcmin) relative to field center
        x_tie = (ra_tie - ra0) * cos0 * 60.0
        y_tie = (dec_tie - dec0) * 60.0
        design_tie = np.column_stack([np.ones_like(x_tie), x_tie, y_tie])

        coef_ra, _, _, _ = np.linalg.lstsq(design_tie, dra_mas[keep], rcond=None)
        coef_dec, _, _, _ = np.linalg.lstsq(design_tie, ddec_mas[keep], rcond=None)

        res_ra = dra_mas[keep] - design_tie @ coef_ra
        res_dec = ddec_mas[keep] - design_tie @ coef_dec

        # Second sigma-clipping pass on affine residuals
        mad_r = float(1.4826 * np.median(np.abs(res_ra)))
        mad_d = float(1.4826 * np.median(np.abs(res_dec)))
        keep2 = (np.abs(res_ra) <= max(sigma_clip * mad_r, 12.0)) & (
            np.abs(res_dec) <= max(sigma_clip * mad_d, 12.0)
        )
        if int(np.sum(keep2)) >= 10:
            coef_ra, _, _, _ = np.linalg.lstsq(design_tie[keep2], dra_mas[keep][keep2], rcond=None)
            coef_dec, _, _, _ = np.linalg.lstsq(design_tie[keep2], ddec_mas[keep][keep2], rcond=None)
            res_ra = dra_mas[keep][keep2] - design_tie[keep2] @ coef_ra
            res_dec = ddec_mas[keep][keep2] - design_tie[keep2] @ coef_dec
            n_tie = int(np.sum(keep2))
        else:
            n_tie = n_inliers

        sig_sys_ra = float(1.4826 * np.median(np.abs(res_ra)))
        sig_sys_dec = float(1.4826 * np.median(np.abs(res_dec)))

        x_all = (ra1_all - ra0) * cos0 * 60.0
        y_all = (dec1_all - dec0) * 60.0
        design_all = np.column_stack([np.ones_like(x_all), x_all, y_all])
        shift_ra_mas = design_all @ coef_ra
        shift_dec_mas = design_all @ coef_dec

        ra_corr = ra1_all - (shift_ra_mas / 3_600_000.0) / cos_dec_all
        dec_corr = dec1_all - (shift_dec_mas / 3_600_000.0)
        stats = RegistrationStats(
            n_tie_sources=n_tie,
            delta_ra_cosdec_mas=float(coef_ra[0]),
            delta_dec_mas=float(coef_dec[0]),
            sigma_sys_ra_mas=sig_sys_ra,
            sigma_sys_dec_mas=sig_sys_dec,
            model="affine_6param",
        )
    else:
        if n_inliers >= 3:
            med_ra = float(np.median(dra_mas[keep]))
            med_dec = float(np.median(ddec_mas[keep]))
            sig_sys_ra = float(1.4826 * np.median(np.abs(dra_mas[keep] - med_ra)))
            sig_sys_dec = float(1.4826 * np.median(np.abs(ddec_mas[keep] - med_dec)))
            n_tie = n_inliers
        else:
            sig_sys_ra, sig_sys_dec = mad_ra, mad_dec
            n_tie = int(np.sum(mask))

        ra_corr = ra1_all - (med_ra / 3_600_000.0) / cos_dec_all
        dec_corr = dec1_all - (med_dec / 3_600_000.0)
        stats = RegistrationStats(
            n_tie_sources=n_tie,
            delta_ra_cosdec_mas=med_ra,
            delta_dec_mas=med_dec,
            sigma_sys_ra_mas=sig_sys_ra,
            sigma_sys_dec_mas=sig_sys_dec,
            model="translation",
        )

    corrected = epoch1_df.with_columns(
        pl.Series("ra_deg", ra_corr),
        pl.Series("dec_deg", dec_corr),
    )
    return corrected, stats


def crossmatch_two_epoch(
    epoch1_df: pl.DataFrame,
    epoch2_df: pl.DataFrame,
    *,
    max_sep_arcsec: float = 3.5,
    stationary_veto_arcsec: float = 0.12,
    min_dt_yr: float = 5.0,
    min_snr_pm: float = 5.0,
    max_mag_diff: float = 1.5,
    extra_sys_mas: float = 0.0,
) -> pl.DataFrame:
    """Cross-match Epoch-2 Roman sources against Epoch-1 archival sources for movers.

    Excludes pairs where either endpoint has a stationary counterpart within
    ``stationary_veto_arcsec`` or where J/F129 magnitudes disagree by more than
    ``max_mag_diff``, then computes proper motion, SNR, and H_J.
    """
    if epoch1_df.is_empty() or epoch2_df.is_empty():
        return pl.DataFrame()

    c1 = SkyCoord(
        ra=epoch1_df["ra_deg"].to_numpy() * u.deg,
        dec=epoch1_df["dec_deg"].to_numpy() * u.deg,
        frame="icrs",
    )
    c2 = SkyCoord(
        ra=epoch2_df["ra_deg"].to_numpy() * u.deg,
        dec=epoch2_df["dec_deg"].to_numpy() * u.deg,
        frame="icrs",
    )

    # Identify stationary sources in both epochs (within stationary_veto_arcsec)
    _, sep_e2_nearest, _ = c2.match_to_catalog_sky(c1)
    has_stationary_e2 = sep_e2_nearest < (stationary_veto_arcsec * u.arcsec)
    _, sep_e1_nearest, _ = c1.match_to_catalog_sky(c2)
    has_stationary_e1 = sep_e1_nearest < (stationary_veto_arcsec * u.arcsec)

    # Find all pairs within max_sep_arcsec
    idx2_all, idx1_all, sep2d_all, _ = c1.search_around_sky(c2, max_sep_arcsec * u.arcsec)
    if len(idx2_all) == 0:
        return pl.DataFrame()

    e1_j = epoch1_df["mag_j"].to_numpy()
    e1_h = epoch1_df["mag_h"].to_numpy()
    e1_k = epoch1_df["mag_k"].to_numpy()
    e2_f106 = epoch2_df["mag_f106"].to_numpy()
    e2_f129 = epoch2_df["mag_f129"].to_numpy()
    e2_f158 = epoch2_df["mag_f158"].to_numpy()
    e2_f213 = epoch2_df["mag_f213"].to_numpy()

    def _phot_consistent(i1: int, i2: int) -> bool:
        pairs = (
            (float(e1_j[i1]), float(e2_f129[i2])),
            (float(e1_h[i1]), float(e2_f158[i2])),
            (float(e1_k[i1]), float(e2_f213[i2])),
            (float(e1_j[i1]), float(e2_f106[i2])),
            (float(e1_j[i1]), float(e2_f158[i2])),
            (float(e1_j[i1]), float(e2_f213[i2])),
        )
        for m1, m2 in pairs:
            if math.isfinite(m1) and math.isfinite(m2):
                return abs(m1 - m2) <= max_mag_diff
        return True

    # Keep the closest photometrically consistent Epoch-1 match per orphan Epoch-2 source
    best_by_e2: dict[int, tuple[int, float]] = {}
    for i2, i1, sep_arcsec in zip(
        idx2_all.tolist(), idx1_all.tolist(), sep2d_all.to(u.arcsec).value.tolist(), strict=True
    ):
        if has_stationary_e2[i2] or has_stationary_e1[i1]:
            continue
        if not _phot_consistent(i1, i2):
            continue
        prev = best_by_e2.get(i2)
        if prev is None or sep_arcsec < prev[1]:
            best_by_e2[i2] = (i1, sep_arcsec)

    if not best_by_e2:
        return pl.DataFrame()

    e1_dicts = epoch1_df.to_dicts()
    e2_dicts = epoch2_df.to_dicts()

    rows: list[dict[str, object]] = []
    for i2, (i1, sep_arcsec) in sorted(best_by_e2.items()):
        r1 = e1_dicts[i1]
        r2 = e2_dicts[i2]
        dt = float(r2["epoch_jyear"]) - float(r1["epoch_jyear"])
        if dt < min_dt_yr:
            continue

        sig_ra1 = math.hypot(float(r1["sigma_ra_mas"]), extra_sys_mas)
        sig_dec1 = math.hypot(float(r1["sigma_dec_mas"]), extra_sys_mas)
        pm = compute_two_epoch_proper_motion(
            ra1_deg=float(r1["ra_deg"]),
            dec1_deg=float(r1["dec_deg"]),
            t1_jyear=float(r1["epoch_jyear"]),
            ra2_deg=float(r2["ra_deg"]),
            dec2_deg=float(r2["dec_deg"]),
            t2_jyear=float(r2["epoch_jyear"]),
            sigma_ra1_mas=sig_ra1,
            sigma_dec1_mas=sig_dec1,
            sigma_ra2_mas=float(r2["sigma_ra_mas"]),
            sigma_dec2_mas=float(r2["sigma_dec_mas"]),
        )
        if not math.isfinite(pm.snr_pm) or pm.snr_pm < min_snr_pm:
            continue

        j_mag = float(r2["mag_f129"]) if math.isfinite(float(r2["mag_f129"])) else float(r1["mag_j"])
        h_j = reduced_proper_motion(j_mag, pm.pm_tot_mas_yr)
        color_106_129 = float(r2["mag_f106"]) - float(r2["mag_f129"])
        color_129_158 = float(r2["mag_f129"]) - float(r2["mag_f158"])

        rows.append(
            {
                "roman_id": r2["roman_id"],
                "arch_id": r1["arch_id"],
                "survey": r1["survey"],
                "ra1_deg": float(r1["ra_deg"]),
                "dec1_deg": float(r1["dec_deg"]),
                "epoch1_jyear": float(r1["epoch_jyear"]),
                "ra2_deg": float(r2["ra_deg"]),
                "dec2_deg": float(r2["dec_deg"]),
                "epoch2_jyear": float(r2["epoch_jyear"]),
                "dt_yr": dt,
                "pair_sep_arcsec": sep_arcsec,
                "pm_ra_mas_yr": pm.pm_ra_mas_yr,
                "pm_dec_mas_yr": pm.pm_dec_mas_yr,
                "pm_tot_mas_yr": pm.pm_tot_mas_yr,
                "sigma_pm_ra_mas_yr": pm.sigma_pm_ra_mas_yr,
                "sigma_pm_dec_mas_yr": pm.sigma_pm_dec_mas_yr,
                "snr_pm": pm.snr_pm,
                "mag_f106": float(r2["mag_f106"]),
                "mag_f129": float(r2["mag_f129"]),
                "mag_f158": float(r2["mag_f158"]),
                "color_f106_f129": color_106_129,
                "color_f129_f158": color_129_158,
                "reduced_pm_hj": h_j,
                "stellarity": float(r2["stellarity"]),
                "quality_flag": int(r2["quality_flag"]),
            }
        )

    if not rows:
        return pl.DataFrame()
    return pl.DataFrame(rows).sort("snr_pm", descending=True)


def run_shifted_epoch_null_control(
    epoch1_df: pl.DataFrame,
    epoch2_df: pl.DataFrame,
    *,
    n_observed_movers: int,
    shift_arcsec: float = 30.0,
    max_sep_arcsec: float = 3.5,
    stationary_veto_arcsec: float = 0.12,
    min_dt_yr: float = 5.0,
    min_snr_pm: float = 5.0,
    max_mag_diff: float = 1.5,
    extra_sys_mas: float = 0.0,
) -> NullControlSummary:
    """Shift orphan Epoch-1 coordinates by +/-shift_arcsec in RA and Dec to measure false pairs.

    Stationary sources matched at the unshifted epoch are removed first so the null
    test measures the true background chance-pairing rate among unmatched sources.
    """
    if epoch1_df.is_empty() or epoch2_df.is_empty():
        return NullControlSummary(shift_arcsec, n_observed_movers, (0, 0, 0, 0), 0.0, 0.0)

    c1 = SkyCoord(
        ra=epoch1_df["ra_deg"].to_numpy() * u.deg,
        dec=epoch1_df["dec_deg"].to_numpy() * u.deg,
        frame="icrs",
    )
    c2 = SkyCoord(
        ra=epoch2_df["ra_deg"].to_numpy() * u.deg,
        dec=epoch2_df["dec_deg"].to_numpy() * u.deg,
        frame="icrs",
    )
    _, sep_e1, _ = c1.match_to_catalog_sky(c2)
    _, sep_e2, _ = c2.match_to_catalog_sky(c1)
    orphan_e1 = epoch1_df.filter(pl.Series((sep_e1 >= stationary_veto_arcsec * u.arcsec).tolist()))
    orphan_e2 = epoch2_df.filter(pl.Series((sep_e2 >= stationary_veto_arcsec * u.arcsec).tolist()))

    if orphan_e1.is_empty() or orphan_e2.is_empty():
        return NullControlSummary(shift_arcsec, n_observed_movers, (0, 0, 0, 0), 0.0, 0.0)

    cos_dec = np.clip(np.cos(np.radians(orphan_e1["dec_deg"].to_numpy())), 1e-6, 1.0)
    d_deg = shift_arcsec / 3600.0
    shifts = [
        (d_deg / cos_dec, np.zeros_like(cos_dec)),
        (-d_deg / cos_dec, np.zeros_like(cos_dec)),
        (np.zeros_like(cos_dec), np.full_like(cos_dec, d_deg)),
        (np.zeros_like(cos_dec), np.full_like(cos_dec, -d_deg)),
    ]

    counts: list[int] = []
    for dra, ddec in shifts:
        shifted = orphan_e1.with_columns(
            pl.Series("ra_deg", orphan_e1["ra_deg"].to_numpy() + dra),
            pl.Series("dec_deg", orphan_e1["dec_deg"].to_numpy() + ddec),
        )
        matched = crossmatch_two_epoch(
            shifted,
            orphan_e2,
            max_sep_arcsec=max_sep_arcsec,
            stationary_veto_arcsec=stationary_veto_arcsec,
            min_dt_yr=min_dt_yr,
            min_snr_pm=min_snr_pm,
            max_mag_diff=max_mag_diff,
            extra_sys_mas=extra_sys_mas,
        )
        counts.append(matched.height)

    mean_null = float(np.mean(counts))
    fp_frac = mean_null / max(n_observed_movers, 1)
    return NullControlSummary(
        shift_arcsec=shift_arcsec,
        n_observed_movers=n_observed_movers,
        null_counts_by_shift=(counts[0], counts[1], counts[2], counts[3]),
        mean_null_movers=mean_null,
        false_pairing_fraction=fp_frac,
    )


def match_cpm_hosts(
    movers_df: pl.DataFrame,
    gaia_df: pl.DataFrame,
    *,
    max_proj_sep_au: float = 15_000.0,
    max_chi2_cpm: float = 9.0,
    max_search_arcsec: float = 300.0,
) -> pl.DataFrame:
    """Attach the best co-moving Gaia DR4 host star (if any) to each mover."""
    if movers_df.is_empty():
        return movers_df

    n = movers_df.height
    host_ids: list[str | None] = [None] * n
    host_seps: list[float] = [math.nan] * n
    host_proj_au: list[float] = [math.nan] * n
    host_chi2: list[float] = [math.nan] * n
    host_plx: list[float] = [math.nan] * n

    valid_gaia = (
        gaia_df.filter(
            pl.col("parallax_mas").is_finite()
            & (pl.col("parallax_mas") > 0.5)
            & pl.col("pm_ra_mas_yr").is_finite()
            & pl.col("pm_dec_mas_yr").is_finite()
        )
        if not gaia_df.is_empty()
        else pl.DataFrame()
    )

    if not valid_gaia.is_empty():
        c_mov = SkyCoord(
            ra=movers_df["ra2_deg"].to_numpy() * u.deg,
            dec=movers_df["dec2_deg"].to_numpy() * u.deg,
            frame="icrs",
        )
        c_gaia = SkyCoord(
            ra=valid_gaia["ra_deg"].to_numpy() * u.deg,
            dec=valid_gaia["dec_deg"].to_numpy() * u.deg,
            frame="icrs",
        )
        idx_m, idx_g, sep2d, _ = c_gaia.search_around_sky(c_mov, max_search_arcsec * u.arcsec)
        mov_dicts = movers_df.to_dicts()
        gaia_dicts = valid_gaia.to_dicts()

        for im, ig, sep_arcsec in zip(
            idx_m.tolist(), idx_g.tolist(), sep2d.to(u.arcsec).value.tolist(), strict=True
        ):
            m = mov_dicts[im]
            g = gaia_dicts[ig]
            cand_pm = ProperMotionMeasurement(
                pm_ra_mas_yr=float(m["pm_ra_mas_yr"]),
                pm_dec_mas_yr=float(m["pm_dec_mas_yr"]),
                pm_tot_mas_yr=float(m["pm_tot_mas_yr"]),
                sigma_pm_ra_mas_yr=float(m["sigma_pm_ra_mas_yr"]),
                sigma_pm_dec_mas_yr=float(m["sigma_pm_dec_mas_yr"]),
                snr_pm=float(m["snr_pm"]),
            )
            chi2, proj_au = cpm_chi2_and_projected_au(
                cand=cand_pm,
                host_pm_ra_mas_yr=float(g["pm_ra_mas_yr"]),
                host_pm_dec_mas_yr=float(g["pm_dec_mas_yr"]),
                host_sigma_pm_ra_mas_yr=float(g["sigma_pm_ra_mas_yr"]),
                host_sigma_pm_dec_mas_yr=float(g["sigma_pm_dec_mas_yr"]),
                host_parallax_mas=float(g["parallax_mas"]),
                separation_arcsec=sep_arcsec,
            )
            if (
                math.isfinite(chi2)
                and math.isfinite(proj_au)
                and chi2 <= max_chi2_cpm
                and proj_au <= max_proj_sep_au
                and (math.isnan(host_chi2[im]) or chi2 < host_chi2[im])
            ):
                host_ids[im] = str(g["gaia_source_id"])
                host_seps[im] = sep_arcsec
                host_proj_au[im] = proj_au
                host_chi2[im] = chi2
                host_plx[im] = float(g["parallax_mas"])

    return movers_df.with_columns(
        pl.Series("cpm_host_gaia_id", host_ids, dtype=pl.Utf8),
        pl.Series("cpm_sep_arcsec", host_seps, dtype=pl.Float64),
        pl.Series("cpm_proj_sep_au", host_proj_au, dtype=pl.Float64),
        pl.Series("cpm_chi2", host_chi2, dtype=pl.Float64),
        pl.Series("cpm_host_parallax_mas", host_plx, dtype=pl.Float64),
    )
