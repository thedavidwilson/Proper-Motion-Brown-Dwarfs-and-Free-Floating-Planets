"""Two-epoch proper-motion, reduced-proper-motion, and common-proper-motion utilities."""

from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class ProperMotionMeasurement:
    """Two-epoch tangent-plane proper-motion vector and significance."""

    pm_ra_mas_yr: float
    pm_dec_mas_yr: float
    pm_tot_mas_yr: float
    sigma_pm_ra_mas_yr: float
    sigma_pm_dec_mas_yr: float
    snr_pm: float


def compute_two_epoch_proper_motion(
    *,
    ra1_deg: float,
    dec1_deg: float,
    t1_jyear: float,
    ra2_deg: float,
    dec2_deg: float,
    t2_jyear: float,
    sigma_ra1_mas: float,
    sigma_dec1_mas: float,
    sigma_ra2_mas: float,
    sigma_dec2_mas: float,
) -> ProperMotionMeasurement:
    """Compute tangent-plane proper motion (mas/yr) and SNR between two epochs."""
    dt = t2_jyear - t1_jyear
    if not (math.isfinite(dt) and abs(dt) > 1e-6):
        nan = float("nan")
        return ProperMotionMeasurement(nan, nan, nan, nan, nan, nan)

    # Wrap RA difference into (-180, +180] degrees
    dra_deg = ((ra2_deg - ra1_deg + 180.0) % 360.0) - 180.0
    ddec_deg = dec2_deg - dec1_deg
    mean_dec_rad = math.radians(0.5 * (dec1_deg + dec2_deg))

    dra_mas = dra_deg * 3_600_000.0 * math.cos(mean_dec_rad)
    ddec_mas = ddec_deg * 3_600_000.0

    pm_ra = dra_mas / dt
    pm_dec = ddec_mas / dt
    pm_tot = math.hypot(pm_ra, pm_dec)

    sig_ra = math.hypot(sigma_ra1_mas, sigma_ra2_mas) / abs(dt)
    sig_dec = math.hypot(sigma_dec1_mas, sigma_dec2_mas) / abs(dt)

    if pm_tot <= 0.0 or sig_ra <= 0.0 or sig_dec <= 0.0:
        snr = 0.0 if pm_tot == 0.0 and sig_ra > 0.0 and sig_dec > 0.0 else float("nan")
    else:
        # Directional uncertainty along the proper-motion vector
        var_along = ((pm_ra / pm_tot) * sig_ra) ** 2 + ((pm_dec / pm_tot) * sig_dec) ** 2
        snr = pm_tot / math.sqrt(var_along) if var_along > 0.0 else float("nan")

    return ProperMotionMeasurement(
        pm_ra_mas_yr=pm_ra,
        pm_dec_mas_yr=pm_dec,
        pm_tot_mas_yr=pm_tot,
        sigma_pm_ra_mas_yr=sig_ra,
        sigma_pm_dec_mas_yr=sig_dec,
        snr_pm=snr,
    )


def reduced_proper_motion(mag: float, pm_tot_mas_yr: float) -> float:
    """Compute reduced proper motion H_m = m + 5*log10(mu_arcsec_yr) + 5."""
    if not (math.isfinite(mag) and math.isfinite(pm_tot_mas_yr) and pm_tot_mas_yr > 0.0):
        return float("nan")
    mu_arcsec_yr = pm_tot_mas_yr / 1000.0
    return mag + 5.0 * math.log10(mu_arcsec_yr) + 5.0


def cpm_chi2_and_projected_au(
    *,
    cand: ProperMotionMeasurement,
    host_pm_ra_mas_yr: float,
    host_pm_dec_mas_yr: float,
    host_sigma_pm_ra_mas_yr: float,
    host_sigma_pm_dec_mas_yr: float,
    host_parallax_mas: float,
    separation_arcsec: float,
) -> tuple[float, float]:
    """Return (chi2_cpm, projected_separation_au) against a Gaia DR4 host star."""
    var_ra = cand.sigma_pm_ra_mas_yr**2 + host_sigma_pm_ra_mas_yr**2
    var_dec = cand.sigma_pm_dec_mas_yr**2 + host_sigma_pm_dec_mas_yr**2
    if var_ra <= 0.0 or var_dec <= 0.0 or host_parallax_mas <= 0.0 or separation_arcsec < 0.0:
        return float("nan"), float("nan")
    chi2 = ((cand.pm_ra_mas_yr - host_pm_ra_mas_yr) ** 2) / var_ra + (
        (cand.pm_dec_mas_yr - host_pm_dec_mas_yr) ** 2
    ) / var_dec
    proj_au = separation_arcsec / (host_parallax_mas / 1000.0)
    return chi2, proj_au
