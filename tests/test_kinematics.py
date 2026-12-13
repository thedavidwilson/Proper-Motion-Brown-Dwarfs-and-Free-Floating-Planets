"""Offline unit tests for pm_ultracool.kinematics."""

from __future__ import annotations

import math

from pm_ultracool.kinematics import (
    compute_two_epoch_proper_motion,
    cpm_chi2_and_projected_au,
    reduced_proper_motion,
)


def test_two_epoch_proper_motion_and_ra_cosdec() -> None:
    # 10-year baseline at Dec = 60 deg (cos Dec = 0.5): +2 arcsec raw RA shift -> +1000 mas true sky -> 100 mas/yr
    res = compute_two_epoch_proper_motion(
        ra1_deg=150.0,
        dec1_deg=60.0,
        t1_jyear=2016.0,
        ra2_deg=150.0 + (2.0 / 3600.0),
        dec2_deg=60.0 - (1.0 / 3600.0),
        t2_jyear=2026.0,
        sigma_ra1_mas=6.0,
        sigma_dec1_mas=6.0,
        sigma_ra2_mas=8.0,
        sigma_dec2_mas=8.0,
    )
    assert math.isclose(res.pm_ra_mas_yr, 100.0, rel_tol=1e-5)
    assert math.isclose(res.pm_dec_mas_yr, -100.0, rel_tol=1e-5)
    assert math.isclose(res.sigma_pm_ra_mas_yr, 1.0, rel_tol=1e-9)
    assert res.snr_pm > 100.0


def test_reduced_proper_motion_identity() -> None:
    # At mu = 100 mas/yr = 0.1 arcsec/yr, 5*log10(0.1) + 5 = 0 -> H_J == J
    assert math.isclose(reduced_proper_motion(22.5, 100.0), 22.5, abs_tol=1e-12)
    assert math.isnan(reduced_proper_motion(22.5, 0.0))


def test_cpm_chi2_and_projected_separation() -> None:
    cand = compute_two_epoch_proper_motion(
        ra1_deg=10.0,
        dec1_deg=0.0,
        t1_jyear=2016.0,
        ra2_deg=10.0 + (0.5 / 3600.0),
        dec2_deg=0.0,
        t2_jyear=2026.0,
        sigma_ra1_mas=6.0,
        sigma_dec1_mas=6.0,
        sigma_ra2_mas=8.0,
        sigma_dec2_mas=8.0,
    )
    chi2, proj_au = cpm_chi2_and_projected_au(
        cand=cand,
        host_pm_ra_mas_yr=50.5,
        host_pm_dec_mas_yr=0.0,
        host_sigma_pm_ra_mas_yr=0.1,
        host_sigma_pm_dec_mas_yr=0.1,
        host_parallax_mas=20.0,  # 50 pc
        separation_arcsec=15.0,  # 750 AU
    )
    assert chi2 < 1.0
    assert math.isclose(proj_au, 750.0, rel_tol=1e-9)
