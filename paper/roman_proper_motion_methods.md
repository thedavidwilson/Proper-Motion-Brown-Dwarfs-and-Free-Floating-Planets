# Two-Epoch Proper-Motion Discovery of Cold Brown Dwarfs and Free-Floating Planets with the Nancy Grace Roman Space Telescope and Archival Sky Surveys

**Repository:** `thedavidwilson/Proper-Motion-Brown-Dwarfs-and-Free-Floating-Planets`  
**Version:** `0.2.0`  

---

## Abstract

We present an open-source two-epoch astrometric and photometric pipeline (`pm_ultracool`) designed to identify cold T- and Y-type brown dwarfs, metal-poor halo subdwarfs, isolated free-floating planetary-mass objects (`FFP`, $5\text{–}15\,M_{\mathrm{Jup}}$), and wide common-proper-motion (`CPM`) companions to *Gaia* stars by linking 2010–2020 archival sky surveys (**HST**, **VISTA**, **UKIDSS**, **PS1**, **DECam**) to new `0.11''/pix` near-infrared (`NIR`) catalogs from the **Nancy Grace Roman Space Telescope** Wide Field Instrument (`WFI`). Before computing tangent-plane proper motions, the pipeline ties archival coordinates locally onto the *Roman* ICRS frame using a two-pass sigma-clipped 6-parameter affine model and quantifies empirical background false-pairing via four-direction $\pm 30''$ shifted-epoch null controls. On a synthetic $0.28\text{ deg}^2$ overlap benchmark ($\Delta t = 12.0\text{ yr}$), the pipeline recovers `5 / 5` injected substellar classes (`100%` recall), rejects `3 / 3` injected contaminants, and achieves a `0.00` null false-pairing rate. Across a 36-cell Monte Carlo completeness grid, selection efficiency averages `99.75%` for $\mathrm{F129} \le 24.5$ and $15 \le \mu \le 250\text{ mas yr}^{-1}$. Indexing `s3://stpubdata/roman/public/` identifies `53` public *Roman* programs (`44` with `L4/*_cat.parquet` catalogs, `5` multi-band NIR). Initial live commissioning sweeps against **ESO VISTA VMC DR7** and **VHS DR5** reproduce *Gaia* proper motions on foreground stars to $\chi^2 = 0.23\text{–}6.14$ across a `15.05 yr` baseline, isolate `4` *Gaia*-invisible faint red movers in program `1062`, and demonstrate that matched-band photometric consistency cuts empirical null false pairs by more than `20×`.

---

## 1. Introduction

Isolated substellar objects below the hydrogen-burning limit—cold T and Y dwarfs, ancient metal-poor halo subdwarfs, and free-floating planetary-mass objects—probe both the low-mass cutoff of star formation and dynamical ejection from young planetary systems. Because cold brown dwarfs emit very little optical flux ($G > 23\text{–}28$), ESA *Gaia* cannot detect them beyond the immediate solar neighborhood. Conversely, single-epoch deep NIR imaging confuses methane-bearing T and Y dwarfs with stationary high-redshift ($z \gtrsim 6$) Lyman-break galaxies.

Pairing archival 2010–2020 observations from HST, VISTA, UKIDSS, PS1, and DECam with 2026–2027 *Roman* WFI `L4` catalogs provides a 7-to-16-year baseline that breaks this color degeneracy through proper motion. Over $\Delta t = 12\text{ yr}$ with $\sim 12\text{ mas}$ combined centroid uncertainty, the $5\sigma$ proper-motion floor reaches $\mu \approx 5\text{ mas yr}^{-1}$, enabling volume-limited searches for thin-disk T8 dwarfs out to $\sim 500\text{ pc}$ and halo T subdwarfs beyond $400\text{ pc}$.

---

## 2. Two-Epoch Astrometry, Affine Registration, and Null Controls

### 2.1 Local 6-Parameter Affine Frame Tie

Archival catalogs can carry tens to hundreds of milliarcseconds of local zero-point offset and slight linear scale or rotation residuals relative to *Roman* `L4` astrometry. For each overlap field, `register_local_wcs_frame` matches stationary background stars and galaxies within `0.35''` using `astropy.coordinates.SkyCoord` and fits a two-pass sigma-clipped 6-parameter tangent-plane affine transformation (translation plus linear terms in $\Delta\alpha\cos\delta$ and $\Delta\delta$). The residual Median Absolute Deviation (`MAD`) astrometric floor $\sigma_{\mathrm{sys}}$ is propagated in quadrature into the proper-motion uncertainties:

$$\sigma_{\mu_{\alpha*}} = \frac{\sqrt{\sigma_{\alpha*,1}^2 + \sigma_{\alpha*,2}^2 + \sigma_{\mathrm{sys},\alpha*}^2}}{t_2 - t_1}, \qquad \sigma_{\mu_\delta} = \frac{\sqrt{\sigma_{\delta,1}^2 + \sigma_{\delta,2}^2 + \sigma_{\mathrm{sys},\delta}^2}}{t_2 - t_1}.$$

### 2.2 Two-Way Stationary Veto, Photometric Consistency, and Shifted-Epoch Null Controls

To prevent chance pairings between unrelated stationary galaxies and nearby faint stars, `crossmatch_two_epoch` applies three safeguards before accepting a mover pair within `3.5''`:

1. **Two-way stationary veto (`0.12''`):** Any Epoch-1 or Epoch-2 source that already has a stationary counterpart within `0.12''` is excluded from mover pairing.
2. **Matched-band photometric consistency (`|m_1 - m_2| <= 1.5 mag`):** Pairs must agree in matched archival and *Roman* bands (`(J, F129)`, falling back to `(H, F158)`, `(K_s, F213)`, or `(J, F106)` for single-band commissioning tiles).
3. **Four-direction $\pm 30''$ shifted-epoch null control:** After removing unshifted stationary sources, orphan Epoch-1 coordinates are shifted by $\pm 30''$ in RA and Dec and passed through the identical matcher to measure the empirical false-pairing fraction $f_{\mathrm{FP}} = \bar{N}_{\mathrm{null}} / \max(N_{\mathrm{obs}}, 1)$.

---

## 3. Substellar Color–Kinematic Selection and CPM Companions

Surviving high-significance movers ($\mathrm{SNR} \ge 5$, clean point-source morphology, zero quality flags) are classified in reduced-proper-motion and NIR color space:

$$H_J = J + 5\log_{10}\!\left(\frac{\mu}{1\text{ arcsec yr}^{-1}}\right) + 5.$$

Strong $\mathrm{H}_2\mathrm{O}$, $\mathrm{CH}_4$, and collision-induced $\mathrm{H}_2$ (`CIA`) absorption above $1.3\,\mu\mathrm{m}$ drives T/Y dwarfs and halo subdwarfs to blue $\mathrm{F129}-\mathrm{F158} \le +0.20$ colors, cleanly separating them from warm M-dwarfs ($\mathrm{F129}-\mathrm{F158} > +0.25$). Co-moving wide companions around *Gaia* stars within projected separation $s \le 15{,}000\text{ AU}$ are identified via $\chi^2_{\mathrm{CPM}} \le 9$. Passing candidates are automatically checked against **SIMBAD**, **arXiv**, **Zenodo**, and **Skydex** (`check_candidate_novelty`) and staged for `astrocut` blink-triplet inspection.

---

## 4. Synthetic Injection-Recovery and Completeness Grid

On the deterministic $0.2809\text{ deg}^2$ benchmark field (`ROMAN_WFI_HLWAS_BENCH_01`, `538` sources per epoch, $\Delta t = 12.0\text{ yr}$, injected WCS offset `(+34.0, -21.0) mas`):

* Local registration recovers `(+34.48, -20.66) mas` (`< 0.5 mas` error) from `525` tie sources.
* All `5 / 5` injected substellar classes (T8 dwarf, Y1 dwarf, halo T subdwarf, isolated $8\,M_{\mathrm{Jup}}$ FFP analog, and wide CPM companion at `1,800 AU`) are recovered (`100%` recall).
* All `3 / 3` injected contaminants (stationary $z \sim 7$ dropout, extended flagged artifact, and high-PM warm M-dwarf) are rejected (`0%` leakage), with `[0, 0, 0, 0]` shifted-epoch null pairs.

A 36-cell Monte Carlo completeness grid (`6` magnitudes from `20.5` to `26.2` AB × `6` proper motions from `5` to `450 mas/yr`, `50` trials per cell) yields `99.75%` mean completeness in the core regime ($\mathrm{F129} \le 24.5$, $15 \le \mu \le 250\text{ mas yr}^{-1}$), corresponding to fiducial effective survey volumes per square degree at $\mathrm{F129} = 25.0$ of `12,783 pc³` for thin-disk T8 dwarfs, `6,407 pc³` for halo T subdwarfs, `202.6 pc³` for $8\,M_{\mathrm{Jup}}$ FFPs, and `50.9 pc³` for Y1 dwarfs.

---

## 5. Early *Roman* WFI Commissioning Validation

Automated S3 indexing of `s3://stpubdata/roman/public/` (`scripts/index_roman_overlaps.py`) cataloged `53` public *Roman* programs (`44` with `L4/*_cat.parquet` files and `5` multi-band NIR programs). Initial live sweeps validated the pipeline on real sky data:

1. **Crowded LMC Bar (`prog=1047` × ESO VISTA VMC DR7 × *Gaia*):** `203` tie stars measured a `(-75.53, +8.11) mas` WCS offset, while the $\pm 30''$ null control (`f_FP = 1.15`) empirically flagged LMC crowding confusion and prevented false candidate claims (`0` passed).
2. **High-Latitude Southern Sky (`prog=1060, 1089, 1061, 1062` × ESO VISTA VHS DR5):** Adding matched-band photometric fallback cut null counts by more than `20×` (`37.75 -> 1.75` in `1060`, `51.0 -> 2.0` in `1089`).
3. **Program `1062` Deep-Dive (`F106` + `F062` × VHS DR5 × *Gaia*, $b = -48.4^\circ$):** The 6-parameter affine tie tightened RA residual MAD from `81.93` to `76.51 mas`. On `5` direct *Gaia*-matched foreground stars, two-epoch *Roman* × VHS proper motions over $\Delta t = 15.05\text{ yr}$ independently matched *Gaia* proper motions to $\chi^2 = 0.23\text{–}6.14$. Among the `7` *Gaia* optical-dropout movers vetted with Legacy Survey DR10 cutouts, `4` (`F106 = 20.2–21.1`, $\mu = 21\text{–}33\text{ mas yr}^{-1}$) show confirmed `15.05 yr` VHS baselines, while `3` fainter pairs (`F106 >= 24.8`) were flagged as fallback-epoch VHS noise pairs.

---

## 6. Software Availability and Reproducibility

All code, unit/integration tests (`19` offline tests), verification scripts (`verify.ps1`), completeness grids, and live commissioning sweep outputs are publicly archived in the GitHub repository and packaged for Zenodo DOI archiving (`v0.2.0`). Weekly automated S3 index refreshes and high-latitude sweeps run via GitHub Actions (`.github/workflows/weekly_roman_sweep.yml`).
