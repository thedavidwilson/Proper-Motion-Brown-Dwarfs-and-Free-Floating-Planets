# Detailed Results & Candidate Catalog

[← Back to Project Overview](../README.md) · [Process & Pipeline](process.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

> **Status:** Offline end-to-end synthetic injection-recovery benchmark (`ROMAN_WFI_HLWAS_BENCH_01`, `0.2809 deg²`, $\Delta t = 12.0\text{ yr}$) verified via `python -m pm_ultracool.pipeline --mode benchmark`. Live archival × *Roman* commissioning and Core Community Survey sweeps will append observed fields to `data/` using the same schema and sync assertions.

<!-- sync-assert: data/benchmark_pipeline_summary.json:funnel.stage1_overlap_fields=1 -->
<!-- sync-assert: data/benchmark_pipeline_summary.json:funnel.stage2_high_snr_movers=7 -->
<!-- sync-assert: data/benchmark_pipeline_summary.json:funnel.stage3_substellar_candidates=5 -->
<!-- sync-assert: data/benchmark_pipeline_summary.json:funnel.stage4_vetted_candidates=5 -->
<!-- sync-assert: data/benchmark_pipeline_summary.json:injection_recovery.n_contaminants_passed=0 -->

## 1. Selection Funnel (Offline Injection-Recovery Benchmark)

| Stage | Criteria | Benchmark Count |
| :--- | :--- | :--- |
| 1. Archival × Roman Overlap Fields | HST / VISTA / UKIDSS / DECam fields with $\Delta t \ge 5\text{ yr}$ inside Roman WCS (`0.2809 deg²`) | **1** |
| 2. High-Significance Movers | $\mu / \sigma_\mu \ge 5$, two-way stationary-source veto (`0.12''`), $|J - \mathrm{F129}| \le 1.5\text{ mag}$ | **7** |
| 3. Substellar Color & $H_J$ Cuts | Clean point source (`stellarity >= 0.80`), methane/water NIR locus or *Gaia* DR4 CPM host ($\chi^2_{\mathrm{CPM}} \le 9$) | **5** |
| 4. Vetted & Cutout-Ready | Passing deterministic physics vetting with `astrocut` blink-triplet manifest (`data/benchmark_cutout_manifest.json`) | **5** |

## 2. Astrometric Registration & Shifted-Epoch Null Control

Before measuring proper motions, `register_local_wcs_frame` ties Epoch-1 archival coordinates locally onto the Epoch-2 *Roman* (ICRS) frame using stationary background stars and galaxies, and `run_shifted_epoch_null_control` measures empirical false-pairing across four cardinal $\pm 30''$ shifts of unmatched Epoch-1 sources:

| Diagnostic | Measured Value | Target / Ground Truth |
| :--- | :--- | :--- |
| Local WCS tie sources | `525` | Stationary background stars & galaxies |
| Recovered WCS shift ($\Delta\alpha^*$, $\Delta\delta$) | `(+34.48, -20.66) mas` | Injected `(+34.00, -21.00) mas` (error `< 0.5 mas`) |
| Residual astrometric MAD floor ($\sigma_{\mathrm{sys}}$) | `(13.05, 13.11) mas` | Folded into $\sigma_\mu$ in quadrature |
| $\pm 30''$ shifted-epoch null counts (`+RA, -RA, +Dec, -Dec`) | `[0, 0, 0, 0]` | Mean `0.0`, false-pairing fraction `0.00` |
| Injection-recovery recall / contaminant leakage | `5 / 5` (`100%`) / `0 / 3` (`0%`) | Stationary $z \sim 7$ dropout, extended artifact, and warm M-dwarf all rejected |

## 3. Benchmark Candidate Catalog

Full machine-readable tables are stored in [`data/benchmark_candidates.csv`](../data/benchmark_candidates.csv) and [`data/benchmark_candidates.parquet`](../data/benchmark_candidates.parquet).

| Candidate ID | Survey ($t_1$) | $\mu_{\alpha*}$ (`mas/yr`) | $\mu_\delta$ (`mas/yr`) | $\mathrm{SNR}_\mu$ | $\mathrm{F129}$ | $\mathrm{F129}-\mathrm{F158}$ | $H_J$ | Classification | CPM *Gaia* Host |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | ---: | :--- | :--- |
| `ROMAN_INJ_HALO_TSUBDWARF` | VISTA-VHS | `+181.9` | `-125.0` | `188.8` | `21.95` | `-0.55` | `23.67` | `halo_subdwarf_candidate` | — |
| `ROMAN_INJ_Y1_ULTRACOLD` | HST-WFC3 | `-144.8` | `+92.0` | `146.8` | `23.70` | `-0.65` | `24.87` | `Y_dwarf_candidate` | — |
| `ROMAN_INJ_T8_THINDISK` | VISTA-VIDEO | `+118.1` | `-64.0` | `114.9` | `21.85` | `-0.60` | `22.49` | `T_dwarf_candidate` | — |
| `ROMAN_INJ_CPM_COMPANION` | HST-WFC3 | `+68.6` | `-44.2` | `69.8` | `22.30` | `-0.45` | `21.86` | `cpm_ultracool_companion` | `GAIA4_999900001800` (`1800 AU`, $\chi^2=0.04$) |
| `ROMAN_INJ_FFP_8MJUP` | HST-WFC3 | `+42.1` | `-31.0` | `44.7` | `24.40` | `-0.30` | `22.99` | `ffp_candidate` | — |

## 4. Reduced Proper Motion Diagnostic Diagram

![Reduced Proper Motion Diagram (H_J vs. F129 - F158)](../figures/benchmark_rpm_diagram.svg)

## 5. Selection Completeness & Effective Survey Volume

<!-- sync-assert: data/completeness_grid.json:n_grid_cells=36 -->
<!-- sync-assert: data/completeness_grid.json:mean_completeness_core_regime=0.9975 -->

Monte Carlo injection-recovery across `36` magnitude–proper-motion grid cells (`50` trials per cell, $\Delta t = 12.0\text{ yr}$, `data/completeness_grid.csv`) yields **99.75%** mean completeness in the core regime ($\mathrm{F129} \le 24.5$, $15 \le \mu \le 250\text{ mas yr}^{-1}$), with fiducial effective volumes per square degree at $\mathrm{F129} = 25.0$:

| Population | $M_J$ | $v_{\tan}$ (`km/s`) | $d_{\max}$ (`pc`) | $\mu(d_{\max})$ (`mas/yr`) | Volume (`pc³ / deg²`) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| Thin-disk T8 dwarf | `16.5` | `35` | `501.2` | `14.7` | `12,783.0` |
| Metal-poor halo T subdwarf | `17.0` | `200` | `398.1` | `106.0` | `6,406.7` |
| Isolated $8\,M_{\mathrm{Jup}}$ FFP | `19.5` | `25` | `125.9` | `41.9` | `202.6` |
| Ultra-cold Y1 dwarf | `20.5` | `35` | `79.4` | `92.9` | `50.9` |

![Two-Epoch Selection Completeness Heatmap](../figures/completeness_heatmap.svg)

## 6. Two-Epoch Blink-Triplet Cutout Gallery

All `5` passing benchmark candidates have rendered three-panel blink-triplet SVGs (`Epoch 1`, `Epoch 2`, `Difference`) in `figures/cutouts/` indexed by `figures/cutouts/cutout_gallery_index.json` (`5 / 5` confirmed dipoles). Example (`ROMAN_INJ_Y1_ULTRACOLD`):

![Blink-Triplet Cutout for ROMAN_INJ_Y1_ULTRACOLD](../figures/cutouts/blink_ROMAN_INJ_Y1_ULTRACOLD.svg)

## 7. Live *Roman* S3 Public Index & First Live Field Commissioning Sweep

<!-- sync-assert: data/roman_overlap_index.json:n_programs_indexed=53 -->
<!-- sync-assert: data/roman_overlap_index.json:n_programs_with_l4=44 -->
<!-- sync-assert: data/roman_overlap_index.json:n_multiband_nir_programs=5 -->
<!-- sync-assert: data/live_sweep_summary.json:n_roman_point_sources=2922 -->
<!-- sync-assert: data/live_sweep_summary.json:n_pass_candidates=0 -->

Scanning `s3://stpubdata/roman/public/` via `scripts/index_roman_overlaps.py` indexed **53** public *Roman* programs (**44** with `L4/*_cat.parquet` catalogs, **5** multi-band NIR programs) into [`data/roman_overlap_index.json`](../data/roman_overlap_index.json).

Our first live two-epoch pipeline run (`--mode live`) cross-matched *Roman* program `1047` (`wfi18`, `F106` + `F213` merged, `2,922` point sources at $\alpha = 80.950^\circ, \delta = -69.845^\circ$) against **ESO VISTA VMC DR7** (`5,000` sources via ESO TAP) and **ESA *Gaia*** (`2,000` sources):

| Live Commissioning Diagnostic | Measured Value | Interpretation |
| :--- | :--- | :--- |
| Local WCS tie (`203` stars) | `(-75.53, +8.11) mas` | Real Epoch-1/Epoch-2 frame offset removed before matching |
| Residual astrometric MAD floor | `(74.38, 44.39) mas` | Elevated by dense LMC bar crowding |
| Raw `3.5''` pairs vs. $\pm 30''$ null control | `473` vs. `545.25` mean null (`f_FP = 1.15`) | Empirically flags crowding confusion; prevents false claims |
| Passing substellar candidates | `0` | Zero false discoveries; motivates high-latitude (`|b| > 30°`) multi-band fields |

### High-Latitude Southern Batch Sweep (*Roman* WFI × ESO VISTA VHS DR5)

<!-- sync-assert: data/live_batch_sweep_summary.json:n_fields_attempted=4 -->
<!-- sync-assert: data/live_batch_sweep_summary.json:n_pass_candidates_total=0 -->

Executing `scripts/run_live_batch_sweep.py --max-fields 4 --min-abs-b 25` across four uncrowded Southern commissioning fields (`|b| = 48°–57°`, [`data/live_batch_sweep_summary.json`](../data/live_batch_sweep_summary.json)) with matched-band photometric consistency (`|K_s - F213|`, `|H - F158|`, `|J - F106| <= 1.5 mag`) reduced null background pairs by `>20×` and isolated a `3.25×` moving-source excess in program `1062`:

| Program | Filters | $b$ (`deg`) | *Roman* / VHS Sources | WCS Offset (`mas`) | Observed Movers | Mean $\pm 30''$ Null | $f_{\mathrm{FP}}$ |
| :--- | :--- | ---: | :---: | :---: | ---: | ---: | ---: |
| `1060` | `F213` | `-56.6` | `1,125` / `1,626` | `(-193.7, +117.6)` | `3` | `1.75` | `0.58` |
| `1089` | `F158` | `-51.3` | `1,021` / `1,514` | `(-12.8, -33.0)` | `2` | `2.00` | `1.00` |
| `1061` | `F213` | `-51.1` | `691` / `1,426` | `(-166.1, +56.7)` | `3` | `2.25` | `0.75` |
| `1062` | `F106, F062` | `-48.4` | `772` / `1,121` | `(-113.2, -86.7)` | `13` | `4.00` | `0.31` |

### Program `1062` Affine WCS Deep-Dive & Optical-Dropout Triage

<!-- sync-assert: data/program_1062_summary.json:n_movers=12 -->
<!-- sync-assert: data/program_1062_summary.json:n_gaia_matched_foreground=5 -->
<!-- sync-assert: data/program_1062_summary.json:n_gaia_optical_dropouts=7 -->
<!-- sync-assert: data/program_1062_summary.json:n_cutouts_rendered=6 -->

Running `scripts/inspect_program_1062.py` with the two-pass 6-parameter affine WCS registration (`affine_6param`, `65` tie stars) reduced the RA astrometric residual MAD from `81.93 mas` to `76.51 mas` and separated the **12** surviving high-SNR movers ([`data/program_1062_movers.csv`](../data/program_1062_movers.csv)) into **5** direct *Gaia*-matched foreground stars (whose 15.05-year *Roman* × VHS proper motions reproduce *Gaia* to $\chi^2 = 0.23\text{–}6.14$) and **7** *Gaia* optical-dropout movers, with **6** blink-triplet cutout SVGs rendered in `figures/program_1062/`.

Visual inspection of downloaded Legacy Survey DR10 RGB cutouts (`figures/program_1062/legacy_dr10/`, [`data/program_1062_dropout_vetting.json`](../data/program_1062_dropout_vetting.json)) confirmed that **4** of the 7 dropouts (`59`, `87`, `103`, `108`; `F106 = 20.2–21.1`, $\mu = 21\text{–}33\text{ mas yr}^{-1}$, $\Delta t = 15.05\text{ yr}$) are compact, isolated red point sources invisible to *Gaia*, while **3** fainter pairs (`4629`, `4834`, `1843`) were VHS fallback-epoch noise pairs (now filtered at ingestion via `JMJD IS NOT NULL`). Scaling to **18 WFI detectors** with per-detector affine registration (`data/program_1062_18det/live_batch_sweep_summary.json`) registered `878` tie stars across `12` detectors and reduced median residuals from `(80.1, 122.4) mas` to `(71.6, 100.1) mas`.

## 8. Optional Historical Plate Vetting (POSS-II / UKST)

For brighter nearby late-M/L dwarfs and cool white dwarfs ($I \le 19.5$ or $R \le 20.5$), [`src/pm_bd_ffp/plate_pm_check.py`](../src/pm_bd_ffp/plate_pm_check.py) adds a 30–40 year historical baseline check against POSS-II and UKST $I$/$R$-band plates (cached via `ArchiveQueryCache` for `astroquery.skyview` and SuperCOSMOS VizieR queries) while explicitly skipping ultra-faint Y-dwarf and FFP candidates below photographic plate limits.

| Integrity / Vetting Check | Mechanism | Offline Test Outcome |
| :--- | :--- | :--- |
| Sensitivity Gate | Skips `Y_dwarf_candidate`, `ffp_candidate`, and $I > 19.5, R > 20.5$ | Verified (`SKIPPED_BELOW_PLATE_LIMIT`) |
| Timestamp & Observability Gate | Applies STScI DSS2 UKST `-3.93 min` offset, POSS `±1 day` UT-rollover / `±0.01 hr` truncation checks, and Astropy `AltAz` nighttime/horizon verification | Valid Palomar/UKST nights pass; daytime corrupt headers fail (`FAILED_PLATE_INTEGRITY`) |
| Empirical Passband Gate | Fits $\mathrm{d}(m_{\mathrm{plate}} - G) / \mathrm{d}(BP - RP)$ on *Gaia* field stars (`I`, `R`, `B`) | Confirms true `I`/`R` plates; rejects mislabelled blue plates claiming `I`-band |
| Two-Position Motion Verdict | Back-propagates modern coordinates to exact 1980s–1990s plate epoch | Separates `CONFIRMED_HIGH_PM` from `REJECT_STATIONARY_BLEND` |
