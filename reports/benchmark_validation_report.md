# Benchmark Validation Report: `pm_ultracool` Two-Epoch Pipeline

**Field:** `ROMAN_WFI_HLWAS_BENCH_01` (`0.2809 deg²`, $\Delta t = 12.0\text{ yr}$, seed `20261229`)  
**Pipeline Entrypoint:** `uv run python -m pm_ultracool.pipeline --mode benchmark --out-dir data --figures-dir figures`  
**Primary Artifacts:** `data/benchmark_pipeline_summary.json`, `data/benchmark_candidates.csv`, `data/benchmark_candidates.parquet`, `data/benchmark_cutout_manifest.json`, `figures/benchmark_rpm_diagram.svg`

---

## 1. Executive Summary

The end-to-end two-epoch proper-motion pipeline was validated on a deterministic synthetic overlap field modeled on a single Nancy Grace Roman Space Telescope Wide Field Instrument (`WFI`) pointing paired with 12-year archival VISTA/HST catalogs and ESA *Gaia* DR4 reference stars. All four pipeline stages—local WCS frame registration, two-epoch cross-matching with two-way stationary-source veto and $\pm 30''$ shifted-epoch null controls, *Gaia* DR4 common-proper-motion (`CPM`) host matching, and substellar color–kinematic classification—passed with **100% recall (`5 / 5`)**, **0% contaminant leakage (`0 / 3`)**, and **0.00 empirical false-pairing fraction**.

## 2. Astrometric Calibration & Null-Control Audit

* **Systematic WCS Offset Recovery:** A known Epoch-1 systematic frame offset of `(+34.00, -21.00) mas` was injected across all `538` Epoch-1 sources. Using `525` stationary background stars and galaxies, `register_local_wcs_frame` recovered `(+34.48, -20.66) mas` (`< 0.5 mas` residual bias) and measured a sigma-clipped MAD astrometric floor of `(13.05, 13.11) mas`, which was propagated in quadrature into $\sigma_\mu$.
* **Shifted-Epoch Null Control:** After removing unshifted stationary pairs (`0.12''` two-way veto), shifting orphan Epoch-1 positions by $\pm 30''$ in `+RA`, `-RA`, `+Dec`, and `-Dec` produced `[0, 0, 0, 0]` false pairs (`mean_null_movers = 0.0`, `false_pairing_fraction = 0.00`).

## 3. Injection-Recovery & Contaminant Rejection

| Target / Contaminant | Injected Population | Pipeline Outcome | Diagnostic Notes |
| :--- | :--- | :--- | :--- |
| `ROMAN_INJ_HALO_TSUBDWARF` | Metal-poor halo T subdwarf | **Recovered** (`halo_subdwarf_candidate`) | $\mu = 220.7\text{ mas yr}^{-1}$, $H_J = 23.67$, $\mathrm{F129}-\mathrm{F158} = -0.55$ |
| `ROMAN_INJ_Y1_ULTRACOLD` | Ultra-cold Y1 brown dwarf | **Recovered** (`Y_dwarf_candidate`) | $\mu = 171.6\text{ mas yr}^{-1}$, $H_J = 24.87$, $\mathrm{F129}-\mathrm{F158} = -0.65$ |
| `ROMAN_INJ_T8_THINDISK` | Thin-disk T8 brown dwarf | **Recovered** (`T_dwarf_candidate`) | $\mu = 134.3\text{ mas yr}^{-1}$, $H_J = 22.49$, $\mathrm{F106}-\mathrm{F129} = +1.25$ |
| `ROMAN_INJ_CPM_COMPANION` | Wide CPM ultracool companion | **Recovered** (`cpm_ultracool_companion`) | Matched `GAIA4_999900001800` at $1800.5\text{ AU}$ ($\chi^2_{\mathrm{CPM}} = 0.04$) |
| `ROMAN_INJ_FFP_8MJUP` | Isolated $8\,M_{\mathrm{Jup}}$ FFP analog | **Recovered** (`ffp_candidate`) | $\mathrm{F129} = 24.40$, $H_J = 22.99$, $\mathrm{SNR}_\mu = 44.7$ |
| `ROMAN_CONTAM_Z7_DROPOUT` | Stationary $z \sim 7$ Lyman-break galaxy | **Rejected** (Stage 2) | Eliminated by two-way `0.12''` stationary veto |
| `ROMAN_CONTAM_EXTENDED_ARTIFACT` | Extended / flagged artifact (`dq=4`) | **Rejected** (Stage 3) | Eliminated by `quality_flag` & `stellarity` gate |
| `ROMAN_CONTAM_WARM_MDWARF` | High-PM warm M-dwarf | **Rejected** (Stage 3) | Eliminated by warm NIR color ($\mathrm{F129}-\mathrm{F158} = +0.65$) |

## 4. Next Steps for Live Survey Execution

1. Run `uv run python -m pm_ultracool.pipeline --mode s3-probe` to enumerate newly released *Roman* WFI `L4/*_cat.parquet` tiles on `s3://stpubdata/roman/public/`.
2. Pair each public *Roman* tile with archival Epoch-1 VISTA/HST/UKIDSS/DECam catalogs via `--mode local` and execute `scripts/check_prior_discovery.py` on every passing candidate prior to Skydex submission.
