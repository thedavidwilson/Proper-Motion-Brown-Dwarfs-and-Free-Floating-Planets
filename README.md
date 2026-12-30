# Proper-Motion Brown Dwarfs & Free-Floating Planets in *Roman* WFI × Archival Surveys

An astronomy research project searching for cold **T- and Y-type brown dwarfs**, metal-poor **halo L/T subdwarfs**, **free-floating planetary-mass objects** ($5\text{–}15\,M_{\mathrm{Jup}}$), and **wide ultracool companions** to *Gaia* DR4 stars by linking 7-to-16-year archival sky surveys (**HST**, **VISTA**, **UKIDSS**, **DECam**) to new `0.11''`-resolution near-infrared catalogs from the **Nancy Grace Roman Space Telescope**.

---

## Why This Matters (Plain-English Summary)

Between the smallest hydrogen-fusing red dwarf stars and giant planets like Jupiter lies a population of cool, dim substellar worlds: **brown dwarfs** and **free-floating planetary-mass objects** wandering interstellar space without a host star. Measuring how many of these objects exist—especially ancient, metal-poor halo brown dwarfs and isolated planetary-mass objects—tests whether star-formation clouds can collapse directly into planet-sized bodies or whether most rogue planets were ejected from young planetary systems.

Finding them outside a handful of nearby star-forming regions has been difficult for two reasons:
1. **Optical invisibility:** Cold T and Y dwarfs emit almost no visible light ($G > 23\text{–}28$), making them invisible to **ESA *Gaia***.
2. **Infrared crowding and extragalactic impostors:** All-sky mid-infrared surveys like *WISE* have a broad `6''` beam that blends faint sources in crowded fields, while deep single-epoch infrared images confuse cold brown dwarfs (whose methane and water absorption carve sharp near-infrared color drops) with distant high-redshift galaxies ($z \gtrsim 6$).

**Proper motion** breaks that degeneracy cleanly: a distant galaxy stands completely still on the sky, whereas a nearby brown dwarf or rogue planet drifts by tens to hundreds of milliarcseconds per year. By pairing 2010–2020 archival exposures from **HST**, **VISTA**, **UKIDSS**, and **NOIRLab DECam** with 2026–2027 **Nancy Grace Roman Space Telescope** Wide Field Instrument (`WFI`, `AB ~ 26–27`, `0.11''/pix`) catalogs, we obtain a **7-to-16-year baseline** that isolates moving substellar objects and co-moving wide companions (`500–10,000 AU`) around *Gaia* DR4 stars.

---

## Current Results

<!-- sync-assert: data/benchmark_pipeline_summary.json:funnel.stage1_overlap_fields=1 -->
<!-- sync-assert: data/benchmark_pipeline_summary.json:funnel.stage3_substellar_candidates=5 -->
<!-- sync-assert: data/benchmark_pipeline_summary.json:injection_recovery.n_contaminants_passed=0 -->

> *End-to-end ingestion, local WCS registration, two-epoch cross-matching, shifted-epoch null control, Gaia DR4 CPM matching, and candidate vetting are verified on an offline injection-recovery benchmark (`ROMAN_WFI_HLWAS_BENCH_01`). Live commissioning and Core Community Survey sweeps will append observed fields using the same CLI and sync assertions.*

* **Benchmark overlap field validated:** `1` synthetic *Roman* WFI × VISTA/HST field (`0.2809 deg²`, `538` sources per epoch, $\Delta t = 12.0\text{ yr}$), recovering the injected `(+34, -21) mas` WCS offset to `< 0.5 mas`
* **Injection-recovery & completeness:** `5 / 5` substellar targets recovered (`100%` recall), `0 / 3` contaminants passed, `0.00` null false-pairing rate, and `99.75%` core-regime completeness across `36` Monte Carlo cells (see [Results](docs/results.md))
* **Live *Roman* S3 index & commissioning sweeps:** `53` public *Roman* programs indexed (`44` with `L4/*_cat.parquet`, `5` multi-band NIR); `5` live commissioning fields swept against **ESO VISTA VMC DR7** and **VHS DR5** (`3.25×` moving-source excess over null in high-latitude program `1062`, `0` false substellar claims)
* **Verification status:** Run `.\verify.ps1 -StrictAcronyms -StrictSync` locally to execute all 18 unit/integration tests, ruff lint, acronym checks, catalog-to-docs sync checks, prose scanning, and deterministic peer-review checks (`0` static red flags, `0` reinvented-wheel flags).

---

## Quick Start

```powershell
uv sync --all-extras
uv run python -m pm_ultracool.pipeline --mode benchmark --out-dir data --figures-dir figures
.\verify.ps1
```

---

## Explore the Project

* **[Detailed Results & Candidate Catalog](docs/results.md)** — Proper-motion vectors, reduced proper motions ($H_J$), near-infrared colors, common-proper-motion *Gaia* DR4 host matches, and diagnostic RPM diagram.
* **[Process & Pipeline](docs/process.md)** — Roman `L4/*_cat.parquet` S3 ingestion, local WCS registration, archival HST/VISTA/DECam cross-matching, shifted-epoch null controls, and `src/pm_ultracool/model_router.py` vetting.
* **[The Science](docs/science.md)** — Methane/water near-infrared colors, reduced-proper-motion diagrams, halo vs. thin-disk kinematics, and wide-binary binding energies.
* **[Validation Report](reports/benchmark_validation_report.md)** — Reproducible offline benchmark audit, astrometric error budget, and verification suite results.
* **[Acronyms & Glossary](docs/acronyms.md)** — Alphabetical guide to every astronomy, survey, and software acronym used in this repository.
* **Skydex Submissions** — *None yet* (author index: [`skydex.org/u/thedavidwilson`](https://skydex.org/u/thedavidwilson)).
