# Process & Pipeline

[← Back to Project Overview](../README.md) · [Results](results.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

## 1. Data Sources & Bandwidth-Smart Roman Access

* **Roman WFI Second Epoch (`2026–2027`):** `src/pm_ultracool/ingestion.py` queries `s3://stpubdata/roman/public/` via anonymous HTTPS S3 listing (`list_roman_public_catalogs`) and loads `L4/*_cat.parquet` multi-band catalogs (`F087`, `F106`, `F129`, `F158`, `F184`, `F213`) with `polars` column pushdown (`load_roman_l4_catalog`), normalizing standard STScI column aliases automatically.
* **Archival First Epoch (`2010–2020`):** Cross-matched via cached `astroquery` TAP/cone queries (`ArchiveQueryCache` in `src/pm_ultracool/archive_cache.py`) against **MAST HST (`HSCv3` / `WFC3-IR`)**, **ESO VISTA (`VHS` / `VMC` / `VIDEO`)**, **UKIDSS**, and **NOIRLab DECam (`NSC DR2` / `DELVE` / `Legacy DR10`)**.
* **Benchmark Host Stars:** `query_gaia_dr4_cone` queries **ESA *Gaia*** TAP for astrometric reference and co-moving host stars within projected separation $s \le 15,000\text{ AU}$.

## 2. Core Pipeline Architecture (`src/pm_ultracool/`)

| Module | Primary Entrypoints | Role |
| :--- | :--- | :--- |
| `ingestion.py` | `list_roman_public_catalogs`, `load_roman_l4_catalog`, `merge_roman_bands`, `query_archival_cone`, `query_gaia_dr4_cone`, `generate_synthetic_overlap_field` | Public S3 program/L4 discovery, STScI Parquet normalization, multi-band merging, ESO/MAST/Gaia cone queries, and synthetic injection |
| `crossmatch.py` | `register_local_wcs_frame`, `crossmatch_two_epoch`, `run_shifted_epoch_null_control`, `match_cpm_hosts` | Sigma-clipped local WCS frame tie, `astropy.coordinates.SkyCoord` two-epoch matching, four-direction $\pm 30''$ null control, and Gaia CPM companion matching |
| `kinematics.py` | `compute_two_epoch_proper_motion`, `reduced_proper_motion`, `cpm_chi2_and_projected_au` | Tangent-plane proper motion with $\cos\bar{\delta}$ correction, reduced proper motion $H_J$, and CPM $\chi^2$ |
| `vetting.py` | `classify_substellar_candidates`, `build_cutout_request_manifest`, `vet_candidates_with_router`, `check_candidate_novelty` | Morphology, NIR methane/water color, and $H_J$ classification, `astrocut` manifests, `ModelRouter` vetting, and SIMBAD/arXiv/Zenodo novelty checks |
| `cutouts.py` | `render_blink_triplet_svg`, `fetch_live_roman_cutout`, `generate_cutout_gallery` | Three-panel blink-triplet SVG rendering, `astrocut.asdf_cut` live stamp extraction, and gallery vetting |
| `completeness.py` | `run_completeness_grid`, `render_completeness_heatmap_svg` | Monte Carlo $C(\mathrm{F129}, \mu)$ completeness grid, effective survey volume per $\mathrm{deg}^2$, and heatmap SVG |
| `pipeline.py` | `run_benchmark_pipeline`, `run_local_parquet_pipeline`, CLI `python -m pm_ultracool.pipeline` | End-to-end runner (`benchmark`, `local`, `live`, `s3-probe`, `cutouts`, `completeness`) |

## 3. Verification & Null Controls

1. **Local Reference-Frame Tie:** Register archival and *Roman* `L4` catalogs locally onto stationary *Gaia* / extragalactic reference sources via sigma-clipped median/MAD offsets, folding the residual astrometric floor $\sigma_{\mathrm{sys}}$ into $\sigma_\mu$ in quadrature.
2. **Two-Way Stationary Veto & Photometric Consistency:** Reject any Epoch-1 or Epoch-2 source with a stationary counterpart within `0.12''` and require $|J - \mathrm{F129}| \le 1.5\text{ mag}$ before computing $\mu$.
3. **Scrambled-Coordinate Null Control:** Remove unshifted stationary pairs, shift orphan Epoch-1 coordinates by $\pm 30''$ in four cardinal directions, and re-run the exact mover matcher to measure the empirical false-pairing fraction.
4. **Prior-Discovery Gate:** Run `scripts/check_prior_discovery.py` against **arXiv**, **Zenodo**, and **Skydex** (plus SIMBAD / UltracoolSheet cross-checks) before claiming any new brown dwarf or planetary-mass discovery.
5. **Offline Regression Tests:** All kinematic equations, WCS registration, null controls, CPM matching, classification, and end-to-end artifact generation are tested in `tests/` (`uv run pytest -v`).

## 4. Automated AI Model Routing (`model_router.py`)

Each pipeline stage routes through `ModelRouter` with persistent SQLite caching (`data/.llm_cache.sqlite`):

| Pipeline Task | Router Tier | Default Model | Purpose |
| :--- | :--- | :--- | :--- |
| Boilerplate & formatting | `local_draft` | `gemma-4-26b-a4b-it` (Ollama) | Zero-cost local acronym/table drafts |
| Bulk catalog triage | `batch_triage` | `gemini-3.5-flash-lite` | Fast tabular filtering & Batch API jobs |
| Multi-epoch blink vetting | `vet_decision` | `gemini-decision-1` | Rejecting cosmic rays, persistence, & galaxy pairs |
| Cutout / grism similarity | `embed_multimodal` | `gemini-embedding-2` | Morphological & spectral anomaly clustering |
| Ultracool archival dossiers | `research_synth` | `gemini-4-argon` | Cross-survey photometry synthesis |
| Complex synthesis & drafting | `deep_synth` | `gemini-4-neon` | Multi-step scientific synthesis |
| Math & systematics audit | `deep_audit` | `gemini-4-carbon` | Astrometric error floors & final verification |
| Independent second referee | `external_referee` | Claude / GPT (optional) | Cross-provider methodology critique |

## 5. Running the Pipeline & Reproducibility

```powershell
# Offline synthetic injection-recovery benchmark
uv run python -m pm_ultracool.pipeline --mode benchmark --out-dir data --figures-dir figures

# Local Epoch-1 & Roman L4 Parquet pair
uv run python -m pm_ultracool.pipeline --mode local --epoch1 data/e1.parquet --epoch2 data/roman_l4.parquet

# Probe public Roman L4 catalog keys on s3://stpubdata/roman/public/
uv run python -m pm_ultracool.pipeline --mode s3-probe

# Full deterministic verification suite
.\verify.ps1
```

Confirmed, peer-reviewed results passing `scripts/check_prior_discovery.py` can be submitted to **Skydex** (`report-astro-discovery`) and/or archived with a DOI on **Zenodo** (`scripts/publish_zenodo.py`).
