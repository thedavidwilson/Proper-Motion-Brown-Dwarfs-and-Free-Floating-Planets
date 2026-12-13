# Process & Pipeline

[← Back to Project Overview](../README.md) · [Results](results.md) · [The Science](science.md) · [Acronyms](acronyms.md)

---

## 1. Data Sources & Bandwidth-Smart Roman Access

* **Roman WFI Second Epoch (`2026–2027`):** Queries `s3://stpubdata/roman/public/` (AWS Open Data free egress), `_wcs.asdf` footprints (`roman_datamodels`), and `L4/*_cat.parquet` multi-band catalogs (`F087`, `F106`, `F129`, `F158`, `F184`, `F213`) using `polars`, plus targeted `astrocut` cutouts for surviving movers.
* **Archival First Epoch (`2010–2020`):** Cross-matched via `astroquery` TAP/cone queries against **MAST HST (`HSCv3` / `WFC3-IR`)**, **ESO VISTA (`VHS` / `VMC` / `VIDEO`)**, **UKIDSS**, and **NOIRLab DECam (`NSC DR2` / `DELVE` / `Legacy DR10`)**.
* **Benchmark Host Stars:** Cross-matched within projected $s \le 15,000\text{ AU}$ against **ESA *Gaia* DR4** (`gaiadr4.gaia_source`).

## 2. Verification & Null Controls

1. **Local Reference-Frame Tie:** Register archival and *Roman* `L4` catalogs locally onto stationary *Gaia* DR4 / extragalactic reference sources to remove systematic WCS zero-point offsets before computing $\mu$.
2. **Scrambled-Coordinate Null Control:** Shift query coordinates by $\pm 30''$ to measure the empirical false-pairing rate from unrelated faint background galaxies as a function of pair radius and magnitude.
3. **Prior-Discovery Gate:** Run `scripts/check_prior_discovery.py` against **arXiv**, **Zenodo**, and **Skydex** (plus SIMBAD / UltracoolSheet cross-checks) before claiming any new brown dwarf or planetary-mass discovery.
4. **Offline Regression Tests:** Proper-motion, reduced-proper-motion, and CPM significance equations are tested in `tests/` (`uv run pytest -v`).

## 3. Automated AI Model Routing (`model_router.py`)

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

## 4. Reproducibility & Archival Publishing

```powershell
uv sync --all-extras
.\verify.ps1 -PushGitHub
```

Confirmed, peer-reviewed results passing `scripts/check_prior_discovery.py` can be submitted to **Skydex** (`report-astro-discovery`) and/or archived with a DOI on **Zenodo** (`scripts/publish_zenodo.py`).
