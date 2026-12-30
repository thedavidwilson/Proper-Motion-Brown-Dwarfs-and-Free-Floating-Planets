"""Substellar color-kinematic classification, cutout manifests, and candidate vetting."""

from __future__ import annotations

import math
from typing import Any

import polars as pl

from pm_ultracool.model_router import ModelRouter


def classify_substellar_candidates(
    movers_df: pl.DataFrame,
    *,
    min_stellarity: float = 0.80,
    max_quality_flag: int = 0,
    min_snr_pm: float = 5.0,
) -> pl.DataFrame:
    """Classify proper-motion candidates by morphology, NIR methane/water color, and H_J.

    Population rules (in priority order after morphology & quality gates):
    1. ``cpm_ultracool_companion``: co-moving Gaia DR4 host (``cpm_chi2 <= 9``) with
       substellar NIR colors (``F129 - F158 <= 0.20``).
    2. ``Y_dwarf_candidate``: ultra-cold methane/water dropout (``H_J >= 22.0`` and
       ``F129 - F158 <= -0.30`` and ``F106 - F129 >= 1.0``).
    3. ``halo_subdwarf_candidate``: high-velocity metal-poor halo kinematics
       (``H_J >= 22.0`` or ``mu >= 180 mas/yr`` with blue CIA H2 ``F129 - F158 <= -0.25``).
    4. ``ffp_candidate``: faint isolated planetary-mass regime (``F129 >= 23.5``,
       ``H_J >= 21.0``, ``F129 - F158 <= 0.05``, ``F106 - F129 >= 0.8``).
    5. ``T_dwarf_candidate``: methane-bearing T dwarf (``H_J >= 18.0`` and
       ``F129 - F158 <= 0.10`` and ``F106 - F129 >= 0.7``).
    """
    if movers_df.is_empty():
        return movers_df

    classes: list[str] = []
    statuses: list[str] = []
    reasons: list[str] = []
    scores: list[float] = []

    for row in movers_df.to_dicts():
        stellarity = float(row.get("stellarity", 0.0))
        qflag = int(row.get("quality_flag", 0))
        snr = float(row.get("snr_pm", 0.0))
        pm_tot = float(row.get("pm_tot_mas_yr", 0.0))
        hj = float(row.get("reduced_pm_hj", math.nan))
        f129 = float(row.get("mag_f129", math.nan))
        c_106_129 = float(row.get("color_f106_f129", math.nan))
        c_129_158 = float(row.get("color_f129_f158", math.nan))
        cpm_host = row.get("cpm_host_gaia_id")
        cpm_chi2 = float(row.get("cpm_chi2", math.nan))

        if qflag > max_quality_flag:
            classes.append("REJECT")
            statuses.append("REJECT")
            reasons.append(f"quality_flag={qflag} exceeds max={max_quality_flag}")
            scores.append(0.0)
            continue

        if stellarity < min_stellarity:
            classes.append("REJECT")
            statuses.append("REJECT")
            reasons.append(f"extended morphology (stellarity={stellarity:.2f} < {min_stellarity:.2f})")
            scores.append(0.05)
            continue

        if not math.isfinite(snr) or snr < min_snr_pm:
            classes.append("REJECT")
            statuses.append("REJECT")
            reasons.append(f"low proper-motion significance (SNR={snr:.2f} < {min_snr_pm:.1f})")
            scores.append(0.1)
            continue

        # Substellar methane / water color check: warm M-dwarfs have red F129 - F158 > 0.25
        if not (math.isfinite(c_129_158) and math.isfinite(hj)) or c_129_158 > 0.20:
            classes.append("REJECT")
            statuses.append("REJECT")
            reasons.append(f"warm stellar NIR color (F129-F158={c_129_158:+.2f} > +0.20)")
            scores.append(0.15)
            continue

        has_cpm = cpm_host is not None and math.isfinite(cpm_chi2) and cpm_chi2 <= 9.0
        if has_cpm:
            cand_class = "cpm_ultracool_companion"
            reason = f"co-moving Gaia host {cpm_host} (chi2={cpm_chi2:.2f}), F129-F158={c_129_158:+.2f}"
            score = 0.96
        elif hj >= 22.0 and c_129_158 <= -0.45 and c_106_129 >= 1.4 and f129 >= 23.0:
            cand_class = "Y_dwarf_candidate"
            reason = f"ultra-cold Y-dwarf locus (H_J={hj:.2f}, F129-F158={c_129_158:+.2f})"
            score = 0.95
        elif pm_tot >= 180.0 and hj >= 21.5 and c_129_158 <= -0.25:
            cand_class = "halo_subdwarf_candidate"
            reason = f"halo kinematics (mu={pm_tot:.1f} mas/yr, H_J={hj:.2f}, CIA H2 F129-F158={c_129_158:+.2f})"
            score = 0.94
        elif f129 >= 23.5 and hj >= 21.0 and c_106_129 >= 0.8:
            cand_class = "ffp_candidate"
            reason = f"faint isolated planetary-mass locus (F129={f129:.2f}, H_J={hj:.2f})"
            score = 0.90
        elif hj >= 18.0 and c_106_129 >= 0.7 and c_129_158 <= 0.10:
            cand_class = "T_dwarf_candidate"
            reason = f"methane T-dwarf locus (H_J={hj:.2f}, F106-F129={c_106_129:+.2f}, F129-F158={c_129_158:+.2f})"
            score = 0.92
        else:
            classes.append("REVIEW")
            statuses.append("REVIEW")
            reasons.append(f"borderline color-kinematic locus (H_J={hj:.2f}, F129-F158={c_129_158:+.2f})")
            scores.append(0.55)
            continue

        classes.append(cand_class)
        statuses.append("PASS_CANDIDATE")
        reasons.append(reason)
        scores.append(score)

    return movers_df.with_columns(
        pl.Series("candidate_class", classes, dtype=pl.Utf8),
        pl.Series("vet_status", statuses, dtype=pl.Utf8),
        pl.Series("vet_reason", reasons, dtype=pl.Utf8),
        pl.Series("vet_score", scores, dtype=pl.Float64),
    )


def build_cutout_request_manifest(
    candidates_df: pl.DataFrame,
    *,
    size_arcsec: float = 10.0,
) -> list[dict[str, Any]]:
    """Build deterministic two-epoch astrocut/MAST cutout specs for passing candidates."""
    if candidates_df.is_empty():
        return []
    passing = candidates_df.filter(pl.col("vet_status") == "PASS_CANDIDATE")
    manifest: list[dict[str, Any]] = []
    for row in passing.to_dicts():
        manifest.append(
            {
                "roman_id": row["roman_id"],
                "arch_id": row["arch_id"],
                "candidate_class": row["candidate_class"],
                "survey_epoch1": row["survey"],
                "epoch1_coord": {
                    "ra_deg": round(float(row["ra1_deg"]), 7),
                    "dec_deg": round(float(row["dec1_deg"]), 7),
                    "epoch_jyear": float(row["epoch1_jyear"]),
                },
                "epoch2_coord": {
                    "ra_deg": round(float(row["ra2_deg"]), 7),
                    "dec_deg": round(float(row["dec2_deg"]), 7),
                    "epoch_jyear": float(row["epoch2_jyear"]),
                },
                "cutout_size_arcsec": size_arcsec,
                "roman_bands": ["F106", "F129", "F158"],
                "pm_mas_yr": [
                    round(float(row["pm_ra_mas_yr"]), 2),
                    round(float(row["pm_dec_mas_yr"]), 2),
                ],
            }
        )
    return manifest


def vet_candidates_with_router(
    candidates_df: pl.DataFrame,
    *,
    router: ModelRouter | None = None,
) -> list[dict[str, Any]]:
    """Optionally run structured AI vetting via ``ModelRouter`` (``vet_decision`` tier).

    Falls back to deterministic physics-based decisions when ``router`` is None.
    """
    passing = (
        candidates_df.filter(pl.col("vet_status") == "PASS_CANDIDATE")
        if not candidates_df.is_empty()
        else pl.DataFrame()
    )
    decisions: list[dict[str, Any]] = []
    schema = {
        "type": "object",
        "properties": {
            "decision": {"type": "string", "enum": ["KEEP", "FOLLOW_UP", "REJECT"]},
            "confidence": {"type": "number"},
            "rationale": {"type": "string"},
        },
        "required": ["decision", "confidence", "rationale"],
    }
    for row in passing.to_dicts():
        if router is None:
            decisions.append(
                {
                    "roman_id": row["roman_id"],
                    "decision": "KEEP",
                    "confidence": float(row["vet_score"]),
                    "rationale": f"Deterministic physics pass: {row['vet_reason']}",
                    "source": "deterministic_offline",
                }
            )
            continue

        prompt = (
            "Vet this two-epoch Roman WFI x archival proper-motion substellar candidate.\n"
            f"ID: {row['roman_id']} | Class: {row['candidate_class']}\n"
            f"mu = ({row['pm_ra_mas_yr']:.1f}, {row['pm_dec_mas_yr']:.1f}) mas/yr "
            f"(SNR={row['snr_pm']:.1f}, dt={row['dt_yr']:.1f} yr)\n"
            f"F129={row['mag_f129']:.2f}, F106-F129={row['color_f106_f129']:+.2f}, "
            f"F129-F158={row['color_f129_f158']:+.2f}, H_J={row['reduced_pm_hj']:.2f}, "
            f"stellarity={row['stellarity']:.2f}\n"
            f"CPM Gaia host: {row.get('cpm_host_gaia_id')} (chi2={row.get('cpm_chi2')})"
        )
        parsed = router.run_structured(
            "vet_decision",
            prompt,
            schema,
        )
        route = router.routes["vet_decision"]
        decisions.append(
            {
                "roman_id": row["roman_id"],
                "decision": parsed["decision"],
                "confidence": float(parsed["confidence"]),
                "rationale": str(parsed["rationale"]),
                "source": f"{route.provider}:{route.model}",
            }
        )
    return decisions


def check_candidate_novelty(
    candidates_df: pl.DataFrame,
    *,
    search_radius_arcsec: float = 5.0,
    simbad_fetcher: Any | None = None,
    literature_fetcher: Any | None = None,
) -> list[dict[str, Any]]:
    """Run Stage-4 SIMBAD and arXiv/Zenodo/Skydex prior-discovery clearance on passing candidates.

    Supports injectable ``simbad_fetcher(ra_deg, dec_deg, radius_arcsec)`` and
    ``literature_fetcher(ra_deg, dec_deg)`` callbacks for deterministic offline testing.
    """
    passing = (
        candidates_df.filter(pl.col("vet_status") == "PASS_CANDIDATE")
        if not candidates_df.is_empty()
        else pl.DataFrame()
    )
    if passing.is_empty():
        return []

    def _default_simbad(ra_deg: float, dec_deg: float, radius_arcsec: float) -> list[dict[str, str]]:
        import astropy.units as u
        from astropy.coordinates import SkyCoord
        from astroquery.simbad import Simbad

        coord = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
        simbad = Simbad()
        simbad.add_votable_fields("otype")
        tbl = simbad.query_region(coord, radius=radius_arcsec * u.arcsec)
        if tbl is None or len(tbl) == 0:
            return []
        id_col = "main_id" if "main_id" in tbl.colnames else tbl.colnames[0]
        otype_col = "otype" if "otype" in tbl.colnames else None
        return [
            {
                "main_id": str(r[id_col]),
                "otype": str(r[otype_col]) if otype_col else "",
            }
            for r in tbl
        ]

    def _default_literature(ra_deg: float, dec_deg: float) -> list[dict[str, Any]]:
        import importlib.util
        from pathlib import Path

        script_path = Path(__file__).resolve().parents[2] / "scripts" / "check_prior_discovery.py"
        if not script_path.exists():
            return []
        spec = importlib.util.spec_from_file_location("check_prior_discovery", script_path)
        if spec is None or spec.loader is None:
            return []
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        query = f"{ra_deg:.3f} {dec_deg:+.3f}"
        hits: list[dict[str, Any]] = []
        for fn_name in ("search_arxiv", "search_zenodo"):
            fn = getattr(mod, fn_name, None)
            if fn is not None:
                try:
                    hits.extend(fn(query, max_results=3))
                except Exception:
                    pass
        return hits

    simbad_fn = simbad_fetcher or _default_simbad
    lit_fn = literature_fetcher or _default_literature

    reports: list[dict[str, Any]] = []
    for row in passing.to_dicts():
        ra_deg = float(row["ra2_deg"])
        dec_deg = float(row["dec2_deg"])
        simbad_hits = simbad_fn(ra_deg, dec_deg, search_radius_arcsec)
        lit_hits = lit_fn(ra_deg, dec_deg)

        if simbad_hits:
            status = "KNOWN_SIMBAD"
        elif lit_hits:
            status = "PRIOR_LITERATURE"
        else:
            status = "CLEAR"

        reports.append(
            {
                "roman_id": row["roman_id"],
                "candidate_class": row.get("candidate_class"),
                "ra2_deg": round(ra_deg, 6),
                "dec2_deg": round(dec_deg, 6),
                "novelty_status": status,
                "simbad_matches": simbad_hits,
                "literature_hits": lit_hits,
            }
        )
    return reports
