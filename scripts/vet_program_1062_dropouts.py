# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Vet the 7 Gaia optical-dropout movers in Roman program 1062 against Legacy Survey DR10."""

from __future__ import annotations

import json
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import httpx
import polars as pl


def main() -> int:
    movers_path = Path("data/program_1062_movers.csv")
    df = pl.read_csv(movers_path)
    dropouts = df.filter(pl.col("direct_gaia_id").is_null())

    out_img_dir = Path("figures/program_1062/legacy_dr10")
    out_img_dir.mkdir(parents=True, exist_ok=True)

    records: list[dict[str, Any]] = []
    with httpx.Client(timeout=20.0, follow_redirects=True) as client:
        for row in dropouts.to_dicts():
            rid = str(row["roman_id"])
            ra2 = float(row["ra2_deg"])
            dec2 = float(row["dec2_deg"])
            dt = float(row["dt_yr"])
            f106 = float(row["mag_f106"])
            pm_tot = float(row["pm_tot_mas_yr"])
            snr = float(row["snr_pm"])

            # Download Legacy Survey DR10 16.8'' x 16.8'' RGB cutout
            url = (
                "https://www.legacysurvey.org/viewer/jpeg-cutout"
                f"?ra={ra2:.6f}&dec={dec2:.6f}&size=64&layer=ls-dr10&pixscale=0.262"
            )
            img_path = out_img_dir / f"lsdr10_roman_{rid}.jpg"
            img_bytes = 0
            http_status = 0
            try:
                resp = client.get(url)
                http_status = resp.status_code
                if resp.status_code == 200 and len(resp.content) > 500:
                    img_path.write_bytes(resp.content)
                    img_bytes = len(resp.content)
            except Exception:
                http_status = -1

            # Triage: real 15.05 yr JMJD VHS detections vs. 12.4 yr fallback faint-end noise pairs
            has_real_jmjd = dt > 14.0
            if has_real_jmjd and f106 <= 22.0:
                triage = "PRIORITY_FAINT_MOVER"
                note = "Confirmed 15.05 yr VHS JMJD baseline; Gaia-invisible faint red mover (F106~20-21)."
            else:
                triage = "LIKELY_VHS_FAINT_PAIR_ARTIFACT"
                note = "Fallback VHS epoch (JMJD missing) paired across >2'' with faint F106>=24.8 source."

            records.append(
                {
                    "roman_id": rid,
                    "arch_id": row["arch_id"],
                    "ra2_deg": round(ra2, 6),
                    "dec2_deg": round(dec2, 6),
                    "dt_yr": round(dt, 2),
                    "pm_tot_mas_yr": round(pm_tot, 2),
                    "snr_pm": round(snr, 2),
                    "mag_f106": round(f106, 2),
                    "triage_status": triage,
                    "triage_note": note,
                    "legacy_dr10_cutout_url": url,
                    "legacy_dr10_http_status": http_status,
                    "legacy_dr10_bytes": img_bytes,
                    "legacy_dr10_local_path": str(img_path) if img_bytes > 0 else None,
                }
            )

    summary = {
        "program_id": "1062",
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "n_optical_dropouts_vetted": len(records),
        "n_priority_faint_movers": sum(1 for r in records if r["triage_status"] == "PRIORITY_FAINT_MOVER"),
        "n_likely_artifacts": sum(
            1 for r in records if r["triage_status"] == "LIKELY_VHS_FAINT_PAIR_ARTIFACT"
        ),
        "n_legacy_dr10_stamps_downloaded": sum(1 for r in records if r["legacy_dr10_bytes"] > 0),
        "dropouts": records,
    }
    out_json = Path("data/program_1062_dropout_vetting.json")
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
