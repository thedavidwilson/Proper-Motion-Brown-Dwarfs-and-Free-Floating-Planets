# /// script
# requires-python = ">=3.11"
# dependencies = []
# ///
"""Index public Roman WFI programs on s3://stpubdata/roman/public/ by filter & sky footprint.

Enumerates all public program IDs, discovers available L4/*_cat.parquet filters,
reads the smallest catalog per program to determine median (RA, Dec) and galactic
latitude, and tags likely archival Epoch-1 survey overlaps (VISTA VMC/VHS, UKIDSS,
DECam NSC/DELVE, HST HSCv3).
"""

from __future__ import annotations

import argparse
import io
import json
import re
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import astropy.units as u
import httpx
import polars as pl
from astropy.coordinates import SkyCoord

ROMAN_S3_HTTPS_ROOT = "https://stpubdata.s3.amazonaws.com"
ROMAN_PUBLIC_PREFIX = "roman/public/"
S3_NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
FILTER_RE = re.compile(r"_(f062|f087|f106|f129|f146|f158|f184|f213)_", re.IGNORECASE)
SUBSET_NIR_FILTERS = frozenset({"F087", "F106", "F129", "F158", "F184", "F213"})


def list_all_public_programs(timeout_s: float = 20.0) -> list[str]:
    """Enumerate all public Roman program IDs using paginated S3 ListObjectsV2."""
    programs: list[str] = []
    continuation_token: str | None = None
    with httpx.Client(timeout=timeout_s, follow_redirects=True) as client:
        while True:
            params: dict[str, str] = {
                "list-type": "2",
                "prefix": ROMAN_PUBLIC_PREFIX,
                "delimiter": "/",
                "max-keys": "1000",
            }
            if continuation_token:
                params["continuation-token"] = continuation_token
            resp = client.get(f"{ROMAN_S3_HTTPS_ROOT}/", params=params)
            resp.raise_for_status()
            root = ET.fromstring(resp.text)
            for cp in root.findall(".//s3:CommonPrefixes/s3:Prefix", S3_NS):
                if cp.text:
                    prog = cp.text.rstrip("/").split("/")[-1]
                    if prog:
                        programs.append(prog)
            is_truncated = root.findtext("s3:IsTruncated", default="false", namespaces=S3_NS)
            if is_truncated.lower() != "true":
                break
            continuation_token = root.findtext(
                "s3:NextContinuationToken", default="", namespaces=S3_NS
            )
            if not continuation_token:
                break
    return sorted(set(programs))


def infer_archival_overlaps(ra_deg: float, dec_deg: float, gal_b_deg: float) -> list[str]:
    """Tag archival Epoch-1 surveys whose footprints cover (ra_deg, dec_deg)."""
    overlaps: list[str] = []
    # VISTA VMC covers LMC (RA 65..95, Dec -75..-64) and SMC (RA 5..22, Dec -76..-70)
    if (65.0 <= ra_deg <= 95.0 and -75.0 <= dec_deg <= -64.0) or (
        5.0 <= ra_deg <= 22.0 and -76.0 <= dec_deg <= -70.0
    ):
        overlaps.append("VMC")
    if dec_deg <= 0.0:
        overlaps.append("VHS")
    if dec_deg <= 30.0:
        overlaps.append("NSC")
    if -2.0 <= dec_deg <= 30.0 and abs(gal_b_deg) >= 20.0:
        overlaps.append("UKIDSS")
    # HST HSCv3 is pointed all-sky
    overlaps.append("HSCv3")
    return overlaps


def inspect_program(prog: str, *, max_l4_keys: int = 250, timeout_s: float = 25.0) -> dict[str, Any]:
    """Inspect one Roman program's L4 catalogs, filter inventory, and median sky position."""
    with httpx.Client(timeout=timeout_s, follow_redirects=True) as client:
        resp = client.get(
            f"{ROMAN_S3_HTTPS_ROOT}/",
            params={
                "list-type": "2",
                "prefix": f"{ROMAN_PUBLIC_PREFIX}{prog}/L4/",
                "max-keys": str(max_l4_keys),
            },
        )
        resp.raise_for_status()
        root = ET.fromstring(resp.text)

        cat_entries: list[dict[str, Any]] = []
        for item in root.findall("s3:Contents", S3_NS):
            key = item.findtext("s3:Key", default="", namespaces=S3_NS)
            if not key.endswith("_cat.parquet"):
                continue
            size = int(item.findtext("s3:Size", default="0", namespaces=S3_NS))
            m = FILTER_RE.search(key)
            filt = m.group(1).upper() if m else "MULTI"
            cat_entries.append({"key": key, "filter": filt, "size_bytes": size})

        if not cat_entries:
            return {
                "program_id": prog,
                "n_l4_catalogs_sampled": 0,
                "filters": [],
                "nir_filters": [],
                "ra_deg": None,
                "dec_deg": None,
                "gal_b_deg": None,
                "likely_archival_surveys": [],
                "sample_catalogs_by_filter": {},
            }

        filters = sorted({c["filter"] for c in cat_entries})
        nir_filters = sorted(f for f in filters if f in SUBSET_NIR_FILTERS)

        # Pick smallest catalog per filter for fast multi-band access
        by_filter: dict[str, dict[str, Any]] = {}
        for c in cat_entries:
            prev = by_filter.get(c["filter"])
            if prev is None or c["size_bytes"] < prev["size_bytes"]:
                by_filter[c["filter"]] = c

        # Read the smallest overall catalog (under 15 MB) to extract sky coordinates
        smallest = min(cat_entries, key=lambda c: c["size_bytes"])
        ra_med: float | None = None
        dec_med: float | None = None
        gal_b: float | None = None
        n_sources: int | None = None

        if smallest["size_bytes"] <= 20_000_000:
            r_pq = client.get(f"{ROMAN_S3_HTTPS_ROOT}/{smallest['key']}")
            r_pq.raise_for_status()
            df = pl.read_parquet(io.BytesIO(r_pq.content), columns=["ra", "dec"]).drop_nulls()
            df = df.filter(pl.col("ra").is_finite() & pl.col("dec").is_finite())
            if not df.is_empty():
                ra_med = float(df["ra"].median())
                dec_med = float(df["dec"].median())
                n_sources = df.height
                coord = SkyCoord(ra=ra_med * u.deg, dec=dec_med * u.deg, frame="icrs")
                gal_b = float(coord.galactic.b.deg)

        overlaps = (
            infer_archival_overlaps(ra_med, dec_med, gal_b)
            if (ra_med is not None and dec_med is not None and gal_b is not None)
            else []
        )

        return {
            "program_id": prog,
            "n_l4_catalogs_sampled": len(cat_entries),
            "filters": filters,
            "nir_filters": nir_filters,
            "n_nir_filters": len(nir_filters),
            "ra_deg": round(ra_med, 5) if ra_med is not None else None,
            "dec_deg": round(dec_med, 5) if dec_med is not None else None,
            "gal_b_deg": round(gal_b, 2) if gal_b is not None else None,
            "sample_n_sources": n_sources,
            "likely_archival_surveys": overlaps,
            "sample_catalogs_by_filter": {
                f: f"s3://stpubdata/{entry['key']}" for f, entry in sorted(by_filter.items())
            },
        }


def main() -> int:
    parser = argparse.ArgumentParser(description="Index Roman S3 public programs and archival overlaps.")
    parser.add_argument("--out", type=Path, default=Path("data/roman_overlap_index.json"))
    parser.add_argument("--max-workers", type=int, default=8)
    args = parser.parse_args()

    programs = list_all_public_programs()
    records: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=args.max_workers) as pool:
        futs = {pool.submit(inspect_program, p): p for p in programs}
        for fut in as_completed(futs):
            prog = futs[fut]
            try:
                records.append(fut.result())
            except Exception as exc:
                records.append({"program_id": prog, "error": str(exc), "n_nir_filters": 0})

    # Rank by number of NIR filters (descending), then high galactic latitude, then program_id
    records.sort(
        key=lambda r: (
            -(r.get("n_nir_filters") or 0),
            -abs(r.get("gal_b_deg") or 0.0),
            r.get("program_id", ""),
        )
    )

    payload = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "s3_prefix": f"s3://stpubdata/{ROMAN_PUBLIC_PREFIX}",
        "n_programs_indexed": len(records),
        "n_programs_with_l4": sum(1 for r in records if (r.get("n_l4_catalogs_sampled") or 0) > 0),
        "n_multiband_nir_programs": sum(1 for r in records if (r.get("n_nir_filters") or 0) >= 2),
        "programs": records,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    print(
        f"Indexed {payload['n_programs_indexed']} programs "
        f"({payload['n_programs_with_l4']} with L4, "
        f"{payload['n_multiband_nir_programs']} multi-band NIR) -> {args.out}"
    )
    for rec in records[:10]:
        print(
            f"  prog={rec['program_id']} filters={rec.get('filters')} "
            f"pos=({rec.get('ra_deg')}, {rec.get('dec_deg')}) b={rec.get('gal_b_deg')} "
            f"archival={rec.get('likely_archival_surveys')}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
