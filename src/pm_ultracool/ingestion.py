"""Data ingestion for Roman WFI L4 catalogs, archival Epoch-1 surveys, and Gaia DR4.

Supports:
1. Anonymous public AWS S3 program & L4 catalog discovery on
   ``s3://stpubdata/roman/public/`` via HTTPS, plus ``httpx`` + Polars loading of
   real STScI Roman ``L4/*_cat.parquet`` files (normalizing ``ra_psf``, ``kron_abmag``,
   ``is_extended``, and filter tags from filenames).
2. Cached ``astroquery`` cone queries for archival first-epoch catalogs (MAST HST
   HSCv3, ESO VISTA VHS/VMC/VIDEO, UKIDSS, NOIRLab DECam NSC/DELVE) and ESA Gaia
   host stars.
3. Deterministic synthetic overlap-field generation for end-to-end offline
   benchmarking, injection-recovery validation, and CI regression testing.
"""

from __future__ import annotations

import io
import math
import re
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import httpx
import numpy as np
import polars as pl

from pm_ultracool.archive_cache import ArchiveQueryCache

ROMAN_S3_HTTPS_ROOT = "https://stpubdata.s3.amazonaws.com"
ROMAN_PUBLIC_PREFIX = "roman/public/"
S3_NS = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
FILTER_RE = re.compile(r"_(f062|f087|f106|f129|f146|f158|f184|f213)_", re.IGNORECASE)

# Canonical column schemas
EPOCH1_COLUMNS = (
    "arch_id",
    "survey",
    "ra_deg",
    "dec_deg",
    "epoch_jyear",
    "sigma_ra_mas",
    "sigma_dec_mas",
    "mag_j",
    "mag_h",
    "mag_k",
    "mag_z",
)

EPOCH2_COLUMNS = (
    "roman_id",
    "ra_deg",
    "dec_deg",
    "epoch_jyear",
    "sigma_ra_mas",
    "sigma_dec_mas",
    "mag_f087",
    "mag_f106",
    "mag_f129",
    "mag_f158",
    "mag_f184",
    "mag_f213",
    "stellarity",
    "quality_flag",
)

GAIA_COLUMNS = (
    "gaia_source_id",
    "ra_deg",
    "dec_deg",
    "ref_epoch",
    "pm_ra_mas_yr",
    "pm_dec_mas_yr",
    "sigma_pm_ra_mas_yr",
    "sigma_pm_dec_mas_yr",
    "parallax_mas",
    "parallax_error_mas",
    "phot_g_mean_mag",
    "ruwe",
)

# VizieR catalog identifiers & default epochs for archival first-epoch NIR/optical surveys
VIZIER_SURVEY_SPECS: dict[str, dict[str, Any]] = {
    "VHS": {
        "catalog": "II/367/vhs_dr5",
        "epoch_jyear": 2014.5,
        "ra_col": "RAJ2000",
        "dec_col": "DEJ2000",
        "j_col": "Jmag",
        "h_col": "Hmag",
        "k_col": "Ksmag",
        "z_col": None,
        "sigma_mas": 12.0,
    },
    "VMC": {
        "catalog": "II/375/vmc_dr6",
        "epoch_jyear": 2014.0,
        "ra_col": "RAJ2000",
        "dec_col": "DEJ2000",
        "j_col": "Jmag",
        "h_col": None,
        "k_col": "Ksmag",
        "z_col": "Ymag",
        "sigma_mas": 10.0,
    },
    "VIDEO": {
        "catalog": "II/379/video",
        "epoch_jyear": 2013.5,
        "ra_col": "RAJ2000",
        "dec_col": "DEJ2000",
        "j_col": "Jmag",
        "h_col": "Hmag",
        "k_col": "Ksmag",
        "z_col": "Zmag",
        "sigma_mas": 10.0,
    },
    "UKIDSS": {
        "catalog": "II/319/las9",
        "epoch_jyear": 2010.0,
        "ra_col": "RAJ2000",
        "dec_col": "DEJ2000",
        "j_col": "Jmag",
        "h_col": "Hmag",
        "k_col": "Kmag",
        "z_col": "Ymag",
        "sigma_mas": 15.0,
    },
    "NSC": {
        "catalog": "II/365/nsc_dr2",
        "epoch_jyear": 2016.5,
        "ra_col": "RAJ2000",
        "dec_col": "DEJ2000",
        "j_col": "ymag",
        "h_col": None,
        "k_col": None,
        "z_col": "zmag",
        "sigma_mas": 14.0,
    },
    "DELVE": {
        "catalog": "II/365/nsc_dr2",
        "epoch_jyear": 2017.0,
        "ra_col": "RAJ2000",
        "dec_col": "DEJ2000",
        "j_col": "ymag",
        "h_col": None,
        "k_col": None,
        "z_col": "zmag",
        "sigma_mas": 14.0,
    },
}


@dataclass(frozen=True)
class SyntheticFieldBundle:
    """Container for a deterministic two-epoch synthetic overlap field."""

    field_name: str
    ra_center_deg: float
    dec_center_deg: float
    area_deg2: float
    injected_wcs_offset_mas: tuple[float, float]
    epoch1: pl.DataFrame
    epoch2: pl.DataFrame
    gaia_hosts: pl.DataFrame
    injected_truth: pl.DataFrame


def list_roman_public_programs(
    *,
    prefix: str = ROMAN_PUBLIC_PREFIX,
    max_programs: int = 100,
    timeout_s: float = 20.0,
    cache: ArchiveQueryCache | None = None,
) -> list[str]:
    """Enumerate public Roman program IDs under ``s3://stpubdata/roman/public/``."""

    def _fetch() -> list[str]:
        with httpx.Client(timeout=timeout_s, follow_redirects=True) as client:
            resp = client.get(
                f"{ROMAN_S3_HTTPS_ROOT}/",
                params={
                    "list-type": "2",
                    "prefix": prefix,
                    "delimiter": "/",
                    "max-keys": str(max_programs),
                },
            )
            resp.raise_for_status()
        root = ET.fromstring(resp.text)
        programs: list[str] = []
        for cp in root.findall(".//s3:CommonPrefixes/s3:Prefix", S3_NS):
            if cp.text:
                prog = cp.text.rstrip("/").split("/")[-1]
                if prog:
                    programs.append(prog)
        return programs

    if cache is not None:
        return list(
            cache.get_or_fetch(
                "roman_s3_programs",
                {"prefix": prefix, "max_programs": max_programs},
                _fetch,
            )
        )
    return _fetch()


def list_roman_public_catalogs(
    *,
    program_ids: list[str] | None = None,
    prefix: str = ROMAN_PUBLIC_PREFIX,
    suffix: str = "_cat.parquet",
    max_programs: int = 15,
    max_per_program: int = 20,
    timeout_s: float = 20.0,
    cache: ArchiveQueryCache | None = None,
) -> list[dict[str, Any]]:
    """List public Roman L4 catalog keys across programs on ``s3://stpubdata/roman/public/``.

    Enumerates program prefixes via ``delimiter='/'`` first, then queries each
    program's ``L4/`` directory directly to avoid scanning thousands of L2 files.
    """

    def _fetch() -> list[dict[str, Any]]:
        progs = (
            program_ids
            if program_ids is not None
            else list_roman_public_programs(
                prefix=prefix,
                max_programs=max_programs,
                timeout_s=timeout_s,
                cache=None,
            )[:max_programs]
        )
        entries: list[dict[str, Any]] = []
        with httpx.Client(timeout=timeout_s, follow_redirects=True) as client:
            for prog in progs:
                l4_prefix = f"{prefix.rstrip('/')}/{prog}/L4/"
                resp = client.get(
                    f"{ROMAN_S3_HTTPS_ROOT}/",
                    params={
                        "list-type": "2",
                        "prefix": l4_prefix,
                        "max-keys": str(max_per_program),
                    },
                )
                resp.raise_for_status()
                root = ET.fromstring(resp.text)
                for item in root.findall("s3:Contents", S3_NS):
                    key = item.findtext("s3:Key", default="", namespaces=S3_NS)
                    if suffix and not key.endswith(suffix):
                        continue
                    size_bytes = int(item.findtext("s3:Size", default="0", namespaces=S3_NS))
                    last_modified = item.findtext("s3:LastModified", default="", namespaces=S3_NS)
                    filt_match = FILTER_RE.search(key)
                    entries.append(
                        {
                            "program_id": prog,
                            "filter": filt_match.group(1).upper() if filt_match else "MULTI",
                            "key": key,
                            "s3_uri": f"s3://stpubdata/{key}",
                            "https_url": f"{ROMAN_S3_HTTPS_ROOT}/{key}",
                            "size_bytes": size_bytes,
                            "last_modified": last_modified,
                        }
                    )
        return entries

    if cache is not None:
        return list(
            cache.get_or_fetch(
                "roman_s3_l4_catalogs",
                {
                    "program_ids": program_ids,
                    "prefix": prefix,
                    "suffix": suffix,
                    "max_programs": max_programs,
                    "max_per_program": max_per_program,
                },
                _fetch,
            )
        )
    return _fetch()


def load_roman_l4_catalog(
    source: Path | str,
    *,
    default_epoch_jyear: float = 2026.9,
    min_stellarity: float | None = None,
    timeout_s: float = 30.0,
) -> pl.DataFrame:
    """Load and normalize a Roman WFI L4 Parquet catalog (local path or HTTPS/S3 URL).

    Supports both canonical ``pm_ultracool`` columns and live STScI Roman L4 schemas
    (``label``, ``ra_psf``/``ra``, ``dec_psf``/``dec``, ``is_extended``, ``kron_abmag``,
    ``warning_flags``, and filter tags parsed from the filename).
    """
    src_str = str(source)
    if src_str.startswith("s3://stpubdata/"):
        src_str = f"{ROMAN_S3_HTTPS_ROOT}/{src_str.removeprefix('s3://stpubdata/')}"

    if src_str.startswith(("http://", "https://")):
        with httpx.Client(timeout=timeout_s, follow_redirects=True) as client:
            resp = client.get(src_str)
            resp.raise_for_status()
        raw_df = pl.read_parquet(io.BytesIO(resp.content))
    else:
        raw_df = pl.read_parquet(src_str)

    schema_names = set(raw_df.columns)
    filt_match = FILTER_RE.search(src_str)
    single_band = f"mag_{filt_match.group(1).lower()}" if filt_match else None

    alias_map: dict[str, tuple[str, ...]] = {
        "roman_id": ("roman_id", "source_id", "label", "id"),
        "ra_deg": ("ra_deg", "ra_psf", "ra", "ra_centroid", "sky_centroid_ra"),
        "dec_deg": ("dec_deg", "dec_psf", "dec", "dec_centroid", "sky_centroid_dec"),
        "epoch_jyear": ("epoch_jyear", "epoch", "mjd_epoch"),
        "sigma_ra_mas": ("sigma_ra_mas", "ra_err_mas", "ra_sigma_mas"),
        "sigma_dec_mas": ("sigma_dec_mas", "dec_err_mas", "dec_sigma_mas"),
        "mag_f087": ("mag_f087", "f087_abmag", "f087_mag"),
        "mag_f106": ("mag_f106", "f106_abmag", "f106_mag"),
        "mag_f129": ("mag_f129", "f129_abmag", "f129_mag"),
        "mag_f158": ("mag_f158", "f158_abmag", "f158_mag"),
        "mag_f184": ("mag_f184", "f184_abmag", "f184_mag"),
        "mag_f213": ("mag_f213", "f213_abmag", "f213_mag"),
        "stellarity": ("stellarity", "class_star", "point_source_prob"),
        "quality_flag": ("quality_flag", "warning_flags", "flags", "dq_flag"),
    }

    exprs: list[pl.Expr] = []
    for target, candidates in alias_map.items():
        found = next((c for c in candidates if c in schema_names), None)
        if target in ("ra_deg", "dec_deg") and "ra_psf" in schema_names and "ra" in schema_names:
            psf_col = "ra_psf" if target == "ra_deg" else "dec_psf"
            fb_col = "ra" if target == "ra_deg" else "dec"
            exprs.append(
                pl.when(pl.col(psf_col).is_finite())
                .then(pl.col(psf_col))
                .otherwise(pl.col(fb_col))
                .cast(pl.Float64)
                .alias(target)
            )
            continue
        if found is not None:
            if target == "roman_id":
                exprs.append(pl.col(found).cast(pl.Utf8).alias(target))
            elif target == "quality_flag":
                exprs.append(pl.col(found).cast(pl.Int64).alias(target))
            else:
                exprs.append(pl.col(found).cast(pl.Float64).alias(target))
        elif target == "stellarity" and "is_extended" in schema_names:
            exprs.append(
                pl.when(pl.col("is_extended").cast(pl.Boolean))
                .then(0.10)
                .otherwise(0.95)
                .cast(pl.Float64)
                .alias("stellarity")
            )
        elif target == single_band and "kron_abmag" in schema_names:
            exprs.append(pl.col("kron_abmag").cast(pl.Float64).alias(target))
        else:
            if target == "roman_id":
                exprs.append(pl.arange(0, pl.len()).cast(pl.Utf8).alias(target))
            elif target == "epoch_jyear":
                exprs.append(pl.lit(default_epoch_jyear, dtype=pl.Float64).alias(target))
            elif target in ("sigma_ra_mas", "sigma_dec_mas"):
                exprs.append(pl.lit(8.0, dtype=pl.Float64).alias(target))
            elif target == "stellarity":
                exprs.append(pl.lit(0.95, dtype=pl.Float64).alias(target))
            elif target == "quality_flag":
                exprs.append(pl.lit(0, dtype=pl.Int64).alias(target))
            else:
                exprs.append(pl.lit(float("nan"), dtype=pl.Float64).alias(target))

    df = raw_df.select(exprs).filter(pl.col("ra_deg").is_finite() & pl.col("dec_deg").is_finite())
    if min_stellarity is not None:
        df = df.filter(pl.col("stellarity") >= min_stellarity)
    return df


def merge_roman_bands(
    catalogs: list[pl.DataFrame],
    *,
    match_radius_arcsec: float = 0.15,
) -> pl.DataFrame:
    """Merge co-pointed single-band Roman L4 catalogs into one multi-band Epoch-2 table.

    Uses ``astropy.coordinates.SkyCoord.match_to_catalog_sky`` to match each
    auxiliary filter catalog onto the primary anchor catalog within
    ``match_radius_arcsec`` and fills missing magnitude columns (``mag_f087``..``mag_f213``).
    """
    non_empty = [df for df in catalogs if not df.is_empty()]
    if not non_empty:
        return pl.DataFrame(
            schema={
                c: (pl.Utf8 if c == "roman_id" else pl.Int64 if c == "quality_flag" else pl.Float64)
                for c in EPOCH2_COLUMNS
            }
        )
    if len(non_empty) == 1:
        return non_empty[0]

    import astropy.units as u
    from astropy.coordinates import SkyCoord

    band_cols = ("mag_f087", "mag_f106", "mag_f129", "mag_f158", "mag_f184", "mag_f213")
    merged = non_empty[0].clone()
    c_anchor = SkyCoord(
        ra=merged["ra_deg"].to_numpy() * u.deg,
        dec=merged["dec_deg"].to_numpy() * u.deg,
        frame="icrs",
    )

    for aux in non_empty[1:]:
        c_aux = SkyCoord(
            ra=aux["ra_deg"].to_numpy() * u.deg,
            dec=aux["dec_deg"].to_numpy() * u.deg,
            frame="icrs",
        )
        idx_aux, sep2d, _ = c_anchor.match_to_catalog_sky(c_aux)
        within = sep2d < (match_radius_arcsec * u.arcsec)

        updates: list[pl.Series] = []
        for col in band_cols:
            base_vals = merged[col].to_numpy().astype(np.float64, copy=True)
            aux_vals = aux[col].to_numpy().astype(np.float64, copy=False)
            matched_aux = aux_vals[idx_aux]
            fill_mask = within & (~np.isfinite(base_vals)) & np.isfinite(matched_aux)
            if np.any(fill_mask):
                base_vals[fill_mask] = matched_aux[fill_mask]
                updates.append(pl.Series(col, base_vals))
        if updates:
            merged = merged.with_columns(updates)

    return merged


def _safe_float(val: Any) -> float:
    try:
        if val is None or val is np.ma.masked:
            return math.nan
        f = float(val)
        return f if math.isfinite(f) else math.nan
    except (TypeError, ValueError):
        return math.nan


def query_archival_cone(
    *,
    ra_deg: float,
    dec_deg: float,
    radius_arcmin: float = 10.0,
    survey: str = "VHS",
    row_limit: int = 5000,
    cache: ArchiveQueryCache | None = None,
) -> pl.DataFrame:
    """Query archival Epoch-1 surveys (VHS, VMC, VIDEO, UKIDSS, NSC, DELVE, HSCv3)."""
    survey_key = survey.upper()

    def _fetch() -> list[dict[str, Any]]:
        import astropy.units as u
        from astropy.coordinates import SkyCoord

        coord = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
        rows: list[dict[str, Any]] = []

        if survey_key == "HSCV3":
            from astroquery.mast import Catalogs

            tbl = Catalogs.query_region(
                coord,
                radius=radius_arcmin * u.arcmin,
                catalog="HSC",
                version=3,
            )
            if tbl is None or len(tbl) == 0:
                return []
            for idx, row in enumerate(tbl[:row_limit]):
                rows.append(
                    {
                        "arch_id": str(row["MatchID"]) if "MatchID" in tbl.colnames else f"HSC_{idx}",
                        "survey": "HST-HSCv3",
                        "ra_deg": _safe_float(row["MatchRA"]),
                        "dec_deg": _safe_float(row["MatchDec"]),
                        "epoch_jyear": 2015.0,
                        "sigma_ra_mas": 12.0,
                        "sigma_dec_mas": 12.0,
                        "mag_j": _safe_float(row["W3_F125W"]) if "W3_F125W" in tbl.colnames else math.nan,
                        "mag_h": _safe_float(row["W3_F160W"]) if "W3_F160W" in tbl.colnames else math.nan,
                        "mag_k": math.nan,
                        "mag_z": _safe_float(row["W3_F814W"]) if "W3_F814W" in tbl.colnames else math.nan,
                    }
                )
            return rows

        if survey_key in ("VMC", "VHS"):
            radius_deg = radius_arcmin / 60.0
            if survey_key == "VMC":
                adql = (
                    f"SELECT TOP {row_limit} SOURCEID, RA2000, DEC2000, KSMJD, "
                    "JAPERMAG3, KSAPERMAG3, YAPERMAG3 "
                    "FROM safcat.vmc_dr7_ksjy_V6 "
                    f"WHERE 1=CONTAINS(POINT('ICRS', RA2000, DEC2000), "
                    f"CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {radius_deg:.6f}))"
                )
            else:
                adql = (
                    f"SELECT TOP {row_limit} SOURCEID, RA2000, DEC2000, JMJD, "
                    "JAPERMAG3, HAPERMAG3, KSAPERMAG3, YAPERMAG3 "
                    "FROM safcat.VHS_CAT_V3 "
                    f"WHERE 1=CONTAINS(POINT('ICRS', RA2000, DEC2000), "
                    f"CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {radius_deg:.6f})) "
                    "AND JMJD IS NOT NULL"
                )
            with httpx.Client(timeout=30.0, follow_redirects=True) as client:
                resp = client.get(
                    "https://archive.eso.org/tap_cat/sync",
                    params={
                        "REQUEST": "doQuery",
                        "LANG": "ADQL",
                        "FORMAT": "json",
                        "QUERY": adql,
                    },
                )
                resp.raise_for_status()
            payload = resp.json()
            for r in payload.get("data", []):
                mjd = _safe_float(r[3])
                default_ep = 2014.0 if survey_key == "VMC" else 2014.5
                epoch_jy = 2000.0 + (mjd - 51544.5) / 365.25 if math.isfinite(mjd) else default_ep
                if survey_key == "VMC":
                    mag_j, mag_h, mag_k, mag_z = _safe_float(r[4]), math.nan, _safe_float(r[5]), _safe_float(r[6])
                    label = "VISTA-VMC-DR7"
                else:
                    mag_j, mag_h, mag_k, mag_z = (
                        _safe_float(r[4]),
                        _safe_float(r[5]),
                        _safe_float(r[6]),
                        _safe_float(r[7]),
                    )
                    label = "VISTA-VHS-DR5"
                rows.append(
                    {
                        "arch_id": f"{survey_key}_{r[0]}",
                        "survey": label,
                        "ra_deg": _safe_float(r[1]),
                        "dec_deg": _safe_float(r[2]),
                        "epoch_jyear": epoch_jy,
                        "sigma_ra_mas": 12.0,
                        "sigma_dec_mas": 12.0,
                        "mag_j": mag_j,
                        "mag_h": mag_h,
                        "mag_k": mag_k,
                        "mag_z": mag_z,
                    }
                )
            return rows

        if survey_key == "PS1":
            radius_deg = radius_arcmin / 60.0
            with httpx.Client(timeout=30.0, follow_redirects=True) as client:
                resp = client.get(
                    "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.json",
                    params={
                        "ra": f"{ra_deg:.6f}",
                        "dec": f"{dec_deg:.6f}",
                        "radius": f"{radius_deg:.6f}",
                        "pagesize": str(min(row_limit, 5000)),
                    },
                )
                resp.raise_for_status()
            payload = resp.json()
            for r in payload.get("data", []):
                mjd = _safe_float(r.get("epochMean"))
                epoch_jy = 2000.0 + (mjd - 51544.5) / 365.25 if math.isfinite(mjd) else 2012.5
                y_mag = _safe_float(r.get("yMeanPSFMag"))
                z_mag = _safe_float(r.get("zMeanPSFMag"))
                # Filter out PS1 sentinel -999 values
                if y_mag < 0:
                    y_mag = math.nan
                if z_mag < 0:
                    z_mag = math.nan
                rows.append(
                    {
                        "arch_id": f"PS1_{r.get('objID')}",
                        "survey": "PS1-DR2",
                        "ra_deg": _safe_float(r.get("raMean")),
                        "dec_deg": _safe_float(r.get("decMean")),
                        "epoch_jyear": epoch_jy,
                        "sigma_ra_mas": 15.0,
                        "sigma_dec_mas": 15.0,
                        "mag_j": y_mag,
                        "mag_h": math.nan,
                        "mag_k": math.nan,
                        "mag_z": z_mag,
                    }
                )
            return rows

        if survey_key not in VIZIER_SURVEY_SPECS:
            raise ValueError(
                f"Unsupported archival survey {survey!r}; choose from HSCv3 or {sorted(VIZIER_SURVEY_SPECS)}"
            )

        from astroquery.vizier import Vizier

        spec = VIZIER_SURVEY_SPECS[survey_key]
        v = Vizier(columns=["*"], row_limit=row_limit)
        tables = v.query_region(coord, radius=radius_arcmin * u.arcmin, catalog=spec["catalog"])
        if not tables:
            return []
        tbl = tables[0]
        for idx, row in enumerate(tbl):
            rows.append(
                {
                    "arch_id": f"{survey_key}_{idx:06d}",
                    "survey": survey_key,
                    "ra_deg": _safe_float(row[spec["ra_col"]]),
                    "dec_deg": _safe_float(row[spec["dec_col"]]),
                    "epoch_jyear": float(spec["epoch_jyear"]),
                    "sigma_ra_mas": float(spec["sigma_mas"]),
                    "sigma_dec_mas": float(spec["sigma_mas"]),
                    "mag_j": _safe_float(row[spec["j_col"]]) if spec["j_col"] in tbl.colnames else math.nan,
                    "mag_h": _safe_float(row[spec["h_col"]]) if spec["h_col"] in tbl.colnames else math.nan,
                    "mag_k": _safe_float(row[spec["k_col"]]) if spec["k_col"] in tbl.colnames else math.nan,
                    "mag_z": _safe_float(row[spec["z_col"]]) if spec["z_col"] in tbl.colnames else math.nan,
                }
            )
        return rows

    params = {
        "survey": survey_key,
        "ra_deg": round(ra_deg, 5),
        "dec_deg": round(dec_deg, 5),
        "radius_arcmin": round(radius_arcmin, 3),
        "row_limit": row_limit,
    }
    rows = cache.get_or_fetch("archival_cone", params, _fetch) if cache is not None else _fetch()
    if not rows:
        return pl.DataFrame(
            schema={c: (pl.Utf8 if c in ("arch_id", "survey") else pl.Float64) for c in EPOCH1_COLUMNS}
        )
    return (
        pl.DataFrame(rows)
        .select(list(EPOCH1_COLUMNS))
        .filter(pl.col("ra_deg").is_finite() & pl.col("dec_deg").is_finite())
    )


def query_gaia_dr4_cone(
    *,
    ra_deg: float,
    dec_deg: float,
    radius_arcmin: float = 15.0,
    max_g_mag: float = 21.0,
    cache: ArchiveQueryCache | None = None,
) -> pl.DataFrame:
    """Query ESA Gaia TAP for astrometric reference & CPM host stars in a cone."""

    def _fetch() -> list[dict[str, Any]]:
        from astroquery.gaia import Gaia

        radius_deg = radius_arcmin / 60.0
        adql = (
            "SELECT source_id, ra, dec, ref_epoch, pmra, pmdec, "
            "pmra_error, pmdec_error, parallax, parallax_error, "
            "phot_g_mean_mag, ruwe "
            "FROM gaiadr3.gaia_source "
            f"WHERE 1=CONTAINS(POINT('ICRS', ra, dec), "
            f"CIRCLE('ICRS', {ra_deg:.6f}, {dec_deg:.6f}, {radius_deg:.6f})) "
            f"AND phot_g_mean_mag <= {max_g_mag:.2f}"
        )
        job = Gaia.launch_job(adql)
        tbl = job.get_results()
        rows: list[dict[str, Any]] = []
        for row in tbl:
            rows.append(
                {
                    "gaia_source_id": str(row["source_id"]),
                    "ra_deg": _safe_float(row["ra"]),
                    "dec_deg": _safe_float(row["dec"]),
                    "ref_epoch": _safe_float(row["ref_epoch"]),
                    "pm_ra_mas_yr": _safe_float(row["pmra"]),
                    "pm_dec_mas_yr": _safe_float(row["pmdec"]),
                    "sigma_pm_ra_mas_yr": _safe_float(row["pmra_error"]),
                    "sigma_pm_dec_mas_yr": _safe_float(row["pmdec_error"]),
                    "parallax_mas": _safe_float(row["parallax"]),
                    "parallax_error_mas": _safe_float(row["parallax_error"]),
                    "phot_g_mean_mag": _safe_float(row["phot_g_mean_mag"]),
                    "ruwe": _safe_float(row["ruwe"]),
                }
            )
        return rows

    params = {
        "ra_deg": round(ra_deg, 5),
        "dec_deg": round(dec_deg, 5),
        "radius_arcmin": round(radius_arcmin, 3),
        "max_g_mag": max_g_mag,
    }
    rows = cache.get_or_fetch("gaia_cone", params, _fetch) if cache is not None else _fetch()
    if not rows:
        return pl.DataFrame(schema={c: (pl.Utf8 if c == "gaia_source_id" else pl.Float64) for c in GAIA_COLUMNS})
    return pl.DataFrame(rows).select(list(GAIA_COLUMNS))


def generate_synthetic_overlap_field(
    *,
    field_name: str = "ROMAN_WFI_HLWAS_BENCH_01",
    ra_center_deg: float = 53.125,
    dec_center_deg: float = -27.805,
    half_width_deg: float = 0.265,
    t1_jyear: float = 2014.8,
    t2_jyear: float = 2026.8,
    wcs_offset_mas: tuple[float, float] = (34.0, -21.0),
    n_stationary_stars: int = 350,
    n_background_galaxies: int = 180,
    seed: int = 20261229,
) -> SyntheticFieldBundle:
    """Generate a realistic Roman WFI (0.28 deg^2) x VISTA/HST synthetic overlap field."""
    rng = np.random.default_rng(seed)
    cos_dec = math.cos(math.radians(dec_center_deg))
    dt_yr = t2_jyear - t1_jyear
    dx_wcs_deg = (wcs_offset_mas[0] / 3_600_000.0) / cos_dec
    dy_wcs_deg = wcs_offset_mas[1] / 3_600_000.0

    e1_rows: list[dict[str, Any]] = []
    e2_rows: list[dict[str, Any]] = []
    gaia_rows: list[dict[str, Any]] = []
    truth_rows: list[dict[str, Any]] = []

    star_ra = ra_center_deg + rng.uniform(-half_width_deg, half_width_deg, n_stationary_stars) / cos_dec
    star_dec = dec_center_deg + rng.uniform(-half_width_deg, half_width_deg, n_stationary_stars)
    star_j = rng.uniform(17.5, 22.8, n_stationary_stars)
    for idx in range(n_stationary_stars):
        sig1 = float(rng.uniform(7.0, 12.0))
        sig2 = float(rng.uniform(4.0, 7.0))
        ra_true = float(star_ra[idx])
        dec_true = float(star_dec[idx])
        ra1 = ra_true + dx_wcs_deg + (rng.normal(0.0, sig1) / 3_600_000.0) / cos_dec
        dec1 = dec_true + dy_wcs_deg + (rng.normal(0.0, sig1) / 3_600_000.0)
        ra2 = ra_true + (rng.normal(0.0, sig2) / 3_600_000.0) / cos_dec
        dec2 = dec_true + (rng.normal(0.0, sig2) / 3_600_000.0)
        jmag = float(star_j[idx])
        e1_rows.append(
            {
                "arch_id": f"VHS_STAR_{idx:04d}",
                "survey": "VISTA-VHS",
                "ra_deg": ra1,
                "dec_deg": dec1,
                "epoch_jyear": t1_jyear,
                "sigma_ra_mas": sig1,
                "sigma_dec_mas": sig1,
                "mag_j": jmag,
                "mag_h": jmag - 0.35,
                "mag_k": jmag - 0.50,
                "mag_z": jmag + 0.85,
            }
        )
        e2_rows.append(
            {
                "roman_id": f"ROMAN_STAR_{idx:04d}",
                "ra_deg": ra2,
                "dec_deg": dec2,
                "epoch_jyear": t2_jyear,
                "sigma_ra_mas": sig2,
                "sigma_dec_mas": sig2,
                "mag_f087": jmag + 0.70,
                "mag_f106": jmag + 0.30,
                "mag_f129": jmag,
                "mag_f158": jmag - 0.35,
                "mag_f184": jmag - 0.45,
                "mag_f213": jmag - 0.50,
                "stellarity": float(rng.uniform(0.92, 0.99)),
                "quality_flag": 0,
            }
        )
        if jmag < 19.5 and idx < 60:
            gaia_rows.append(
                {
                    "gaia_source_id": f"GAIA4_{5000000000000 + idx}",
                    "ra_deg": ra_true,
                    "dec_deg": dec_true,
                    "ref_epoch": 2017.5,
                    "pm_ra_mas_yr": float(rng.normal(0.0, 2.5)),
                    "pm_dec_mas_yr": float(rng.normal(0.0, 2.5)),
                    "sigma_pm_ra_mas_yr": 0.15,
                    "sigma_pm_dec_mas_yr": 0.15,
                    "parallax_mas": float(rng.uniform(1.0, 8.0)),
                    "parallax_error_mas": 0.08,
                    "phot_g_mean_mag": jmag + 1.4,
                    "ruwe": float(rng.uniform(0.95, 1.15)),
                }
            )

    gal_ra = ra_center_deg + rng.uniform(-half_width_deg, half_width_deg, n_background_galaxies) / cos_dec
    gal_dec = dec_center_deg + rng.uniform(-half_width_deg, half_width_deg, n_background_galaxies)
    for idx in range(n_background_galaxies):
        ra_true = float(gal_ra[idx])
        dec_true = float(gal_dec[idx])
        sig1 = 15.0
        sig2 = 9.0
        ra1 = ra_true + dx_wcs_deg + (rng.normal(0.0, sig1) / 3_600_000.0) / cos_dec
        dec1 = dec_true + dy_wcs_deg + (rng.normal(0.0, sig1) / 3_600_000.0)
        ra2 = ra_true + (rng.normal(0.0, sig2) / 3_600_000.0) / cos_dec
        dec2 = dec_true + (rng.normal(0.0, sig2) / 3_600_000.0)
        jmag = float(rng.uniform(22.0, 25.0))
        e1_rows.append(
            {
                "arch_id": f"HST_GAL_{idx:04d}",
                "survey": "HST-WFC3",
                "ra_deg": ra1,
                "dec_deg": dec1,
                "epoch_jyear": t1_jyear,
                "sigma_ra_mas": sig1,
                "sigma_dec_mas": sig1,
                "mag_j": jmag,
                "mag_h": jmag - 0.15,
                "mag_k": jmag - 0.30,
                "mag_z": jmag + 2.2,
            }
        )
        e2_rows.append(
            {
                "roman_id": f"ROMAN_GAL_{idx:04d}",
                "ra_deg": ra2,
                "dec_deg": dec2,
                "epoch_jyear": t2_jyear,
                "sigma_ra_mas": sig2,
                "sigma_dec_mas": sig2,
                "mag_f087": jmag + 2.8,
                "mag_f106": jmag + 1.1,
                "mag_f129": jmag,
                "mag_f158": jmag - 0.1,
                "mag_f184": jmag - 0.2,
                "mag_f213": jmag - 0.25,
                "stellarity": float(rng.uniform(0.05, 0.55)),
                "quality_flag": 0,
            }
        )

    injected_specs = [
        {
            "label": "INJ_T8_THINDISK",
            "expected_class": "T_dwarf_candidate",
            "is_science_target": True,
            "ra_off_arcmin": -6.0,
            "dec_off_arcmin": 5.0,
            "pm_ra_mas_yr": 118.0,
            "pm_dec_mas_yr": -64.0,
            "mag_f106": 23.10,
            "mag_f129": 21.85,
            "mag_f158": 22.45,
            "stellarity": 0.98,
            "quality_flag": 0,
            "survey": "VISTA-VIDEO",
        },
        {
            "label": "INJ_Y1_ULTRACOLD",
            "expected_class": "Y_dwarf_candidate",
            "is_science_target": True,
            "ra_off_arcmin": 4.5,
            "dec_off_arcmin": -7.2,
            "pm_ra_mas_yr": -145.0,
            "pm_dec_mas_yr": 92.0,
            "mag_f106": 25.30,
            "mag_f129": 23.70,
            "mag_f158": 24.35,
            "stellarity": 0.96,
            "quality_flag": 0,
            "survey": "HST-WFC3",
        },
        {
            "label": "INJ_HALO_TSUBDWARF",
            "expected_class": "halo_subdwarf_candidate",
            "is_science_target": True,
            "ra_off_arcmin": -8.2,
            "dec_off_arcmin": -4.8,
            "pm_ra_mas_yr": 182.0,
            "pm_dec_mas_yr": -125.0,
            "mag_f106": 22.60,
            "mag_f129": 21.95,
            "mag_f158": 22.50,
            "stellarity": 0.99,
            "quality_flag": 0,
            "survey": "VISTA-VHS",
        },
        {
            "label": "INJ_FFP_8MJUP",
            "expected_class": "ffp_candidate",
            "is_science_target": True,
            "ra_off_arcmin": 7.4,
            "dec_off_arcmin": 6.1,
            "pm_ra_mas_yr": 42.0,
            "pm_dec_mas_yr": -31.0,
            "mag_f106": 25.60,
            "mag_f129": 24.40,
            "mag_f158": 24.70,
            "stellarity": 0.95,
            "quality_flag": 0,
            "survey": "HST-WFC3",
        },
        {
            "label": "INJ_CPM_COMPANION",
            "expected_class": "cpm_ultracool_companion",
            "is_science_target": True,
            "ra_off_arcmin": 1.2,
            "dec_off_arcmin": 1.8,
            "pm_ra_mas_yr": 68.5,
            "pm_dec_mas_yr": -44.2,
            "mag_f106": 23.40,
            "mag_f129": 22.30,
            "mag_f158": 22.75,
            "stellarity": 0.97,
            "quality_flag": 0,
            "survey": "HST-WFC3",
        },
        {
            "label": "CONTAM_Z7_DROPOUT",
            "expected_class": "REJECT",
            "is_science_target": False,
            "ra_off_arcmin": -3.1,
            "dec_off_arcmin": 2.4,
            "pm_ra_mas_yr": 0.2,
            "pm_dec_mas_yr": -0.3,
            "mag_f106": 25.90,
            "mag_f129": 23.80,
            "mag_f158": 24.00,
            "stellarity": 0.92,
            "quality_flag": 0,
            "survey": "HST-WFC3",
        },
        {
            "label": "CONTAM_EXTENDED_ARTIFACT",
            "expected_class": "REJECT",
            "is_science_target": False,
            "ra_off_arcmin": 9.1,
            "dec_off_arcmin": -2.0,
            "pm_ra_mas_yr": 95.0,
            "pm_dec_mas_yr": 40.0,
            "mag_f106": 23.20,
            "mag_f129": 22.40,
            "mag_f158": 22.80,
            "stellarity": 0.22,
            "quality_flag": 4,
            "survey": "VISTA-VHS",
        },
        {
            "label": "CONTAM_WARM_MDWARF",
            "expected_class": "REJECT",
            "is_science_target": False,
            "ra_off_arcmin": -5.5,
            "dec_off_arcmin": -9.0,
            "pm_ra_mas_yr": 75.0,
            "pm_dec_mas_yr": 30.0,
            "mag_f106": 18.80,
            "mag_f129": 18.20,
            "mag_f158": 17.55,
            "stellarity": 0.99,
            "quality_flag": 0,
            "survey": "VISTA-VHS",
        },
    ]

    for spec in injected_specs:
        ra1_true = ra_center_deg + (spec["ra_off_arcmin"] / 60.0) / cos_dec
        dec1_true = dec_center_deg + (spec["dec_off_arcmin"] / 60.0)
        ra2_true = ra1_true + (spec["pm_ra_mas_yr"] * dt_yr / 3_600_000.0) / cos_dec
        dec2_true = dec1_true + (spec["pm_dec_mas_yr"] * dt_yr / 3_600_000.0)

        sig1, sig2 = 9.0, 5.5
        e1_rows.append(
            {
                "arch_id": f"ARCH_{spec['label']}",
                "survey": spec["survey"],
                "ra_deg": ra1_true + dx_wcs_deg,
                "dec_deg": dec1_true + dy_wcs_deg,
                "epoch_jyear": t1_jyear,
                "sigma_ra_mas": sig1,
                "sigma_dec_mas": sig1,
                "mag_j": spec["mag_f129"],
                "mag_h": spec["mag_f158"],
                "mag_k": spec["mag_f158"] + 0.15,
                "mag_z": spec["mag_f106"] + 1.4,
            }
        )
        e2_rows.append(
            {
                "roman_id": f"ROMAN_{spec['label']}",
                "ra_deg": ra2_true,
                "dec_deg": dec2_true,
                "epoch_jyear": t2_jyear,
                "sigma_ra_mas": sig2,
                "sigma_dec_mas": sig2,
                "mag_f087": spec["mag_f106"] + 1.6,
                "mag_f106": spec["mag_f106"],
                "mag_f129": spec["mag_f129"],
                "mag_f158": spec["mag_f158"],
                "mag_f184": spec["mag_f158"] + 0.25,
                "mag_f213": spec["mag_f158"] + 0.35,
                "stellarity": spec["stellarity"],
                "quality_flag": spec["quality_flag"],
            }
        )
        truth_rows.append(
            {
                "label": spec["label"],
                "roman_id": f"ROMAN_{spec['label']}",
                "arch_id": f"ARCH_{spec['label']}",
                "expected_class": spec["expected_class"],
                "is_science_target": spec["is_science_target"],
                "true_pm_ra_mas_yr": spec["pm_ra_mas_yr"],
                "true_pm_dec_mas_yr": spec["pm_dec_mas_yr"],
            }
        )

        if spec["label"] == "INJ_CPM_COMPANION":
            gaia_rows.append(
                {
                    "gaia_source_id": "GAIA4_999900001800",
                    "ra_deg": ra2_true + (36.0 / 3600.0) / cos_dec,
                    "dec_deg": dec2_true,
                    "ref_epoch": 2017.5,
                    "pm_ra_mas_yr": 68.7,
                    "pm_dec_mas_yr": -44.0,
                    "sigma_pm_ra_mas_yr": 0.09,
                    "sigma_pm_dec_mas_yr": 0.09,
                    "parallax_mas": 20.0,
                    "parallax_error_mas": 0.05,
                    "phot_g_mean_mag": 13.8,
                    "ruwe": 1.02,
                }
            )

    area_deg2 = (2.0 * half_width_deg) ** 2
    return SyntheticFieldBundle(
        field_name=field_name,
        ra_center_deg=ra_center_deg,
        dec_center_deg=dec_center_deg,
        area_deg2=area_deg2,
        injected_wcs_offset_mas=wcs_offset_mas,
        epoch1=pl.DataFrame(e1_rows).select(list(EPOCH1_COLUMNS)),
        epoch2=pl.DataFrame(e2_rows).select(list(EPOCH2_COLUMNS)),
        gaia_hosts=pl.DataFrame(gaia_rows).select(list(GAIA_COLUMNS)),
        injected_truth=pl.DataFrame(truth_rows),
    )
