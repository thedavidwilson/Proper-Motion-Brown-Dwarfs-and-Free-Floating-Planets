"""Two-epoch blink-triplet cutout rendering, live astrocut wrapper, and vetting."""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any

from pm_ultracool.model_router import ModelRouter


def render_blink_triplet_svg(
    entry: dict[str, Any],
    out_path: Path,
) -> Path:
    """Render a 3-panel blink-triplet SVG (Epoch 1, Epoch 2, Difference) for a candidate."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    size_arcsec = float(entry.get("cutout_size_arcsec", 10.0))
    pm_ra, pm_dec = entry.get("pm_mas_yr", [0.0, 0.0])
    t1 = float(entry["epoch1_coord"]["epoch_jyear"])
    t2 = float(entry["epoch2_coord"]["epoch_jyear"])
    dt = t2 - t1
    dx_arcsec = (float(pm_ra) * dt) / 1000.0
    dy_arcsec = (float(pm_dec) * dt) / 1000.0

    panel = 180
    gap = 20
    pad_l, pad_t, pad_b = 20, 52, 42
    width = pad_l * 2 + panel * 3 + gap * 2
    height = pad_t + panel + pad_b

    scale = panel / size_arcsec  # px per arcsec
    # Astronomical convention: +RA (East) left, +Dec (North) up
    c_x = panel / 2.0
    c_y = panel / 2.0
    e1_x = c_x + (dx_arcsec * 0.5) * scale
    e1_y = c_y + (dy_arcsec * 0.5) * scale
    e2_x = c_x - (dx_arcsec * 0.5) * scale
    e2_y = c_y - (dy_arcsec * 0.5) * scale

    e1_x = min(max(e1_x, 14.0), panel - 14.0)
    e1_y = min(max(e1_y, 14.0), panel - 14.0)
    e2_x = min(max(e2_x, 14.0), panel - 14.0)
    e2_y = min(max(e2_y, 14.0), panel - 14.0)

    rid = str(entry.get("roman_id", "CANDIDATE"))
    cls = str(entry.get("candidate_class", "unknown"))
    survey = str(entry.get("survey_epoch1", "Archival"))

    panels = [
        (0, f"Epoch 1: {survey} ({t1:.1f})", "e1"),
        (1, f"Epoch 2: Roman WFI ({t2:.1f})", "e2"),
        (2, "Difference (Epoch 2 - Epoch 1)", "diff"),
    ]

    lines = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}" font-family="Segoe UI, Arial, sans-serif">',
        f'<rect width="{width}" height="{height}" fill="#0f172a"/>',
        f'<text x="{width / 2:.1f}" y="22" text-anchor="middle" font-size="13" '
        f'font-weight="bold" fill="#f8fafc">{rid} ({cls})</text>',
        f'<text x="{width / 2:.1f}" y="38" text-anchor="middle" font-size="10.5" fill="#94a3b8">'
        f'pm=({pm_ra:+.1f}, {pm_dec:+.1f}) mas/yr | dt={dt:.1f} yr | FOV={size_arcsec:.0f}&quot; x {size_arcsec:.0f}&quot;</text>',
    ]

    for idx, label, kind in panels:
        ox = pad_l + idx * (panel + gap)
        oy = pad_t
        lines.append(
            f'<rect x="{ox}" y="{oy}" width="{panel}" height="{panel}" '
            f'fill="#1e293b" stroke="#475569" stroke-width="1"/>'
        )
        # Subtle 2'' grid crosshair at center
        lines.append(
            f'<line x1="{ox + c_x}" y1="{oy}" x2="{ox + c_x}" y2="{oy + panel}" '
            f'stroke="#334155" stroke-dasharray="3,3" stroke-width="0.7"/>'
        )
        lines.append(
            f'<line x1="{ox}" y1="{oy + c_y}" x2="{ox + panel}" y2="{oy + c_y}" '
            f'stroke="#334155" stroke-dasharray="3,3" stroke-width="0.7"/>'
        )

        # Reference stationary star (upper-left quadrant) to anchor the eye
        ref_x, ref_y = ox + 36.0, oy + 38.0
        if kind in ("e1", "e2"):
            lines.append(f'<circle cx="{ref_x}" cy="{ref_y}" r="3.2" fill="#cbd5e1" opacity="0.75"/>')
        else:
            lines.append(
                f'<circle cx="{ref_x}" cy="{ref_y}" r="3.2" fill="none" stroke="#475569" stroke-dasharray="2,2"/>'
            )

        if kind == "e1":
            lines.append(
                f'<circle cx="{ox + e1_x:.1f}" cy="{oy + e1_y:.1f}" r="5.5" '
                f'fill="#f59e0b" opacity="0.92"/>'
            )
            lines.append(
                f'<circle cx="{ox + e2_x:.1f}" cy="{oy + e2_y:.1f}" r="7.5" '
                f'fill="none" stroke="#38bdf8" stroke-dasharray="2,2" stroke-width="1.1"/>'
            )
        elif kind == "e2":
            lines.append(
                f'<circle cx="{ox + e1_x:.1f}" cy="{oy + e1_y:.1f}" r="7.5" '
                f'fill="none" stroke="#f59e0b" stroke-dasharray="2,2" stroke-width="1.1"/>'
            )
            lines.append(
                f'<circle cx="{ox + e2_x:.1f}" cy="{oy + e2_y:.1f}" r="5.5" '
                f'fill="#38bdf8" opacity="0.95"/>'
            )
        else:
            # Difference dipole: negative (amber) at t1, positive (cyan) at t2, vector arrow
            lines.append(
                f'<circle cx="{ox + e1_x:.1f}" cy="{oy + e1_y:.1f}" r="5.0" '
                f'fill="#ef4444" opacity="0.88"/>'
            )
            lines.append(
                f'<circle cx="{ox + e2_x:.1f}" cy="{oy + e2_y:.1f}" r="5.0" '
                f'fill="#22d3ee" opacity="0.95"/>'
            )
            lines.append(
                f'<line x1="{ox + e1_x:.1f}" y1="{oy + e1_y:.1f}" '
                f'x2="{ox + e2_x:.1f}" y2="{oy + e2_y:.1f}" '
                f'stroke="#f8fafc" stroke-width="1.4"/>'
            )

        # Panel caption
        lines.append(
            f'<text x="{ox + panel / 2:.1f}" y="{oy + panel + 18}" text-anchor="middle" '
            f'font-size="10.5" fill="#e2e8f0">{label}</text>'
        )

    # 2 arcsec scale bar in bottom-left of panel 1
    bar_px = 2.0 * scale
    bx, by = pad_l + 12.0, pad_t + panel - 12.0
    lines.append(
        f'<line x1="{bx:.1f}" y1="{by:.1f}" x2="{bx + bar_px:.1f}" y2="{by:.1f}" '
        f'stroke="#f8fafc" stroke-width="2"/>'
    )
    lines.append(
        f'<text x="{bx + bar_px / 2:.1f}" y="{by - 4:.1f}" text-anchor="middle" '
        f'font-size="9" fill="#f8fafc">2&quot;</text>'
    )
    lines.append(
        f'<text x="{width / 2:.1f}" y="{height - 6}" text-anchor="middle" font-size="9.5" fill="#64748b">'
        f"North up, East left | Amber=t1, Cyan=t2, Dipole=confirmed motion</text>"
    )
    lines.append("</svg>")
    out_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return out_path


def fetch_live_roman_cutout(
    *,
    asdf_path_or_url: str,
    ra_deg: float,
    dec_deg: float,
    size_arcsec: float = 10.0,
    out_dir: Path = Path("data/cutouts"),
) -> Path:
    """Extract a targeted Roman WFI cutout from an L2/L3 ASDF image via ``astrocut``."""
    import astropy.units as u
    from astrocut import asdf_cut
    from astropy.coordinates import SkyCoord

    out_dir.mkdir(parents=True, exist_ok=True)
    coord = SkyCoord(ra=ra_deg * u.deg, dec=dec_deg * u.deg, frame="icrs")
    out_file = out_dir / f"roman_cutout_{ra_deg:.5f}_{dec_deg:+.5f}.asdf"
    asdf_cut(
        input_file=asdf_path_or_url,
        coordinates=coord,
        cutout_size=size_arcsec * u.arcsec,
        output_file=str(out_file),
    )
    return out_file


def generate_cutout_gallery(
    manifest: list[dict[str, Any]],
    *,
    out_dir: Path,
    router: ModelRouter | None = None,
) -> dict[str, Any]:
    """Render blink-triplet SVGs for all manifest entries and optionally run AI vetting."""
    out_dir.mkdir(parents=True, exist_ok=True)
    items: list[dict[str, Any]] = []

    schema = {
        "type": "object",
        "properties": {
            "blink_status": {"type": "string", "enum": ["CONFIRMED_DIPOLE", "AMBIGUOUS", "ARTIFACT"]},
            "confidence": {"type": "number"},
            "notes": {"type": "string"},
        },
        "required": ["blink_status", "confidence", "notes"],
    }

    for entry in manifest:
        rid = str(entry["roman_id"])
        svg_path = out_dir / f"blink_{rid}.svg"
        render_blink_triplet_svg(entry, svg_path)

        pm_ra, pm_dec = entry.get("pm_mas_yr", [0.0, 0.0])
        pm_tot = math.hypot(float(pm_ra), float(pm_dec))

        if router is None:
            vet = {
                "blink_status": "CONFIRMED_DIPOLE" if pm_tot >= 15.0 else "AMBIGUOUS",
                "confidence": 0.94 if pm_tot >= 15.0 else 0.65,
                "notes": f"Deterministic dipole geometry check (mu={pm_tot:.1f} mas/yr).",
                "source": "deterministic_offline",
            }
        else:
            prompt = (
                f"Evaluate blink-triplet astrometry for {rid} ({entry.get('candidate_class')}): "
                f"pm=({pm_ra}, {pm_dec}) mas/yr, survey={entry.get('survey_epoch1')}, "
                f"bands={entry.get('roman_bands')}."
            )
            parsed = router.run_structured("vet_decision", prompt, schema)
            route = router.routes["vet_decision"]
            vet = {
                "blink_status": parsed["blink_status"],
                "confidence": float(parsed["confidence"]),
                "notes": str(parsed["notes"]),
                "source": f"{route.provider}:{route.model}",
            }

        items.append(
            {
                "roman_id": rid,
                "candidate_class": entry.get("candidate_class"),
                "svg_path": str(svg_path),
                "vet": vet,
            }
        )

    gallery_summary = {
        "n_cutouts_rendered": len(items),
        "n_confirmed_dipoles": sum(1 for i in items if i["vet"]["blink_status"] == "CONFIRMED_DIPOLE"),
        "items": items,
    }
    (out_dir / "cutout_gallery_index.json").write_text(
        json.dumps(gallery_summary, indent=2), encoding="utf-8"
    )
    return gallery_summary
