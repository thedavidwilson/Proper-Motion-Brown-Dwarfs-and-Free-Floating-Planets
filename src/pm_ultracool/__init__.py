"""Proper-Motion Brown Dwarfs & Free-Floating Planets package."""

from pm_ultracool.completeness import (
    astrometric_sigma_mas,
    render_completeness_heatmap_svg,
    run_completeness_grid,
)
from pm_ultracool.crossmatch import (
    NullControlSummary,
    RegistrationStats,
    crossmatch_two_epoch,
    match_cpm_hosts,
    register_local_wcs_frame,
    run_shifted_epoch_null_control,
)
from pm_ultracool.cutouts import (
    fetch_live_roman_cutout,
    generate_cutout_gallery,
    render_blink_triplet_svg,
)
from pm_ultracool.ingestion import (
    SyntheticFieldBundle,
    generate_synthetic_overlap_field,
    list_roman_public_catalogs,
    list_roman_public_programs,
    load_roman_l4_catalog,
    merge_roman_bands,
    query_archival_cone,
    query_gaia_dr4_cone,
)
from pm_ultracool.kinematics import (
    ProperMotionMeasurement,
    compute_two_epoch_proper_motion,
    cpm_chi2_and_projected_au,
    reduced_proper_motion,
)
from pm_ultracool.vetting import (
    build_cutout_request_manifest,
    check_candidate_novelty,
    classify_substellar_candidates,
    vet_candidates_with_router,
)

__all__ = [
    "NullControlSummary",
    "ProperMotionMeasurement",
    "RegistrationStats",
    "SyntheticFieldBundle",
    "astrometric_sigma_mas",
    "build_cutout_request_manifest",
    "check_candidate_novelty",
    "classify_substellar_candidates",
    "compute_two_epoch_proper_motion",
    "cpm_chi2_and_projected_au",
    "crossmatch_two_epoch",
    "fetch_live_roman_cutout",
    "generate_cutout_gallery",
    "generate_synthetic_overlap_field",
    "list_roman_public_catalogs",
    "list_roman_public_programs",
    "load_roman_l4_catalog",
    "match_cpm_hosts",
    "merge_roman_bands",
    "query_archival_cone",
    "query_gaia_dr4_cone",
    "reduced_proper_motion",
    "register_local_wcs_frame",
    "render_blink_triplet_svg",
    "render_completeness_heatmap_svg",
    "run_completeness_grid",
    "run_shifted_epoch_null_control",
    "vet_candidates_with_router",
]
