"""Historical photographic plate proper-motion vetting package."""

from pm_bd_ffp.plate_pm_check import (
    PlateIntegrityReport,
    PlateMetadata,
    PlateVettingResult,
    backpropagate_position,
    is_eligible_for_plate_vetting,
    query_supercosmos_cone,
    verify_plate_passband,
    verify_plate_timestamp,
    vet_candidate_on_historical_plate,
)

__all__ = [
    "PlateIntegrityReport",
    "PlateMetadata",
    "PlateVettingResult",
    "backpropagate_position",
    "is_eligible_for_plate_vetting",
    "query_supercosmos_cone",
    "verify_plate_passband",
    "verify_plate_timestamp",
    "vet_candidate_on_historical_plate",
]
