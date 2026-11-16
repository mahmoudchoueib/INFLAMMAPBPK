"""Parameter registry access and the five evidence classes every parameter must carry.

The registry (data/metadata/parameter_registry.csv) lists each numerical parameter
with value, unit, source, locator and status. ``evidence_class`` is one of
``EVIDENCE_CLASSES``; rows whose value was never found carry
``MISSING_CLASS`` and must have an empty value.
"""

from __future__ import annotations

from typing import Final

import pandas as pd

from inflammappbpk.paths import data_root

EVIDENCE_CLASSES: Final = (
    "measured",
    "literature estimate",
    "fitted here",
    "assumed",
    "hypothesis",
)
MISSING_CLASS: Final = "missing (no value used)"

#: Registry ``status`` -> evidence class.
STATUS_TO_CLASS: Final[dict[str, str]] = {
    "secondary_source_extracted": "literature estimate",
    "regulatory_aggregate_reference": "literature estimate",
    "literature_assignment_with_accessibility_1": "literature estimate",
    "published_population_estimate": "literature estimate",
    "published_measurement": "measured",
    "limited_reduced_model_estimate": "fitted here",
    "illustrative_unfitted": "assumed",
    "explicit_assumption": "assumed",
    "explicit_hypothesis": "hypothesis",
    "missing_not_imputed": MISSING_CLASS,
}


def evidence_class(status: str) -> str:
    """Evidence class for a registry status; unknown statuses are an error."""
    try:
        return STATUS_TO_CLASS[status]
    except KeyError:
        raise ValueError(f"Unknown registry status: {status!r}") from None


def load_registry() -> pd.DataFrame:
    """Read and check the registry (all columns as text; ``value`` may be empty if missing).

    Raises ``ValueError`` if an identifier is duplicated, a class is absent or
    inconsistent with the status, or a used parameter lacks a value, unit or source.
    """
    frame = pd.read_csv(
        data_root() / "metadata/parameter_registry.csv", dtype=str, keep_default_na=False
    )
    if frame.parameter_id.duplicated().any():
        raise ValueError("Duplicate parameter identifiers in registry")
    expected = frame.status.map(evidence_class)
    if not (frame.evidence_class == expected).all():
        bad = frame.loc[frame.evidence_class != expected, "parameter_id"].tolist()
        raise ValueError(f"Evidence class missing or inconsistent with status: {bad}")
    used = frame.evidence_class != MISSING_CLASS
    incomplete = used & ((frame.value == "") | (frame.unit == "") | (frame.source == ""))
    if incomplete.any():
        raise ValueError(
            f"Registry rows lack value, unit or source: {frame.parameter_id[incomplete].tolist()}"
        )
    if ((~used) & (frame.value != "")).any():
        raise ValueError("A parameter marked missing must not carry a value")
    return frame
