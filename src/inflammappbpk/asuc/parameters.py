"""Sourced parameter table of the ASUC study (data/asuc/parameters.csv).

The CSV is the single source of truth: every value used by the estimators and
truth models is read from it, and ``sync_registry`` mirrors the rows into the
project-wide parameter registry.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from functools import lru_cache
from math import isfinite, nan

import pandas as pd

from inflammappbpk.parameters import EVIDENCE_CLASSES
from inflammappbpk.paths import data_root

#: Evidence class -> status used in the project-wide registry.
_CLASS_TO_STATUS = {
    "measured": "published_measurement",
    "literature estimate": "published_population_estimate",
    "fitted here": "limited_reduced_model_estimate",
    "assumed": "explicit_assumption",
    "hypothesis": "explicit_hypothesis",
}


@dataclass(frozen=True)
class Parameter:
    """One sourced parameter: value and optional plausible range in ``unit``."""

    parameter_id: str
    name: str
    value: float
    lower: float
    upper: float
    unit: str
    evidence_class: str
    source: str
    locator: str
    note: str

    @property
    def has_range(self) -> bool:
        """True if both bounds of the plausible range are given."""
        return isfinite(self.lower) and isfinite(self.upper)


def _number(text: str) -> float:
    return float(text) if text != "" else nan


@lru_cache(maxsize=1)
def load_parameters() -> dict[str, Parameter]:
    """Read and validate the ASUC parameter table, keyed by parameter identifier."""
    frame = pd.read_csv(data_root() / "asuc/parameters.csv", dtype=str, keep_default_na=False)
    if frame.parameter_id.duplicated().any():
        raise ValueError("Duplicate ASUC parameter identifiers")
    table: dict[str, Parameter] = {}
    for row in frame.itertuples(index=False):
        item = Parameter(
            row.parameter_id,
            row.name,
            _number(row.value),
            _number(row.lower),
            _number(row.upper),
            row.unit,
            row.evidence_class,
            row.source,
            row.locator,
            row.note,
        )
        if item.evidence_class not in EVIDENCE_CLASSES:
            raise ValueError(f"{item.parameter_id}: unknown evidence class")
        if not isfinite(item.value) or not item.unit or not item.source:
            raise ValueError(f"{item.parameter_id}: value, unit and source are required")
        if item.has_range and not item.lower <= item.value <= item.upper:
            raise ValueError(f"{item.parameter_id}: value outside its stated range")
        table[item.parameter_id] = item
    return table


def value(parameter_id: str) -> float:
    """Value of a parameter in the unit recorded in the table."""
    return load_parameters()[parameter_id].value


def bounds(parameter_id: str) -> tuple[float, float]:
    """Plausible range (lower, upper) of a parameter; an error if none is recorded."""
    item = load_parameters()[parameter_id]
    if not item.has_range:
        raise ValueError(f"{parameter_id} has no recorded range")
    return item.lower, item.upper


def sync_registry() -> int:
    """Mirror the ASUC table into data/metadata/parameter_registry.csv.

    Existing ``ASUC_`` rows are replaced; all other rows are kept. Returns the
    number of ASUC rows written.
    """
    path = data_root() / "metadata/parameter_registry.csv"
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        fields = list(reader.fieldnames or [])
        rows = [row for row in reader if not row["parameter_id"].startswith("ASUC_")]
    for item in load_parameters().values():
        row = dict.fromkeys(fields, "")
        uncertainty = f"plausible range {item.lower:g} to {item.upper:g}" if item.has_range else ""
        row.update(
            parameter_id=item.parameter_id,
            name=item.name,
            value=repr(item.value),
            unit=item.unit,
            species="Human" if item.evidence_class == "literature estimate" else "None (synthetic)",
            molecule="infliximab",
            condition="acute severe ulcerative colitis study (synthetic virtual patients)",
            source=item.source,
            locator=item.locator or "see source",
            status=_CLASS_TO_STATUS[item.evidence_class],
            uncertainty=uncertainty or "not quantified",
            transformation="none",
            intended_use=item.note or "ASUC clearance study",
            human_adalimumab_default="no",
            evidence_class=item.evidence_class,
        )
        rows.append(row)
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return len(load_parameters())
