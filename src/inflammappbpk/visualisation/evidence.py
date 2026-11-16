"""A local-file-aware union of source records, without changing historical audits."""

import json
from pathlib import Path

import pandas as pd

PRIORITIES = [
    {
        "Priority": "01 · Critical",
        "Data to obtain": "Matched intestinal biopsy and serum PK",
        "Why it matters": (
            "Test the central claim: can inflammation-informed PBPK predict intestinal exposure?"
        ),
        "Minimum useful package": (
            "Known regimen and sampling times; paired serum; segment and activity; "
            "intact/free/total analyte; tissue mass, residual blood and assay recovery; LLOQ "
            "and ADA interference."
        ),
        "Decision enabled": "Independent tissue validation with a prespecified observation model.",
    },
    {
        "Priority": "02 · High",
        "Data to obtain": "Individual human concentration–time profiles",
        "Why it matters": (
            "Separate absorption, apparent clearance and variability beyond five correlated "
            "NCA summaries."
        ),
        "Minimum useful package": (
            "SC and, if available, IV profiles; dose history; timestamps; body weight, "
            "albumin, CRP and ADA; assay definition and below-LLOQ records."
        ),
        "Decision enabled": (
            "Estimate identifiable parameters and evaluate on an entirely unseen cohort."
        ),
    },
    {
        "Priority": "03 · High",
        "Data to obtain": "Regional vascular and lymphatic physiology",
        "Why it matters": (
            "Replace hypothetical inflammation multipliers with externally measured constraints."
        ),
        "Minimum useful package": (
            "Segment-specific blood and lymph flow, permeability and interstitial volumes "
            "with disease state, methods, units and uncertainty."
        ),
        "Decision enabled": (
            "Test regional transport hypotheses without tuning to validation biopsies."
        ),
    },
    {
        "Priority": "04 · High",
        "Data to obtain": "Functional FcRn and TNF kinetics",
        "Why it matters": "Constrain salvage, binding, complex clearance and internalisation.",
        "Minimum useful package": (
            "Drug-specific association/dissociation and pH dependence; receptor capacity; TNF "
            "turnover; soluble/membrane assay definitions and tissue context."
        ),
        "Decision enabled": "Assess whether added mechanisms are supported and identifiable.",
    },
    {
        "Priority": "05 · High",
        "Data to obtain": "Independent infliximab PK and tissue cohort",
        "Why it matters": "Test cross-biologic transfer; the current IV scaffold is hypothetical.",
        "Minimum useful package": (
            "Full infusion histories and concentrations, matched biopsies if available, "
            "covariates, ADA and molecule-specific kinetic evidence."
        ),
        "Decision enabled": (
            "Implement infusion and drug-specific parameters before external transfer evaluation."
        ),
    },
    {
        "Priority": "06 · Supporting",
        "Data to obtain": "TAURUS processed expression and donor metadata",
        "Why it matters": (
            "Generate regional mechanistic hypotheses with a defensible protein/function link."
        ),
        "Minimum useful package": (
            "Verified accession and licence; processed matrices; donor, segment and activity "
            "metadata; matched protein/function evidence."
        ),
        "Decision enabled": (
            "Explore donor-aware hypotheses; transcripts alone do not set kinetic rates."
        ),
    },
]


def source_catalogue(root: Path):
    """Union registry, acquisition manifests and current benchmark paths by local path."""
    records: dict[str, dict] = {}

    def add(spec, origin):
        path = spec.get("local_path", spec.get("path", ""))
        if not path:
            return
        record = records.setdefault(
            path,
            {
                "Source": spec.get("id", spec.get("dataset_id", Path(path).stem)),
                "Description / use": "",
                "Local file": path,
                "Source URL": "",
                "Historical record": "",
                "Provenance records": "",
                "Recorded SHA256": "",
            },
        )
        for source, target in [
            ("url", "Source URL"),
            ("description", "Description / use"),
            ("note", "Description / use"),
            ("reason", "Description / use"),
            ("status", "Historical record"),
            ("retrieval_status", "Historical record"),
            ("sha256", "Recorded SHA256"),
        ]:
            value = spec.get(source)
            if value and str(value) != "nan":
                record[target] = str(value)
        date = spec.get("checked_date_utc", spec.get("retrieved_utc_date"))
        if date:
            record["Historical record"] = "Acquisition recorded " + date
        record["Provenance records"] += ("; " if record["Provenance records"] else "") + origin

    registry = root / "data/metadata/dataset_registry.csv"
    if registry.is_file():
        for spec in pd.read_csv(registry).fillna("").to_dict("records"):
            add(spec, "dataset registry")
    for path in [
        "configs/sources.json",
        "data/metadata/chunk2_sources.json",
        "data/metadata/chunk3_sources.json",
        "data/metadata/biologic_source_manifest.json",
        "data/metadata/tissue_identifiability_sources.json",
        "configs/public_benchmark_manifest.json",
    ]:
        target = root / path
        if target.is_file():
            for spec in json.loads(target.read_text("utf-8")):
                add(spec, path)
    for record in records.values():
        local = root / record["Local file"]
        record["Available here"] = "Present" if local.is_file() else "Not in this checkout"
        record["Size (KB)"] = round(local.stat().st_size / 1024, 1) if local.is_file() else 0.0
    return pd.DataFrame(records.values()).sort_values(["Available here", "Source"])
