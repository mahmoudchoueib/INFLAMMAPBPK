"""Extract aggregate observed PK and the published comparator, preserving provenance."""

import json
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def main():
    path = ROOT / "data/raw/tissue_identifiability/Parikh2026_supplement.docx"
    with zipfile.ZipFile(path) as archive:
        document = ET.fromstring(archive.read("word/document.xml"))
    ns = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}
    tables = []
    for table in document.findall(".//w:tbl", ns):
        tables.append(
            [
                [
                    "".join(t.text or "" for t in cell.findall(".//w:t", ns))
                    for cell in row.findall("w:tc", ns)
                ]
                for row in table.findall("w:tr", ns)
            ]
        )
    if len(tables) != 2 or any(len(t) != 7 for t in tables):
        raise ValueError("Supplement layout differs from the reviewed two-table document")
    records = []
    endpoint_sets = [
        ["Cmax_day1", "AUC_day0_14", "Cmax_day43", "AUC_day43_57", "AUC_day43_71", "AUC_day43_99"],
        ["Ctrough_day14", "Ctrough_day98", "Ctrough_day154", "Ctrough_day210", "Ctrough_day420"],
    ]
    source = json.loads(
        (ROOT / "data/metadata/tissue_identifiability_sources.json").read_text("utf-8")
    )[0]
    for index, table in enumerate(tables):
        for start in [1, 4]:
            observed, predicted, ratios = table[start : start + 3]
            offset = 2 if index == 0 else 3
            if not observed[offset - 1].startswith("Observed"):
                raise ValueError("Expected observed row")
            if predicted[offset - 1] != "Predicted":
                raise ValueError("Expected published prediction row")
            original = (
                "Kobayashi et al. reference 34"
                if index == 0
                else ("NCT02039505" if observed[0] == "UC" else "NCT02038920")
            )
            for endpoint, obs, pred, ratio in zip(
                endpoint_sets[index],
                observed[offset:],
                predicted[offset:],
                ratios[offset:],
                strict=True,
            ):
                obs, pred, ratio = float(obs), float(pred), float(ratio)
                if abs(pred / obs - ratio) > 0.011:
                    raise ValueError("Reported ratio does not match extracted values")
                records.append(
                    {
                        "biologic": "vedolizumab",
                        "table": f"S{index + 1}",
                        "population": "Japanese adults; "
                        + (
                            "mild-to-moderate UC"
                            if index == 0
                            else "moderate-to-severe " + observed[0]
                        ),
                        "dose_mg": int(observed[0 if index == 0 else 1]),
                        "endpoint": endpoint,
                        "observed_mean": obs,
                        "published_model_prediction": pred,
                        "published_prediction_over_observed": ratio,
                        "unit": "ug*day/mL" if endpoint.startswith("AUC") else "ug/mL",
                        "original_source": original,
                        "extraction_source": "10.1007/s40262-026-01682-w supplement",
                        "endpoint_audit": (
                            "Primary Kobayashi Table 2 corrects S1 interval labels: "
                            "865/1863 are 28-day and 1154/2621 are 56-day AUC "
                            "after day-43 dose; raw labels preserved; published comparator "
                            "prediction windows unverified and not used for fitting"
                            if index == 0 and endpoint in ["AUC_day43_71", "AUC_day43_99"]
                            else "As reported"
                        ),
                        "primary_endpoint_source": "https://doi.org/10.1002/jcph.1307"
                        if index == 0
                        else original,
                        "source_url": source["url"],
                        "source_sha256": source["sha256"],
                        "role": "Aggregate benchmark candidate; not tissue or patient data",
                        "model_owner": "Parikh et al.; not InflammaPBPK",
                        "split_status": (
                            "external_evaluation; previously inspected aggregates"
                            if index == 1
                            else (
                                "development; n=3 aggregate cohort"
                                if start == 1
                                else "within_study_check; n=6 aggregate cohort"
                            )
                        ),
                    }
                )
    output = ROOT / "data/benchmarks/vedolizumab_japanese_aggregate_pk.csv"
    pd.DataFrame(records).to_csv(output, index=False)
    print(f"Extracted {len(records)} aggregate endpoints; all reported ratios verified")


if __name__ == "__main__":
    main()
