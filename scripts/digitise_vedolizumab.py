"""Reproducible coordinate-to-data conversion; never sample the model prediction line."""

import hashlib
import json
import zipfile
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def main():
    spec = json.loads((ROOT / "configs/vedolizumab_digitisation.json").read_text())
    # Read directly from the acquired source archive, so a clean reproduction
    # does not depend on a manually extracted inspection image.
    with zipfile.ZipFile(
        ROOT / "data/raw/tissue_identifiability/Parikh2026_supplement.docx"
    ) as archive:
        image_bytes = archive.read("word/media/" + Path(spec["image_path"]).name)
    image_hash = hashlib.sha256(image_bytes).hexdigest()
    rows = []
    for panel in spec["panels"]:
        (x0, t0), (x1, t1) = panel["x_axis"]
        (y0, c0), (y1, c1) = panel["y_axis"]
        dt = (t1 - t0) / (x1 - x0)
        dlog = (c1 - c0) / (y1 - y0)
        for x, y, phase in panel["points"]:
            raw_time = t0 + (x - x0) * dt - 1
            time = raw_time
            side = "post"
            if phase == "pre_second":
                time, side = 14.0, "pre"
            elif phase == "pre_third":
                time, side = 42.0, "pre"
            elif phase == "post_first":
                time = 0.125
            elif phase == "post_second":
                time = max(raw_time, 14 + 0.125)
            elif phase == "post_third":
                time = max(raw_time, 42 + 0.125)
            value = 10 ** (c0 + (y - y0) * dlog)
            rows.append(
                {
                    "study_id": "Kobayashi2019",
                    "dose_mg": panel["dose_mg"],
                    "n": panel["n"],
                    "population": "Japanese mild-to-moderate UC",
                    "time_day": time,
                    "raw_digitised_time_day": raw_time,
                    "event_side": side,
                    "value_ug_mL": value,
                    "pixel_x": x,
                    "pixel_y": y,
                    "phase": phase,
                    "time_pixel_uncertainty_day": spec["pixel_uncertainty"] * dt,
                    "concentration_digitisation_factor": 10 ** abs(2 * dlog),
                    "time_resolution_note": "Near-dose timing is approximate, see config",
                    "split": panel["split"],
                    "observation": "digitised aggregate mean",
                    "source_doi": spec["source_doi"],
                    "image_sha256": image_hash,
                }
            )
    pd.DataFrame(rows).to_csv(
        ROOT / "data/benchmarks/vedolizumab_digitised_profiles.csv", index=False
    )
    print(f"Curated {len(rows)} observed profile points with pixel provenance")


if __name__ == "__main__":
    main()
