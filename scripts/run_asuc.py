"""Run the pre-registered ASUC infliximab clearance study (synthetic) end to end.

Order: registry sync, E1, E2, calibration (B5, with hold-out and identifiability),
E3, E4, E5, then M5 (added after E1-E4; protocol M5 addendum). Results go to
results/asuc/ (git-ignored, reproducible); the figures cited
in docs/asuc/results.md are copied to docs/asuc/figures/.
Use ``--only e1 e2`` to run a subset (E3, E4 and E5 need the calibration output).
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path
from time import perf_counter

from inflammappbpk.asuc.experiments import (
    calibrate,
    e1_estimator_artefact,
    e2_dose_dependence,
    e3_cutoff_portability,
    e4_failure_signatures,
    e5_residual_exposure,
    m5_fcrn,
)
from inflammappbpk.asuc.parameters import sync_registry

ROOT = Path(__file__).resolve().parents[1]
STEPS = {
    "e1": e1_estimator_artefact.run,
    "e2": e2_dose_dependence.run,
    "calibration": calibrate.run,
    "e3": e3_cutoff_portability.run,
    "e4": e4_failure_signatures.run,
    "e5": e5_residual_exposure.run,
    "m5": m5_fcrn.run,  # added after E1-E4 (protocol M5 addendum); reduced calibration
}
FIGURES = [
    "e1_estimator_artefact/bias_heatmap_day3",
    "e1_estimator_artefact/estimate_vs_true_q",
    "e2_dose_dependence/dose_dependence",
    "calibration/true_clearance_posterior",
    "e3_cutoff_portability/kappa_by_albumin_link",
    "e4_failure_signatures/classifier_auroc",
    "e5_residual_exposure/residual_exposure",
    "m5/m5_fcrn",
]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--only", nargs="*", choices=list(STEPS), help="steps to run (default: all)"
    )
    arguments = parser.parse_args()
    print(f"Registry rows mirrored: {sync_registry()}", flush=True)
    timing_file = ROOT / "results/asuc/timings.json"
    # Keep the timings of steps that are not rerun (the calibration takes ~45 min).
    timings = json.loads(timing_file.read_text()) if timing_file.exists() else {}
    for name in arguments.only or list(STEPS):
        start = perf_counter()
        STEPS[name]()
        timings[name] = round(perf_counter() - start, 1)
        print(f"{name}: done in {timings[name]} s", flush=True)
    target = ROOT / "docs/asuc/figures"
    target.mkdir(parents=True, exist_ok=True)
    for stem in FIGURES:
        for suffix in (".png", ".svg"):
            source = ROOT / "results/asuc" / (stem + suffix)
            if source.exists():
                shutil.copyfile(source, target / (Path(stem).name + suffix))
    timing_file.write_text(json.dumps(timings, indent=2) + "\n")


if __name__ == "__main__":
    main()
