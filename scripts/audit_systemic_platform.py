"""Reproduce the five-step research milestone and assay-selection counterexample."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

from inflammappbpk.measurement_design import ensemble, filter_candidates, rank_measurements
from inflammappbpk.provenance import write_metadata
from inflammappbpk.surrogate import load_surrogate
from inflammappbpk.systemic import PKParameters, default_schedule, registry

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/platform"


def main():
    systemic = json.loads((OUT / "systemic_evaluation.json").read_text())
    ml = json.loads((OUT / "surrogate_audit.json").read_text())
    fit = json.loads((OUT / "vedolizumab_frozen_fit.json").read_text())
    for path, expected in fit["input_hashes"].items():
        if hashlib.sha256((ROOT / path).read_bytes()).hexdigest() != expected:
            raise RuntimeError("Fit inputs changed: " + path)
    load_surrogate()  # Checks audit, simulator, fit and trained-model fingerprints.
    # batched=False keeps the per-candidate solves that produced the recorded
    # 12 November numbers. The faster batched path changes one diagnostic, the
    # equivalence-family biopsy difference (1.96e-07 -> 9.7e-13, interpolation noise
    # rather than model behaviour); switching needs the author's approval
    # (docs/audit/issues.md, A4-01).
    curves, metadata = ensemble(
        PKParameters(**fit["parameters"]),
        default_schedule("vedolizumab"),
        np.linspace(0, 168, 673),
        batched=False,
    )
    ref = curves[curves.candidate == "reference"]
    days = np.array([14, 56, 112])
    values = np.interp(days, ref.day, ref.biopsy)
    observations = pd.DataFrame(
        {
            "day": days,
            "channel": "biopsy",
            "value": values,
            "sd": np.sqrt((0.15 * values) ** 2 + 0.1**2),
        }
    )
    audit = filter_candidates(curves, observations)
    accepted = audit.loc[audit.accepted, "candidate"].tolist()
    options = np.linspace(7, 168, 24)
    chosen, design = rank_measurements(
        curves,
        accepted,
        options,
        ["biopsy", "free"],
        budget=4,
        costs={"biopsy": 1, "free": 2},
        minimum_gap=7,
    )
    total_only, total_design = rank_measurements(curves, accepted, options, ["biopsy"], budget=4)
    followup = []
    for row in chosen.itertuples():
        value = float(np.interp(row.day, ref.day, ref[row.channel]))
        followup.append(
            {
                "day": row.day,
                "channel": row.channel,
                "value": value,
                "sd": np.sqrt((0.15 * value) ** 2 + 0.1**2),
            }
        )
    after = filter_candidates(curves, pd.concat([observations, pd.DataFrame(followup)]))
    retained = after.loc[after.accepted, "candidate"].tolist()
    aucs = curves.groupby("candidate").free_auc.last()
    before_range = [float(aucs[accepted].min()), float(aucs[accepted].max())]
    after_range = [float(aucs[retained].min()), float(aucs[retained].max())]
    eq = curves[curves.candidate.str.startswith("equivalent_")]
    eq_aucs = eq.groupby("candidate").free_auc.last()
    comparison = eq.pivot(index="day", columns="candidate", values="biopsy")
    equivalent_difference = float((comparison.max(axis=1) - comparison.min(axis=1)).max())
    experiment = {
        "kind": "Synthetic expected-observation experiment; not patients or a power study",
        "compatible_before": len(accepted),
        "compatible_after": len(retained),
        "free_auc_before": before_range,
        "free_auc_after": after_range,
        "free_auc_unit": "ug*day/mL (hypothetical tissue-equivalent)",
        "fold_before": before_range[1] / before_range[0],
        "fold_after": after_range[1] / after_range[0],
        "reference_retained": "reference" in retained,
        "equivalent_family_biopsy_max_difference": equivalent_difference,
        "equivalent_family_free_auc_fold": float(eq_aucs.max() / eq_aucs.min()),
        "selected": chosen.to_dict("records"),
        "design": design,
        "total_only_design": total_design,
        "limits": "Finite candidate grid; known synthetic truth; ideal expected assay values; "
        "noise assumption 15% CV plus 0.1 ug/mL; no target-engagement inference",
    }
    curves.to_csv(OUT / "tissue_candidate_trajectories.csv", index=False)
    metadata.merge(audit, on="candidate").to_csv(OUT / "tissue_candidate_audit.csv", index=False)
    chosen.to_csv(OUT / "selected_measurements.csv", index=False)
    observations.to_csv(ROOT / "data/templates/synthetic_assay_observations.csv", index=False)
    ref[["day", "plasma"]].iloc[::8].to_csv(
        ROOT / "data/templates/synthetic_measured_plasma.csv", index=False
    )
    (OUT / "measurement_experiment.json").write_text(json.dumps(experiment, indent=2))
    numerical = pd.read_csv(OUT / "numerical_audit.csv")
    data = pd.read_csv(ROOT / "data/benchmarks/vedolizumab_japanese_aggregate_pk.csv")
    profiles = pd.read_csv(ROOT / "data/benchmarks/vedolizumab_digitised_profiles.csv")
    checks = pd.read_csv(OUT / "cross_biologic_checks.csv")
    steps = {
        "1_vedolizumab_systemic": bool(
            systemic["external_screen_passed"] and len(data) == 22 and len(profiles) == 25
        ),
        "2_systemic_to_tissue": bool(
            equivalent_difference < 1e-5 and experiment["equivalent_family_free_auc_fold"] > 2
        ),
        "3_four_biologic_modules": bool(
            len(registry()) == 4
            and numerical.max_systemic_mass_error_mg.max() < 1e-6
            and numerical.max_local_balance_error.max() < 1e-6
            and checks.ratio.between(0.5, 2).all()
        ),
        "4_constrained_measurement_selection": bool(
            not chosen.empty
            and total_only.empty
            and chosen.cost.sum() <= 4
            and experiment["reference_retained"]
            and experiment["fold_after"] < experiment["fold_before"]
        ),
        "5_synthetic_surrogate": bool(ml["passed"]),
    }
    report = {
        "status": "passed" if all(steps.values()) else "failed",
        "steps": steps,
        "scope": "Functional research milestone; clinical and tissue validation remain false",
        "clinical_validation": False,
        "tissue_validation": False,
        "measurement_experiment": experiment,
        "source_parameter_registry": "data/metadata/systemic_models.json",
        "acceptance_plan": "configs/platform_acceptance.json",
    }
    (OUT / "five_step_audit.json").write_text(json.dumps(report, indent=2))
    write_metadata(
        OUT / "five_step_audit.json", config=ROOT / "configs/platform_acceptance.json", seed=None
    )
    print(json.dumps(report, indent=2))
    if not all(steps.values()):
        raise RuntimeError("Platform milestone gate failed")


if __name__ == "__main__":
    main()
