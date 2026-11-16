"""Reproducible, explicitly synthetic search for plasma-hidden tissue changes."""

import hashlib
import json
from dataclasses import replace
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

from inflammappbpk.research_platform import Scenario, run_scenario

ROOT = Path(__file__).resolve().parents[1]


def compare(reference, candidate, region):
    ref, new = reference["curves"], candidate["curves"]
    tissue = region + "_free_interstitial_nmol_L"

    def auc(frame, col):
        return float(np.trapezoid(frame[col], frame.time_h))

    return {
        "plasma_auc_change_pct": 100 * (auc(new, "plasma_nmol_L") / auc(ref, "plasma_nmol_L") - 1),
        "tissue_auc_change_pct": 100 * (auc(new, tissue) / auc(ref, tissue) - 1),
        "plasma_curve_nrmse_pct": 100
        * float(
            np.sqrt(np.mean((new.plasma_nmol_L - ref.plasma_nmol_L) ** 2)) / ref.plasma_nmol_L.max()
        ),
        "mass_error_nmol": candidate["summary"]["max_mass_error_nmol"],
        "configuration_sha256": candidate["summary"]["configuration_sha256"],
    }


def main():
    out = ROOT / "results/discovery"
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for region, target in product(["colon", "small_intestine"], [0, 0.5]):
        base = Scenario(region=region, soluble_target=target)
        reference = run_scenario(base)
        for ps, lymph in product([0.5, 1, 2, 4], [0.25, 0.5, 1, 2]):
            config = replace(base, disease="regional_hypothesis", permeability=ps, lymph=lymph)
            candidate = run_scenario(config)
            rows.append(
                dict(
                    region=region,
                    target_nmol=target,
                    permeability=ps,
                    lymph=lymph,
                    **compare(reference, candidate, region),
                )
            )
    table = pd.DataFrame(rows)
    table.to_csv(out / "transport_grid.csv", index=False)
    eligible = table[(table.plasma_auc_change_pct.abs() <= 5) & (table.plasma_curve_nrmse_pct <= 5)]
    best = eligible.loc[eligible.tissue_auc_change_pct.abs().idxmax()].to_dict()
    checks = []
    for ka, uptake in product([0.005, 0.01, 0.02], [0.0005, 0.001, 0.002]):
        base = Scenario(
            region=best["region"], soluble_target=best["target_nmol"], ka=ka, uptake=uptake
        )
        config = replace(
            base,
            disease="regional_hypothesis",
            permeability=best["permeability"],
            lymph=best["lymph"],
        )
        checks.append(
            dict(
                ka=ka,
                uptake=uptake,
                **compare(run_scenario(base), run_scenario(config), base.region),
            )
        )
    pd.DataFrame(checks).to_csv(out / "robustness_grid.csv", index=False)
    # Preserve complete inputs and outputs for the selected pair.
    base = Scenario(region=best["region"], soluble_target=best["target_nmol"])
    candidate_config = replace(
        base, disease="regional_hypothesis", permeability=best["permeability"], lymph=best["lymph"]
    )
    for name, config in [("reference", base), ("candidate", candidate_config)]:
        run_scenario(config)["curves"].to_csv(out / f"{name}_curves.csv", index=False)
        (out / f"{name}_configuration.json").write_text(json.dumps(config.payload(), indent=2))
    report = {
        "classification": "MODEL-CONDITIONAL HYPOTHESIS; NOVELTY NOT ESTABLISHED",
        "design": "64 fixed scenarios, 2 regions, 2 target levels; 9 background checks",
        "selection_rule": "Largest absolute tissue AUC change with plasma AUC and NRMSE <=5%",
        "threshold_status": "Investigator-selected screening limits; not clinical equivalence",
        "best": best,
        "robustness": checks,
        "limitations": "Uncalibrated whole-body fixture; hypothetical modifiers; selected maximum "
        "is not an effect estimate or statistical test; no independent tissue validation.",
        "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "model_sha256": hashlib.sha256(
            (ROOT / "src/inflammappbpk/simulation/whole_body.py").read_bytes()
        ).hexdigest(),
        "next_experiment": "Paired serum and intestinal free/complex-resolved assays with "
        "dose times, recovery, tissue normalisation and independently measured transport.",
    }
    (out / "finding.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps({"best": best, "robustness_cases": len(checks)}, indent=2))


if __name__ == "__main__":
    main()
