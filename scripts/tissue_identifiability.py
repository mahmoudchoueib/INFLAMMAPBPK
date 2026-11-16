"""Reproduce the tissue ambiguity counterexample and synthetic design screen."""

import hashlib
import json
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.figure import Figure

from inflammappbpk.tissue_exposure import (
    RATE_NAMES,
    TissueParameters,
    design_screen,
    equivalent_parameters,
    sensitivity_audit,
    simulate,
)

ROOT = Path(__file__).resolve().parents[1]


def main():
    out = ROOT / "results/tissue_identifiability"
    out.mkdir(parents=True, exist_ok=True)
    p = TissueParameters()
    times = np.linspace(0, 56, 225)
    family, curves = [], []
    for q in np.linspace(0.005, 0.06, 41):
        parameters = equivalent_parameters(p, q)
        run = simulate(parameters, times)
        family.append(
            {
                **asdict(parameters),
                "free_auc": run.free_auc.iloc[-1],
                "bound_auc": run.bound_auc.iloc[-1],
            }
        )
        curves.append(run.assign(member=len(family) - 1))
    table = pd.DataFrame(family)
    all_curves = pd.concat(curves, ignore_index=True)
    table.to_csv(out / "equivalent_models.csv", index=False)
    all_curves.to_csv(out / "trajectories.csv", index=False)
    design_raw, ranked = design_screen()
    design_raw.to_csv(out / "design_backgrounds.csv", index=False)
    ranked.to_csv(out / "design_ranking.csv", index=False)
    best = ranked[ranked.channel == "free"].iloc[0]
    checks = []
    for half in [8.75, 14, 21, 26]:
        for scale in [0.5, 1, 2]:
            base = replace(p, **{n: getattr(p, n) * scale for n in RATE_NAMES})
            a = simulate(equivalent_parameters(base, 0.005 * scale), times, half)
            b = simulate(equivalent_parameters(base, 0.06 * scale), times, half)
            checks.append(
                {
                    "half_life": half,
                    "rate_scale": scale,
                    "max_biopsy_difference": float(np.max(abs(a.biopsy - b.biopsy))),
                    "free_auc_ratio": float(a.free_auc.iloc[-1] / b.free_auc.iloc[-1]),
                    "max_balance_error": float(
                        max(a.balance_error.abs().max(), b.balance_error.abs().max())
                    ),
                }
            )
    pd.DataFrame(checks).to_csv(out / "robustness.csv", index=False)
    noise_checks = []
    for cv in [0.1, 0.15, 0.3]:
        for floor in [0.05, 0.1, 0.5]:
            _, rank = design_screen(cv, floor)
            top = rank[rank.channel == "free"].iloc[0]
            noise_checks.append(
                {
                    "cv": cv,
                    "noise_floor": floor,
                    "best_day": float(top.day),
                    "worst_case_separation": float(top.worst_case_separation),
                }
            )
    pd.DataFrame(noise_checks).to_csv(out / "noise_sensitivity.csv", index=False)
    sparse = [0.5, 1, 3, 7, 14, 28, 56]
    report = {
        "classification": "SYNTHETIC STRUCTURAL COUNTEREXAMPLE; CLINICAL NOVELTY UNESTABLISHED",
        "reference_parameters": asdict(p),
        "rate_units": "1/day",
        "concentration_units": "hypothetical tissue-equivalent ug/mL",
        "input": {
            "half_life_day": 26,
            "initial_plasma": 20,
            "horizon_day": 56,
            "initial_tissue": "empty",
            "status": "prescribed terminal-phase driver",
        },
        "family_members": len(table),
        "free_auc_fold_range": float(table.free_auc.max() / table.free_auc.min()),
        "max_biopsy_difference": max(x["max_biopsy_difference"] for x in checks),
        "max_balance_error": max(x["max_balance_error"] for x in checks),
        "robustness_cases": len(checks),
        "robustness_auc_fold_range": [
            min(x["free_auc_ratio"] for x in checks),
            max(x["free_auc_ratio"] for x in checks),
        ],
        "biopsy_only_sensitivity": sensitivity_audit(p, sparse),
        "biopsy_plus_free_sensitivity": sensitivity_audit(p, sparse, float(best.day)),
        "unknown_assay_biopsy_sensitivity": sensitivity_audit(
            p, sparse, include_assay_nuisance=True
        ),
        "unknown_assay_plus_free_sensitivity": sensitivity_audit(
            p, sparse, float(best.day), include_assay_nuisance=True
        ),
        "candidate_free_sample_day": float(best.day),
        "noise_assumptions": {
            "cv": 0.15,
            "floor_ug_mL": 0.1,
            "status": "hypothetical, independent errors",
        },
        "noise_sensitivity": noise_checks,
        "limits": [
            "All local rates and assay fractions are hypothetical",
            "Equal detection of free and bound drug is assumed for the counterexample",
            "Local rank holds assay quantities known and assumes calibrated free readout",
            "No saturable target, receptor occupancy, trafficking or efficacy model",
            "External plasma forcing has no tissue-to-plasma feedback",
            "Separation score is not power, a p-value or a patient sampling recommendation",
            "Published aggregate tissue medians were not used as individual training data",
        ],
        "code_sha256": {
            name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
            for name in [
                "src/inflammappbpk/tissue_exposure.py",
                "scripts/tissue_identifiability.py",
            ]
        },
    }
    (out / "finding.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    figure = Figure(figsize=(12, 4.5), layout="constrained")
    axes = figure.subplots(1, 2)
    for i, label in [(0, "Low internalisation"), (40, "High internalisation")]:
        frame = all_curves[all_curves.member == i]
        axes[0].plot(frame.day, frame.biopsy, label=label, linestyle="--" if i else "-")
        axes[1].plot(frame.day, frame.free, label=label)
    for ax, title in zip(
        axes,
        ["Indistinguishable total-biopsy signal", "Different latent free tissue concentration"],
    ):
        ax.set(title=title, xlabel="Days", ylabel="Hypothetical ug/mL")
        ax.grid(alpha=0.2)
        ax.legend()
    figure.suptitle("Synthetic counterexample: equal assays do not identify free exposure")
    figure.savefig(out / "counterexample.png", dpi=160)
    figure.savefig(out / "counterexample.svg")
    print(
        json.dumps(
            {
                k: report[k]
                for k in [
                    "free_auc_fold_range",
                    "max_biopsy_difference",
                    "max_balance_error",
                    "candidate_free_sample_day",
                    "robustness_auc_fold_range",
                ]
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
