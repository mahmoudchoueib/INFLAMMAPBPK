"""E3 - are the pre-dose (>= 0.627) and on-treatment (>= 0.62 L/day) cut-offs interchangeable?

Synthetic. Pre-registered in docs/asuc/protocol.md, section 6. Uses the parameter
sets accepted in the calibration. The relation between albumin and true clearance
in ASUC is unknown, so the albumin exponent is varied.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from inflammappbpk.asuc.experiments.common import (
    MUTED,
    SERIES,
    new_figure,
    output_dir,
    save_figure,
    write_json,
    write_summary,
    write_table,
)
from inflammappbpk.asuc.parameters import value
from inflammappbpk.asuc.vpop import (
    HYPERPARAMETERS,
    assign_salvage,
    sample_covariates,
    simulate_trial,
)
from inflammappbpk.paths import project_root

SEED = 20261117
MODELS = ("M0", "M3")
#: Albumin exponents of true clearance: none, weak, Berends 2019 (1.13), Fasanmade 2009 (1.54).
ALBUMIN_EXPONENTS = (0.0, 0.5, 1.13, 1.54)
PARAMETER_SETS = 40
PATIENTS_PER_SET = 250
KAPPA_REFUTED, KAPPA_SUPPORTED = 0.6, 0.8


def cohen_kappa(a: np.ndarray, b: np.ndarray) -> float:
    """Cohen's kappa of two boolean classifications (NaN if both are the same constant)."""
    a, b = np.asarray(a, dtype=bool), np.asarray(b, dtype=bool)
    observed = float(np.mean(a == b))
    expected = float(a.mean() * b.mean() + (1 - a.mean()) * (1 - b.mean()))
    return float("nan") if expected >= 1.0 else (observed - expected) / (1.0 - expected)


def _scenario(
    model_id: str, exponent: float, female_factor: float, rng: np.random.Generator
) -> dict[str, Any]:
    path = project_root() / "results/asuc/calibration" / f"accepted_{model_id}.csv"
    accepted = pd.read_csv(path).sort_values("distance").head(PARAMETER_SETS)
    n = len(accepted) * PATIENTS_PER_SET
    hyper = {
        name: np.repeat(accepted[name].to_numpy(), PATIENTS_PER_SET)
        for name in HYPERPARAMETERS
        if name in accepted  # calibration files written before M5 lack its parameters
    }
    covariates = sample_covariates(n, rng)
    salvage = assign_salvage(n, rng)
    first = simulate_trial(
        model_id,
        hyper,
        covariates,
        np.full(n, 5.0),
        rng,
        salvage_mg_kg=salvage,
        albumin_exponent=exponent,
        female_cl_factor=female_factor,
    )
    second = simulate_trial(
        model_id,
        hyper,
        covariates,
        np.full(n, 10.0),
        rng,
        salvage_mg_kg=salvage,
        parameters=first.parameters,
    )
    predose = first.predose()
    true_cl = first.truth.oracle_clearance(0.0, 7.0)["total"]
    on5, on10 = first.estimates()["early"], second.estimates()["early"]
    cut_pre, cut_on = value("ASUC_CUT_PREDOSE"), value("ASUC_CUT_ONTREATMENT")
    high_pre, high5, high10 = predose >= cut_pre, on5 >= cut_on, on10 >= cut_on
    mixed = np.where(rng.uniform(size=n) < 91 / 135, on5, on10)  # trial allocation 91 : 44
    high_mixed = mixed >= cut_on
    true_high = true_cl >= np.median(true_cl)

    def spearman(x: np.ndarray, y: np.ndarray) -> float:
        return float(pd.Series(x).corr(pd.Series(y), method="spearman"))

    matched_threshold = float(np.quantile(on10, 1.0 - high5.mean()))
    return {
        "model": model_id,
        "albumin_exponent": exponent,
        "female_clearance_factor": female_factor,
        "patients": int(n),
        "true_clearance_median": float(np.median(true_cl)),
        "predose_formula_median": float(np.median(predose)),
        "on_treatment_median_5": float(np.median(on5)),
        "on_treatment_median_10": float(np.median(on10)),
        "share_high_predose": float(high_pre.mean()),
        "share_high_on_treatment_5": float(high5.mean()),
        "share_high_on_treatment_10": float(high10.mean()),
        "kappa_predose_vs_on_treatment_5": cohen_kappa(high_pre, high5),
        "kappa_predose_vs_on_treatment_10": cohen_kappa(high_pre, high10),
        "kappa_predose_vs_on_treatment_trial_mix": cohen_kappa(high_pre, high_mixed),
        "misclassification_predose_vs_on_treatment_trial_mix": float(
            np.mean(high_pre != high_mixed)
        ),
        "share_classified_differently_by_dose": float(np.mean(high5 != high10)),
        "kappa_on_treatment_5_vs_10": cohen_kappa(high5, high10),
        "threshold_at_10_matching_0.62_at_5": matched_threshold,
        "spearman_predose_vs_true": spearman(predose, true_cl),
        "spearman_on_treatment_5_vs_true": spearman(on5, true_cl),
        "kappa_predose_vs_true_upper_half": cohen_kappa(high_pre, true_high),
        "kappa_on_treatment_5_vs_true_upper_half": cohen_kappa(high5, true_high),
        "share_true_clearance_at_least_0.62": float(np.mean(true_cl >= cut_on)),
    }


def run() -> dict[str, Any]:
    """Run E3 and write results/asuc/e3_cutoff_portability; return the summary."""
    out = output_dir("e3_cutoff_portability")
    rng = np.random.default_rng(SEED)
    config = {
        "models": MODELS,
        "albumin_exponents": ALBUMIN_EXPONENTS,
        "parameter_sets": PARAMETER_SETS,
        "patients_per_set": PATIENTS_PER_SET,
    }
    rows = [
        _scenario(model_id, exponent, 1.0, rng)
        for model_id in MODELS
        for exponent in ALBUMIN_EXPONENTS
    ]
    # "Fasanmade world": true clearance follows the pre-dose formula's own covariates.
    rows += [_scenario(model_id, 1.54, value("ASUC_BAT_FEMALE"), rng) for model_id in MODELS]
    table = pd.DataFrame(rows)
    write_table(out / "scenarios.csv", table, config=config, seed=SEED)
    kappas = table.kappa_predose_vs_on_treatment_trial_mix
    if (kappas < KAPPA_REFUTED).all():
        verdict = "refuted"
    elif (kappas >= KAPPA_SUPPORTED).all():
        verdict = "supported"
    else:
        verdict = "scenario-dependent"
    summary: dict[str, Any] = {
        "experiment": "E3 cut-off portability",
        "criterion": "Interchangeability refuted if kappa < 0.6 in every scenario; supported if >= 0.8 in every scenario.",
        "verdict_interchangeable": verdict,
        "kappa_range": [float(kappas.min()), float(kappas.max())],
        "misclassification_range": [
            float(table.misclassification_predose_vs_on_treatment_trial_mix.min()),
            float(table.misclassification_predose_vs_on_treatment_trial_mix.max()),
        ],
        "share_classified_differently_by_dose_range": [
            float(table.share_classified_differently_by_dose.min()),
            float(table.share_classified_differently_by_dose.max()),
        ],
        "threshold_at_10_matching_0.62_at_5_range": [
            float(table["threshold_at_10_matching_0.62_at_5"].min()),
            float(table["threshold_at_10_matching_0.62_at_5"].max()),
        ],
        "scenarios": rows,
    }
    write_json(out / "summary.json", summary, config=config, seed=SEED)

    figure, axis = new_figure(7.4, 4.0)
    base = table[table.female_clearance_factor == 1.0]
    for color, model_id in zip(SERIES, MODELS, strict=False):
        part = base[base.model == model_id]
        axis.plot(
            part.albumin_exponent,
            part.kappa_predose_vs_on_treatment_trial_mix,
            color=color,
            lw=2,
            marker="o",
            ms=6,
            label=f"{model_id}: pre-dose vs on-treatment",
        )
    axis.axhline(KAPPA_REFUTED, color=MUTED, lw=1, ls="--")
    axis.annotate(
        "0.6: below this in every scenario = not interchangeable",
        (0.0, KAPPA_REFUTED),
        xytext=(0, 4),
        textcoords="offset points",
        fontsize=8,
        color=MUTED,
    )
    axis.set_ylim(-0.1, 1.0)
    axis.set_xlabel("Albumin exponent of true clearance (0 = albumin unrelated)")
    axis.set_ylabel("Cohen's kappa")
    axis.legend(frameon=False, fontsize=8, loc="upper left")
    save_figure(
        figure, out / "kappa_by_albumin_link", "Agreement of the two 'high clearance' definitions"
    )

    lines = [
        f"- Verdict on interchangeability: **{verdict}** (kappa {kappas.min():.2f} to {kappas.max():.2f}).",
        f"- Same virtual patient classified differently by the two definitions in "
        f"{100 * summary['misclassification_range'][0]:.0f}%-{100 * summary['misclassification_range'][1]:.0f}% of cases.",
        f"- Same virtual patient classified differently at 5 vs 10 mg/kg by the on-treatment cut-off: "
        f"{100 * summary['share_classified_differently_by_dose_range'][0]:.0f}%-"
        f"{100 * summary['share_classified_differently_by_dose_range'][1]:.0f}%.",
        "",
        "| Model | Albumin exponent | Sex factor | kappa (trial mix) | misclassified | high by pre-dose | high on treatment (5 mg/kg) |",
        "|---|---|---|---|---|---|---|",
    ]
    for r in rows:
        lines.append(
            f"| {r['model']} | {r['albumin_exponent']:g} | {r['female_clearance_factor']:g} | "
            f"{r['kappa_predose_vs_on_treatment_trial_mix']:.2f} | "
            f"{100 * r['misclassification_predose_vs_on_treatment_trial_mix']:.0f}% | "
            f"{100 * r['share_high_predose']:.0f}% | {100 * r['share_high_on_treatment_5']:.0f}% |"
        )
    write_summary(out / "summary.md", "E3 - cut-off portability", lines)
    return summary


if __name__ == "__main__":
    print(run()["verdict_interchangeable"])
