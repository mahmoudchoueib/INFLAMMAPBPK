"""E4 (exploratory) - can early measurements separate under-dosing from non-TNF disease?

Entirely synthetic and exploratory (docs/asuc/protocol.md, section 6). Virtual
patients from the calibrated M4 model, with the TNF-driven fraction drawn uniformly.
A virtual non-responder at 5 mg/kg (inflammation above 60% of baseline on day 7) is
a *pharmacokinetic failure* if the same patient responds at 10 mg/kg and a
*pharmacodynamic failure* otherwise. CRP and albumin are assumed functions of the
inflammation state, so their apparent usefulness here is by construction.
"""

from __future__ import annotations

from dataclasses import replace
from typing import Any

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import rankdata

from inflammappbpk.asuc.experiments.common import (
    SERIES,
    new_figure,
    output_dir,
    save_figure,
    write_json,
    write_summary,
    write_table,
)
from inflammappbpk.asuc.observations import albumin_from_inflammation, crp_from_inflammation
from inflammappbpk.asuc.vpop import HYPERPARAMETERS, sample_covariates, simulate_trial
from inflammappbpk.paths import project_root

SEED = 20261118
PARAMETER_SETS = 40
PATIENTS_PER_SET = 300
RESPONSE_THRESHOLD = 0.6
FOLDS = 5
#: Assumed measurement noise of the exploratory biomarkers (log SD for CRP; g/L for albumin).
CRP_NOISE, ALBUMIN_NOISE = 0.3, 1.5
FEATURE_SETS: dict[str, tuple[str, ...]] = {
    "serum day 3": ("log_serum_day3",),
    "early clearance estimate": ("log_est_early",),
    "faecal days 1 and 3": ("log_faecal_day1", "log_faecal_day3"),
    "CRP and albumin change": ("log_crp_ratio_day3", "albumin_change_day7"),
    "serum + clearance + faecal": (
        "log_serum_day3",
        "log_est_early",
        "log_faecal_day1",
        "log_faecal_day3",
    ),
    "all": (
        "log_serum_day3",
        "log_est_early",
        "log_faecal_day1",
        "log_faecal_day3",
        "log_crp_ratio_day3",
        "albumin_change_day7",
    ),
}


def auroc(score: np.ndarray, label: np.ndarray) -> float:
    """Area under the ROC curve by the rank-sum identity (label True = positive)."""
    label = np.asarray(label, dtype=bool)
    positives, negatives = int(label.sum()), int((~label).sum())
    if positives == 0 or negatives == 0:
        return float("nan")
    ranks = rankdata(score)
    return float((ranks[label].sum() - positives * (positives + 1) / 2) / (positives * negatives))


def fit_logistic(x: np.ndarray, y: np.ndarray, ridge: float = 1e-3) -> np.ndarray:
    """Ridge-stabilised logistic regression coefficients (intercept first) for standardised x."""
    design = np.column_stack([np.ones(len(x)), x])
    target = np.asarray(y, dtype=float)

    def loss(beta: np.ndarray) -> tuple[float, np.ndarray]:
        z = design @ beta
        value = float(
            np.mean(np.logaddexp(0.0, z) - target * z) + 0.5 * ridge * beta[1:] @ beta[1:]
        )
        gradient = design.T @ (1.0 / (1.0 + np.exp(-z)) - target) / len(target)
        gradient[1:] += ridge * beta[1:]
        return value, gradient

    result = minimize(loss, np.zeros(design.shape[1]), jac=True, method="L-BFGS-B")
    coefficients: np.ndarray = result.x
    return coefficients


def cross_validated_auroc(
    x: np.ndarray, y: np.ndarray, rng: np.random.Generator
) -> tuple[float, float]:
    """Mean and SD over folds of the out-of-fold AUROC of a logistic model."""
    order = rng.permutation(len(y))
    scores = []
    for fold in range(FOLDS):
        test = order[fold::FOLDS]
        train = np.setdiff1d(order, test)
        mean, sd = x[train].mean(axis=0), x[train].std(axis=0)
        sd = np.where(sd > 0, sd, 1.0)
        beta = fit_logistic((x[train] - mean) / sd, y[train])
        scores.append(
            auroc(np.column_stack([np.ones(len(test)), (x[test] - mean) / sd]) @ beta, y[test])
        )
    return float(np.nanmean(scores)), float(np.nanstd(scores))


def run() -> dict[str, Any]:
    """Run E4 and write results/asuc/e4_failure_signatures; return the summary."""
    out = output_dir("e4_failure_signatures")
    rng = np.random.default_rng(SEED)
    accepted = pd.read_csv(project_root() / "results/asuc/calibration/accepted_M4.csv")
    accepted = accepted.sort_values("distance").head(PARAMETER_SETS)
    n = len(accepted) * PATIENTS_PER_SET
    hyper = {
        name: np.repeat(accepted[name].to_numpy(), PATIENTS_PER_SET) for name in HYPERPARAMETERS
    }
    covariates = sample_covariates(n, rng)
    config = {
        "parameter_sets": PARAMETER_SETS,
        "patients_per_set": PATIENTS_PER_SET,
        "response_threshold": RESPONSE_THRESHOLD,
        "folds": FOLDS,
        "crp_noise": CRP_NOISE,
        "albumin_noise": ALBUMIN_NOISE,
        "feature_sets": FEATURE_SETS,
    }
    low = simulate_trial("M4", hyper, covariates, np.full(n, 5.0), rng)
    # The TNF-driven fraction is the quantity of interest: draw it uniformly per patient.
    patients = replace(low.parameters, f_tnf=rng.uniform(0.0, 1.0, n))
    low = simulate_trial("M4", hyper, covariates, np.full(n, 5.0), rng, parameters=patients)
    high = simulate_trial("M4", hyper, covariates, np.full(n, 10.0), rng, parameters=patients)
    day3, day7 = low.truth.index(3.0), low.truth.index(7.0)
    inflammation_low = low.truth.inflammation
    non_responder = inflammation_low[:, day7] > RESPONSE_THRESHOLD
    rescued = high.truth.inflammation[:, day7] <= RESPONSE_THRESHOLD
    crp3 = crp_from_inflammation(covariates.crp, inflammation_low[:, day3]) * np.exp(
        rng.normal(0, CRP_NOISE, n)
    )
    crp0 = covariates.crp * np.exp(rng.normal(0, CRP_NOISE, n))
    albumin7 = albumin_from_inflammation(
        covariates.albumin, inflammation_low[:, day7]
    ) + rng.normal(0, ALBUMIN_NOISE, n)
    albumin0 = covariates.albumin + rng.normal(0, ALBUMIN_NOISE, n)
    frame = pd.DataFrame(
        {
            "f_tnf": np.asarray(patients.f_tnf),
            "non_responder_5": non_responder,
            "responds_at_10": rescued,
            "pk_failure": non_responder & rescued,
            "pd_failure": non_responder & ~rescued,
            "inflammation_day7_5": inflammation_low[:, day7],
            "inflammation_day7_10": high.truth.inflammation[:, day7],
            "log_serum_day3": np.log(np.maximum(low.serum[:, 1], 0.015)),
            "log_est_early": np.log(low.estimates()["early"]),
            "log_faecal_day1": np.log(low.faecal[1.0] + 0.03),
            "log_faecal_day3": np.log(low.faecal[3.0] + 0.03),
            "log_crp_ratio_day3": np.log(crp3 / crp0),
            "albumin_change_day7": albumin7 - albumin0,
            "true_clearance": low.truth.oracle_clearance(0.0, 7.0)["total"],
        }
    )
    write_table(out / "virtual_patients.csv", frame, config=config, seed=SEED)
    failures = frame[frame.non_responder_5]
    label = failures.pk_failure.to_numpy()
    results = []
    for name, columns in FEATURE_SETS.items():
        mean, sd = cross_validated_auroc(failures[list(columns)].to_numpy(), label, rng)
        results.append({"features": name, "cv_auroc_mean": mean, "cv_auroc_sd": sd})
    single = pd.DataFrame(results).sort_values("cv_auroc_mean", ascending=False)
    write_table(out / "classifier_auroc.csv", single, config=config, seed=SEED)
    summary: dict[str, Any] = {
        "experiment": "E4 failure-type signatures (exploratory, synthetic)",
        "virtual_patients": int(n),
        "non_responders_at_5": int(non_responder.sum()),
        "pk_failures": int(label.sum()),
        "pd_failures": int((~label).sum()),
        "share_of_non_responders_rescued_by_10": float(label.mean()) if len(label) else None,
        "classifier": single.to_dict("records"),
        "median_f_tnf": {
            "pk_failure": float(failures.loc[failures.pk_failure, "f_tnf"].median())
            if label.any()
            else None,
            "pd_failure": float(failures.loc[failures.pd_failure, "f_tnf"].median())
            if (~label).any()
            else None,
        },
        "caveat": "Labels and biomarkers both come from the assumed inflammation model; this shows "
        "what the model implies, not what patients show.",
    }
    write_json(out / "summary.json", summary, config=config, seed=SEED)
    figure, axis = new_figure(7.4, 3.8)
    ordered = single.sort_values("cv_auroc_mean")
    axis.barh(
        ordered.features,
        ordered.cv_auroc_mean,
        xerr=ordered.cv_auroc_sd,
        color=SERIES[0],
        height=0.55,
        error_kw={"ecolor": "#52514e", "elinewidth": 1},
    )
    axis.axvline(0.5, color="#52514e", lw=1, ls="--")
    for y, (v, sd) in enumerate(zip(ordered.cv_auroc_mean, ordered.cv_auroc_sd, strict=True)):
        axis.annotate(
            f"{v:.2f}",
            (v + sd, y),
            xytext=(6, 0),
            textcoords="offset points",
            va="center",
            fontsize=8,
        )
    axis.set_xlim(0.4, 1.0)
    axis.set_xlabel("Cross-validated AUROC: pharmacokinetic vs pharmacodynamic failure")
    axis.grid(axis="y", visible=False)
    save_figure(
        figure,
        out / "classifier_auroc",
        "Which early measurements separate the two failure types? (exploratory)",
    )
    lines = [
        f"- {summary['non_responders_at_5']} of {n} virtual patients did not respond at 5 mg/kg; "
        f"{summary['pk_failures']} of them respond at 10 mg/kg (pharmacokinetic failure).",
        "",
        "| Features | Cross-validated AUROC |",
        "|---|---|",
    ] + [
        f"| {r['features']} | {r['cv_auroc_mean']:.2f} (SD {r['cv_auroc_sd']:.2f}) |"
        for r in single.to_dict("records")
    ]
    lines += ["", f"- {summary['caveat']}"]
    write_summary(out / "summary.md", "E4 - failure-type signatures (exploratory)", lines)
    return summary


if __name__ == "__main__":
    result = run()
    print(result["non_responders_at_5"], result["pk_failures"], result["classifier"][0])
