"""E2 - which mechanisms make estimated clearance and faecal levels depend on dose? Synthetic.

Pre-registered in docs/asuc/protocol.md, section 6. Identical typical virtual
patients are simulated at 5 and 10 mg/kg for 2,000 parameter sets per model drawn
from the recorded ranges; four criteria are evaluated per parameter set.
"""

from __future__ import annotations

from dataclasses import replace
from typing import Any

import numpy as np
import pandas as pd

from inflammappbpk.asuc.experiments.common import (
    INK,
    MUTED,
    SERIES,
    new_figure,
    output_dir,
    save_figure,
    targets,
    write_json,
    write_summary,
    write_table,
)
from inflammappbpk.asuc.parameters import bounds, value
from inflammappbpk.asuc.truth_models import TruthParameters
from inflammappbpk.asuc.vpop import (
    ALBUMIN_MEAN,
    CRP_MEDIAN,
    WEIGHT_MEAN,
    Covariates,
    assign_salvage,
    default_hyperparameters,
    draw_patients,
    hyperparameter_names,
    sample_covariates,
    sample_prior,
    simulate_trial,
)

SEED = 20261116
DRAWS = 2000
MODELS = ("M0", "M1", "M1-Ternant", "M2", "M3", "M4")
#: Pre-registered thresholds (protocol section 6, E2).
CLEARANCE_RATIO_MIN = 1.10
FAECAL_RATIO_MIN = 2.5
SERUM_RATIO_DIFFERENCE_MIN = -0.01
LITERATURE_TARGET_LIMIT = 10.0  # multiples of Ternant's peripheral target baseline


def _typical_covariates(n: int) -> Covariates:
    return Covariates(
        weight=np.full(n, WEIGHT_MEAN),
        female=np.zeros(n, dtype=bool),
        albumin=np.full(n, ALBUMIN_MEAN),
        crp=np.full(n, CRP_MEDIAN),
    )


def _patients(
    model: str, rng: np.random.Generator
) -> tuple[TruthParameters, dict[str, np.ndarray]]:
    base = "M1" if model == "M1-Ternant" else model
    hyper = sample_prior(base, DRAWS, rng)
    patients = draw_patients(base, hyper, _typical_covariates(DRAWS), rng, variability=False)
    if model == "M1-Ternant":
        low, high = bounds("ASUC_TER_KDEG")
        kdeg = np.exp(rng.uniform(np.log(low), np.log(high), DRAWS))
        hyper["kdeg_c"] = kdeg
        patients = replace(
            patients,
            rc0=value("ASUC_TER_RC0"),
            kss_c=value("ASUC_TER_KCSS"),
            kint_c=value("ASUC_TER_KCINT"),
            kdeg_c=kdeg,
        )
    return patients, hyper


def evaluate(model: str, rng: np.random.Generator) -> pd.DataFrame:
    """Simulate every parameter set of ``model`` at both doses; one row per set."""
    patients, hyper = _patients(model, rng)
    base = "M1" if model == "M1-Ternant" else model
    covariates = _typical_covariates(DRAWS)
    trials = {
        dose: simulate_trial(
            base,
            hyper,
            covariates,
            np.full(DRAWS, dose),
            rng,
            variability=False,
            parameters=patients,
        )
        for dose in (5.0, 10.0)
    }
    obs = targets()
    frame = pd.DataFrame({name: hyper[name] for name in hyperparameter_names(base)})
    if model == "M1-Ternant":
        frame["kdeg_c"] = hyper["kdeg_c"]
    plausible = np.ones(DRAWS, dtype=bool)
    for dose, ids in [(5.0, ("T01", "T03")), (10.0, ("T02", "T04"))]:
        trial = trials[dose]
        estimates = trial.estimates()
        tag = f"{dose:g}"
        frame[f"serum_day1_{tag}"] = trial.serum[:, 0]
        frame[f"serum_day3_{tag}"] = trial.serum[:, 1]
        frame[f"est_early_{tag}"] = estimates["early"]
        frame[f"est_day3_{tag}"] = estimates["day3"]
        frame[f"shed_day1_mg_{tag}"] = trial.truth.faecal_shed(1.0)
        frame[f"shed_day3_mg_{tag}"] = trial.truth.faecal_shed(3.0)
        oracle = trial.truth.oracle_clearance(0.0, 7.0)
        frame[f"oracle_total_{tag}"] = oracle["total"]
        frame[f"oracle_faecal_{tag}"] = (
            oracle["faecal_serum"] + oracle["faecal_tissue"] + oracle["enteric_protein_loss"]
        )
        frame[f"oracle_target_{tag}"] = oracle["serum_target"] + oracle["tissue_target"]
        for day, target_id in zip((1, 3), ids, strict=True):
            row = obs.loc[target_id]
            plausible &= frame[f"serum_day{day}_{tag}"].between(row.lower, row["upper"]).to_numpy()
    frame["clearance_ratio"] = frame.est_early_10 / frame.est_early_5
    frame["day3_clearance_ratio"] = frame.est_day3_10 / frame.est_day3_5
    with np.errstate(divide="ignore", invalid="ignore"):
        frame["faecal_ratio_day1"] = frame.shed_day1_mg_10 / frame.shed_day1_mg_5
        frame["faecal_ratio_day3"] = frame.shed_day3_mg_10 / frame.shed_day3_mg_5
    frame["serum_ratio_difference"] = (
        frame.serum_day3_10 / frame.serum_day1_10 - frame.serum_day3_5 / frame.serum_day1_5
    )
    frame["a_clearance"] = frame.clearance_ratio >= CLEARANCE_RATIO_MIN
    frame["b_faecal"] = frame.faecal_ratio_day1.fillna(0.0) >= FAECAL_RATIO_MIN
    frame["c_serum_ratio"] = frame.serum_ratio_difference >= SERUM_RATIO_DIFFERENCE_MIN
    frame["d_plausible"] = plausible
    frame["all_four"] = frame.a_clearance & frame.b_faecal & frame.c_serum_ratio & frame.d_plausible
    frame.insert(0, "model", model)
    return frame


def omitted_salvage_scenario(rng: np.random.Generator) -> dict[str, Any]:
    """Linear truth (M0), salvage doses at published frequencies, three dosing records.

    Tests whether leaving the salvage dose out of the estimator input can by itself
    produce a difference in estimated early clearance between the randomised arms.
    """
    n = 3000
    hyper = default_hyperparameters()
    result: dict[str, Any] = {}
    covariates = sample_covariates(n, rng)
    salvage = assign_salvage(n, rng)
    patients = draw_patients("M0", hyper, covariates, rng)
    for dose in (5.0, 10.0):
        trial = simulate_trial(
            "M0",
            hyper,
            covariates,
            np.full(n, dose),
            rng,
            salvage_mg_kg=salvage,
            parameters=patients,
        )
        correct = trial.estimates()["early"]
        omitted = trial.estimates(omit_salvage=True)["early"]
        result[f"{dose:g} mg/kg"] = {
            "median_true_clearance": float(np.median(np.asarray(trial.parameters.cl))),
            "median_early_estimate_correct_record": float(np.nanmedian(correct)),
            "median_early_estimate_salvage_omitted": float(np.nanmedian(omitted)),
            "median_early_estimate_omitted_in_salvaged_patients_only": float(
                np.nanmedian(omitted[salvage > 0])
            ),
        }
    a, b = result["10 mg/kg"], result["5 mg/kg"]
    result["ratio_10_over_5_correct_record"] = (
        a["median_early_estimate_correct_record"] / b["median_early_estimate_correct_record"]
    )
    result["ratio_10_over_5_salvage_omitted"] = (
        a["median_early_estimate_salvage_omitted"] / b["median_early_estimate_salvage_omitted"]
    )
    result["assumptions"] = (
        "Same virtual patients in both arms; salvage on day 4 in 37% of patients, 10 mg/kg in "
        "69% of those, assigned independently of pharmacokinetics; truth linear (M0 central values)."
    )
    return result


def sample_availability_scenario(rng: np.random.Generator, n: int = 3000) -> dict[str, Any]:
    """POST HOC (not pre-registered): unequal sample availability between the arms.

    Added after E1 and E2 had been seen, so it is a lead and not a test. Linear
    truth (M0 central values) and the same virtual patients in both arms. A
    patient with all four early samples gets the days 1-7 estimate; a patient
    with only the day-1 and day-3 samples (for example discharged early) gets the
    two-sample estimate. The share of such patients is varied per arm,
    independently of pharmacokinetics.
    """
    hyper = default_hyperparameters()
    covariates = sample_covariates(n, rng)
    salvage = assign_salvage(n, rng)
    patients = draw_patients("M0", hyper, covariates, rng)
    estimates: dict[float, tuple[np.ndarray, np.ndarray]] = {}
    for dose in (5.0, 10.0):
        trial = simulate_trial(
            "M0",
            hyper,
            covariates,
            np.full(n, dose),
            rng,
            salvage_mg_kg=salvage,
            parameters=patients,
        )
        windows = trial.estimates()
        estimates[dose] = (windows["early"], windows["day3"])
    order = rng.permutation(n)

    def arm_median(dose: float, share: float) -> float:
        four, two = estimates[dose]
        only_two = np.zeros(n, dtype=bool)
        only_two[order[: int(round(share * n))]] = True
        return float(np.nanmedian(np.where(only_two, two, four)))

    shares = np.round(np.linspace(0.0, 1.0, 11), 2)
    grid = [
        {
            "share_two_samples_5": float(low),
            "share_two_samples_10": float(high),
            "ratio_10_over_5": arm_median(10.0, high) / arm_median(5.0, low),
        }
        for low in shares
        for high in shares
    ]

    def smallest_gap(threshold: float) -> float | None:
        gaps = [
            g["share_two_samples_10"] - g["share_two_samples_5"]
            for g in grid
            if g["ratio_10_over_5"] >= threshold
        ]
        return float(min(gaps)) if gaps else None

    return {
        "status": "post hoc; not pre-registered; a lead for the authors, not a test",
        "median_estimate_four_samples": {
            f"{d:g} mg/kg": float(np.nanmedian(estimates[d][0])) for d in (5.0, 10.0)
        },
        "median_estimate_two_samples": {
            f"{d:g} mg/kg": float(np.nanmedian(estimates[d][1])) for d in (5.0, 10.0)
        },
        "two_over_four_sample_estimate_5": float(
            np.nanmedian(estimates[5.0][1]) / np.nanmedian(estimates[5.0][0])
        ),
        "largest_ratio_10_over_5": max(g["ratio_10_over_5"] for g in grid),
        "smallest_share_gap_reaching_1.10": smallest_gap(CLEARANCE_RATIO_MIN),
        "smallest_share_gap_reaching_observed_1.21": smallest_gap(0.69 / 0.57),
        "grid": grid,
        "assumptions": "Linear truth at the central values of the M0 ranges; salvage on day 4 at "
        "published frequencies with correct dosing records; missing day-5 and day-7 samples "
        "assigned at random within each arm.",
    }


def run() -> dict[str, Any]:
    """Run E2 and write results/asuc/e2_dose_dependence; return the summary."""
    out = output_dir("e2_dose_dependence")
    rng = np.random.default_rng(SEED)
    config = {
        "draws": DRAWS,
        "models": MODELS,
        "thresholds": {
            "clearance_ratio_min": CLEARANCE_RATIO_MIN,
            "faecal_ratio_min": FAECAL_RATIO_MIN,
            "serum_ratio_difference_min": SERUM_RATIO_DIFFERENCE_MIN,
        },
    }
    frames = [evaluate(model, rng) for model in MODELS]
    table = pd.concat(frames, ignore_index=True)
    write_table(out / "parameter_sets.csv", table, config=config, seed=SEED)

    literature_rt0 = value("ASUC_TER_RP0")
    models: dict[str, Any] = {}
    for frame in frames:
        model = str(frame.model.iloc[0])
        entry: dict[str, Any] = {
            "share_a_clearance_higher_at_10": float(frame.a_clearance.mean()),
            "share_b_faecal_supra_proportional": float(frame.b_faecal.mean()),
            "share_c_serum_ratio_not_lower": float(frame.c_serum_ratio.mean()),
            "share_d_plausible_levels": float(frame.d_plausible.mean()),
            "share_all_four": float(frame.all_four.mean()),
            "share_a_and_b": float((frame.a_clearance & frame.b_faecal).mean()),
            "largest_clearance_ratio": float(frame.clearance_ratio.max()),
            "largest_clearance_ratio_with_plausible_levels": float(
                frame.loc[frame.d_plausible, "clearance_ratio"].max()
            )
            if frame.d_plausible.any()
            else None,
            "largest_faecal_ratio_day1": float(np.nanmax(frame.faecal_ratio_day1.to_numpy()))
            if frame.faecal_ratio_day1.notna().any()
            else None,
            "can_reproduce_all_four": bool(frame.all_four.any()),
        }
        if "rt0" in frame:
            both = frame[frame.a_clearance & frame.b_faecal]
            entry["smallest_tissue_target_meeting_a_and_b_nM"] = (
                float(both.rt0.min()) if len(both) else None
            )
            entry["sets_meeting_a_and_b_with_literature_scale_target"] = int(
                (both.rt0 <= LITERATURE_TARGET_LIMIT * literature_rt0).sum()
            )
            winners = frame[frame.all_four]
            if len(winners):
                entry["all_four_parameter_medians"] = {
                    name: float(winners[name].median())
                    for name in hyperparameter_names(model)
                    if name in winners
                }
                entry["all_four_faecal_share_of_clearance_at_10"] = [
                    float((winners.oracle_faecal_10 / winners.oracle_total_10).quantile(q))
                    for q in (0.05, 0.5, 0.95)
                ]
        models[model] = entry

    sink = [m for m in ("M2", "M3", "M4") if m in models]
    sink_refuted = all(
        models[m]["sets_meeting_a_and_b_with_literature_scale_target"] == 0 for m in sink
    )
    summary: dict[str, Any] = {
        "experiment": "E2 dose dependence across nested models",
        "criteria": "(a) early clearance ratio 10:5 >= 1.10; (b) day-1 faecal ratio >= 2.5; "
        "(c) day3/day1 serum ratio difference >= -0.01; (d) day-1 and day-3 levels inside the "
        "observed IQRs at both doses.",
        "models": models,
        "structures_that_can_reproduce_all_four": [
            m for m in MODELS if models[m]["can_reproduce_all_four"]
        ],
        "sink_saturation_with_literature_scale_target": "refuted"
        if sink_refuted
        else "not refuted",
        "literature_scale_target_limit_nM": LITERATURE_TARGET_LIMIT * literature_rt0,
        "omitted_salvage_scenario": omitted_salvage_scenario(rng),
    }
    # Runs last so that the pre-registered results above keep their random stream.
    summary["post_hoc_sample_availability_scenario"] = sample_availability_scenario(rng)
    write_json(out / "summary.json", summary, config=config, seed=SEED)
    _figure(table, out)
    lines = [
        "| Model | (a) clearance | (b) faecal | (c) serum ratio | (d) plausible | all four |",
        "|---|---|---|---|---|---|",
    ]
    for model in MODELS:
        e = models[model]
        lines.append(
            f"| {model} | {100 * e['share_a_clearance_higher_at_10']:.1f}% | "
            f"{100 * e['share_b_faecal_supra_proportional']:.1f}% | "
            f"{100 * e['share_c_serum_ratio_not_lower']:.1f}% | "
            f"{100 * e['share_d_plausible_levels']:.1f}% | {100 * e['share_all_four']:.2f}% |"
        )
    lines += [
        "",
        f"- Structures with at least one parameter set meeting all four criteria: "
        f"{', '.join(summary['structures_that_can_reproduce_all_four']) or 'none'}.",
        f"- Mucosal sink saturation with a literature-scale tissue target "
        f"(<= {summary['literature_scale_target_limit_nM']:.1f} nM): "
        f"**{summary['sink_saturation_with_literature_scale_target']}**.",
        f"- Omitted-salvage scenario (linear truth): 10:5 ratio of median early estimates "
        f"{summary['omitted_salvage_scenario']['ratio_10_over_5_correct_record']:.2f} with correct "
        f"dosing records and "
        f"{summary['omitted_salvage_scenario']['ratio_10_over_5_salvage_omitted']:.2f} with the "
        "salvage dose left out.",
    ]
    availability = summary["post_hoc_sample_availability_scenario"]
    gap = availability["smallest_share_gap_reaching_observed_1.21"]
    lines.append(
        "- POST HOC (not pre-registered), unequal sample availability under a linear truth: the "
        "two-sample (days 1 and 3) estimate is "
        f"{availability['two_over_four_sample_estimate_5']:.2f} times the four-sample estimate; "
        "if every 10 mg/kg patient and no 5 mg/kg patient had only two samples the 10:5 ratio "
        f"would be {availability['largest_ratio_10_over_5']:.2f}; the observed 1.21 "
        + (
            "is not reached at any split."
            if gap is None
            else f"needs a difference in the share of two-sample patients of at least {gap:.1f}."
        )
    )
    write_summary(out / "summary.md", "E2 - dose dependence", lines)
    return summary


def _figure(table: pd.DataFrame, out: Any) -> None:
    figure, axes = new_figure(10.0, 4.0, ncols=2)
    shown = [m for m in ("M0", "M3", "M4") if m in set(table.model)]
    for color, model in zip(SERIES, shown, strict=False):
        part = table[(table.model == model) & table.d_plausible]
        axes[0].scatter(
            part.clearance_ratio,
            part.faecal_ratio_day1.clip(upper=12),
            s=7,
            color=color,
            alpha=0.5,
            linewidths=0,
            label=f"{model} (plausible levels)",
        )
    axes[0].axvline(CLEARANCE_RATIO_MIN, color=MUTED, lw=1, ls="--")
    axes[0].axhline(FAECAL_RATIO_MIN, color=MUTED, lw=1, ls="--")
    axes[0].scatter([0.69 / 0.57], [4.8], marker="x", s=60, color=INK, linewidths=1.6)
    axes[0].annotate(
        "published medians",
        (0.69 / 0.57, 4.8),
        xytext=(6, 4),
        textcoords="offset points",
        fontsize=8,
        color=INK,
    )
    axes[0].set_xlabel("Estimated early clearance, 10 : 5 mg/kg")
    axes[0].set_ylabel("Faecal level, day 1, 10 : 5 mg/kg (capped at 12)")
    axes[0].set_xlim(0.85, 1.32)
    axes[0].legend(frameon=False, fontsize=8, loc="upper right")
    for color, model in zip(
        SERIES, [m for m in ("M2", "M3", "M4") if m in set(table.model)], strict=False
    ):
        part = table[table.model == model]
        axes[1].scatter(
            part.rt0, part.clearance_ratio, s=6, color=color, alpha=0.45, linewidths=0, label=model
        )
    axes[1].axhline(CLEARANCE_RATIO_MIN, color=MUTED, lw=1, ls="--")
    axes[1].axvline(value("ASUC_TER_RP0"), color=MUTED, lw=1, ls=":")
    axes[1].annotate(
        "Ternant 0.46 nM",
        (value("ASUC_TER_RP0"), 0.45),
        xycoords=("data", "axes fraction"),
        xytext=(4, 0),
        textcoords="offset points",
        fontsize=8,
        color=MUTED,
    )
    axes[1].set_ylim(top=1.14)
    axes[1].set_xscale("log")
    axes[1].set_xlabel("Colon tissue target baseline (nM)")
    axes[1].set_ylabel("Estimated early clearance, 10 : 5 mg/kg")
    axes[1].legend(frameon=False, fontsize=8, loc="lower left")
    save_figure(figure, out / "dose_dependence", "Dose dependence across parameter sets")


if __name__ == "__main__":
    result = run()
    print(result["structures_that_can_reproduce_all_four"])
