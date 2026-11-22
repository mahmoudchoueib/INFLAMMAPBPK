"""E5 - residual infliximab exposure at a switch to another treatment (synthetic).

Descriptive experiment pre-registered in the E5 addendum of docs/asuc/protocol.md.
Virtual patients from the calibrated M3 and M4 models receive 5 or 10 mg/kg on
day 0 and no, 5 or 10 mg/kg salvage on day 4, then no more infliximab. A switch on
day 7 or 14 only marks the time from which exposure is reported: the next
treatment is not modelled. Everything after day 7 is extrapolation beyond the
calibration data; anti-drug antibodies are not modelled.
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from inflammappbpk.asuc.experiments.common import (
    MUTED,
    SERIES,
    SURFACE,
    new_figure,
    output_dir,
    save_figure,
    write_json,
    write_summary,
    write_table,
)
from inflammappbpk.asuc.parameters import value
from inflammappbpk.asuc.truth_models import simulate
from inflammappbpk.asuc.vpop import HYPERPARAMETERS, SALVAGE_DAY, draw_patients, sample_covariates
from inflammappbpk.paths import project_root

SEED = 20261122
MODELS = ("M3", "M4")
PARAMETER_SETS = 40
PATIENTS_PER_SET = 50
FIRST_DOSES = (5.0, 10.0)
SALVAGE_DOSES = (0.0, 5.0, 10.0)
SWITCH_DAYS = (7, 14)
OFFSETS = (0, 7, 14, 28, 56)
LEVELS = {
    1.0: "ASUC_E5_LEVEL_1",
    3.0: "ASUC_E5_LEVEL_3",
    5.0: "ASUC_E5_LEVEL_5",
}
#: Pre-registered rules (protocol, E5 addendum).
IMPORTANT_DAYS, IMPORTANT_RATIO, LAG_RATIO = 7.0, 1.5, 1.5
HORIZON = max(SWITCH_DAYS) + max(OFFSETS)


def _quantiles(data: np.ndarray) -> dict[str, float]:
    q05, median, q95 = np.quantile(data, [0.05, 0.5, 0.95])
    return {"median": median, "q05": q05, "q95": q95}


def days_below(serum: np.ndarray, switch: int, level: float) -> np.ndarray:
    """Days from ``switch`` until daily serum is below ``level`` (inf if not by +56 days).

    ``serum`` (P, T) is sampled at days 0, 1, ..., T-1.
    """
    below = serum[:, switch : switch + max(OFFSETS) + 1] < level
    days = np.argmax(below, axis=1).astype(float)
    days[~below.any(axis=1)] = np.inf
    return days


def run() -> dict[str, Any]:
    """Run E5 and write results/asuc/e5_residual_exposure; return the summary."""
    out = output_dir("e5_residual_exposure")
    rng = np.random.default_rng(SEED)
    levels = {level: value(pid) for level, pid in LEVELS.items()}
    assert levels == {level: level for level in LEVELS}, "reporting levels out of sync"
    grid = np.arange(0.0, HORIZON + 1.0)
    config = {
        "models": MODELS,
        "parameter_sets": PARAMETER_SETS,
        "patients_per_set": PATIENTS_PER_SET,
        "first_doses_mg_kg": FIRST_DOSES,
        "salvage_doses_mg_kg": SALVAGE_DOSES,
        "salvage_day": SALVAGE_DAY,
        "switch_days": SWITCH_DAYS,
        "offsets_days": OFFSETS,
        "levels_ug_ml": list(LEVELS),
        "rules": {
            "important_days": IMPORTANT_DAYS,
            "important_ratio": IMPORTANT_RATIO,
            "lag_ratio": LAG_RATIO,
        },
    }
    exposure, below_rows, determinant_rows, curves = [], [], [], []
    medians: dict[tuple[str, float, float, int], dict[str, float]] = {}
    for model_id in MODELS:
        accepted = pd.read_csv(project_root() / f"results/asuc/calibration/accepted_{model_id}.csv")
        accepted = accepted.sort_values("distance").head(PARAMETER_SETS)
        n = len(accepted) * PATIENTS_PER_SET
        hyper = {
            name: np.repeat(accepted[name].to_numpy(), PATIENTS_PER_SET) for name in HYPERPARAMETERS
        }
        covariates = sample_covariates(n, rng)
        patients = draw_patients(model_id, hyper, covariates, rng)
        vt = np.broadcast_to(np.asarray(patients.vt, dtype=float), (n,))[:, None]
        for first in FIRST_DOSES:
            for salvage in SALVAGE_DOSES:
                dose_mg = np.column_stack(
                    [np.full(n, first) * covariates.weight, np.full(n, salvage) * covariates.weight]
                )
                truth = simulate(patients, [0.0, SALVAGE_DAY], dose_mg, grid)
                serum, tissue_free = truth.serum, truth.tissue_free
                tissue_bound = truth.amounts["tissue"] / vt - tissue_free
                arm = {"model": model_id, "first_mg_kg": first, "salvage_mg_kg": salvage}
                curves.append(
                    {
                        **arm,
                        "serum": np.median(serum, axis=0),
                        "serum_q05": np.quantile(serum, 0.05, axis=0),
                        "serum_q95": np.quantile(serum, 0.95, axis=0),
                        "tissue_free": np.median(tissue_free, axis=0),
                    }
                )
                clearance = truth.oracle_clearance(0.0, 7.0)["total"]
                day7 = truth.index(7.0)
                faecal = (
                    truth.eliminated["faecal_serum"][:, day7]
                    + truth.eliminated["faecal_tissue"][:, day7]
                ) / truth.dose_in[:, day7]
                for switch in SWITCH_DAYS:
                    for offset in OFFSETS:
                        day = truth.index(float(switch + offset))
                        for quantity, data in (
                            ("serum", serum),
                            ("tissue_free", tissue_free),
                            ("tissue_bound", tissue_bound),
                        ):
                            exposure.append(
                                {
                                    **arm,
                                    "switch_day": switch,
                                    "days_after_switch": offset,
                                    "quantity": quantity,
                                    **_quantiles(data[:, day]),
                                }
                            )
                    at_switch = serum[:, switch]
                    later = switch + 28
                    medians[(model_id, first, salvage, switch)] = {
                        "serum_at_switch": float(np.median(at_switch)),
                        "tissue_free_ratio_at_switch": float(
                            np.median(tissue_free[:, switch] / at_switch)
                        ),
                        "tissue_free_ratio_plus28": float(
                            np.median(tissue_free[:, later] / serum[:, later])
                        ),
                    }
                    for level in LEVELS:
                        days = days_below(serum, switch, level)
                        finite = days[np.isfinite(days)]
                        below_rows.append(
                            {
                                **arm,
                                "switch_day": switch,
                                "level_ug_ml": level,
                                "share_above_at_switch": float(np.mean(at_switch >= level)),
                                "median_days_to_below": np.median(days),
                                "q05_days": float(np.quantile(days, 0.05, method="nearest")),
                                "q95_days": float(np.quantile(days, 0.95, method="nearest")),
                                "censored_share": float(np.mean(~np.isfinite(days))),
                                "max_uncensored_days": float(finite.max()) if len(finite) else None,
                            }
                        )
                    days3 = days_below(serum, switch, 3.0)
                    for factor, covariate in (
                        ("true clearance days 0-7", clearance),
                        ("faecal fraction of dose by day 7", faecal),
                    ):
                        low, high = np.quantile(covariate, [0.25, 0.75])
                        rho = spearmanr(covariate, at_switch).statistic
                        determinant_rows.append(
                            {
                                **arm,
                                "switch_day": switch,
                                "factor": factor,
                                "spearman_serum_at_switch": float(rho),
                                "median_serum_at_switch_low_quartile": float(
                                    np.median(at_switch[covariate <= low])
                                ),
                                "median_serum_at_switch_high_quartile": float(
                                    np.median(at_switch[covariate >= high])
                                ),
                                "median_days_to_below_3_low_quartile": np.median(
                                    days3[covariate <= low]
                                ),
                                "median_days_to_below_3_high_quartile": np.median(
                                    days3[covariate >= high]
                                ),
                            }
                        )
    exposure_table = pd.DataFrame(exposure)
    below_table = pd.DataFrame(below_rows)
    determinant_table = pd.DataFrame(determinant_rows)
    write_table(out / "exposure.csv", exposure_table, config=config, seed=SEED)
    write_table(out / "time_below_levels.csv", below_table, config=config, seed=SEED)
    write_table(out / "determinants.csv", determinant_table, config=config, seed=SEED)

    def time3(model_id: str, first: float, salvage: float, switch: int) -> float:
        row = below_table[
            (below_table.model == model_id)
            & (below_table.first_mg_kg == first)
            & (below_table.salvage_mg_kg == salvage)
            & (below_table.switch_day == switch)
            & (below_table.level_ug_ml == 3.0)
        ]
        return float(row.median_days_to_below.iloc[0])

    def verdict(ratio: float, difference: float) -> str:
        # inf - inf (both censored) cannot be resolved within the horizon.
        if np.isnan(difference):
            return "not resolved within horizon"
        large = max(ratio, 1 / ratio) >= IMPORTANT_RATIO or abs(difference) >= IMPORTANT_DAYS
        return "important" if large else "minor"

    comparisons = []
    for model_id in MODELS:
        for switch in SWITCH_DAYS:
            for salvage in SALVAGE_DOSES:
                a = medians[(model_id, 5.0, salvage, switch)]["serum_at_switch"]
                b = medians[(model_id, 10.0, salvage, switch)]["serum_at_switch"]
                d = time3(model_id, 10.0, salvage, switch) - time3(model_id, 5.0, salvage, switch)
                comparisons.append(
                    {
                        "model": model_id,
                        "switch_day": switch,
                        "factor": "first dose 10 vs 5 mg/kg",
                        "held_fixed": f"salvage {salvage:g} mg/kg",
                        "serum_ratio": b / a,
                        "days_difference": d,
                        "verdict": verdict(b / a, d),
                    }
                )
            for first in FIRST_DOSES:
                a = medians[(model_id, first, 0.0, switch)]["serum_at_switch"]
                b = medians[(model_id, first, 10.0, switch)]["serum_at_switch"]
                d = time3(model_id, first, 10.0, switch) - time3(model_id, first, 0.0, switch)
                comparisons.append(
                    {
                        "model": model_id,
                        "switch_day": switch,
                        "factor": "salvage 10 vs none",
                        "held_fixed": f"first dose {first:g} mg/kg",
                        "serum_ratio": b / a,
                        "days_difference": d,
                        "verdict": verdict(b / a, d),
                    }
                )
    for row in determinant_table.to_dict("records"):
        ratio = (
            row["median_serum_at_switch_high_quartile"] / row["median_serum_at_switch_low_quartile"]
        )
        d = row["median_days_to_below_3_high_quartile"] - row["median_days_to_below_3_low_quartile"]
        comparisons.append(
            {
                "model": row["model"],
                "switch_day": row["switch_day"],
                "factor": f"{row['factor']}: upper vs lower quartile",
                "held_fixed": f"first {row['first_mg_kg']:g}, salvage {row['salvage_mg_kg']:g} mg/kg",
                "serum_ratio": ratio,
                "days_difference": d,
                "verdict": verdict(ratio, d),
            }
        )
    comparison_table = pd.DataFrame(comparisons)
    write_table(out / "determinant_verdicts.csv", comparison_table, config=config, seed=SEED)

    day7_above3 = below_table[(below_table.switch_day == 7) & (below_table.level_ug_ml == 3.0)]
    arms_day7 = {
        f"{r.model} first {r.first_mg_kg:g} salvage {r.salvage_mg_kg:g}": (
            "substantial"
            if r.share_above_at_switch > 0.5
            else "negligible"
            if r.share_above_at_switch < 0.1
            else "intermediate"
        )
        for r in day7_above3.itertuples()
    }
    lag = {
        f"{m} first {f:g} salvage {s:g} switch {w}": {
            **v,
            "lagging": max(
                v["tissue_free_ratio_plus28"] / v["tissue_free_ratio_at_switch"],
                v["tissue_free_ratio_at_switch"] / v["tissue_free_ratio_plus28"],
            )
            >= LAG_RATIO,
        }
        for (m, f, s, w), v in medians.items()
    }
    robust = (
        comparison_table.assign(important=comparison_table.verdict == "important")
        .groupby(["factor", "switch_day"])
        .important.agg(["all", "any"])
    )
    summary: dict[str, Any] = {
        "experiment": "E5 residual exposure at switch (descriptive, synthetic)",
        "virtual_patients_per_model": n,
        "time_below_levels": below_table.to_dict("records"),
        "day7_switch_exposure_class_at_3_ug_ml": arms_day7,
        "tissue_lag": lag,
        "determinants": comparison_table.to_dict("records"),
        "important_in_every_arm_and_model": {
            f"{factor} (switch day {switch})": bool(row["all"])
            for (factor, switch), row in robust.iterrows()
        },
        "caveat": "Calibrated to days 1-3 only; later exposure is extrapolated. The next "
        "treatment, anti-drug antibodies and assay limits are not modelled. Reporting levels "
        "are not safety thresholds.",
    }
    write_json(out / "summary.json", summary, config=config, seed=SEED)

    _figure(curves, out)
    lines = [
        f"- {n} virtual patients per model; same patients in "
        "every arm; no infliximab after the day-4 salvage dose.",
        "",
        "| Model | First / salvage (mg/kg) | Switch day | Serum at switch, median (90%) "
        "| Above 3 ug/mL at switch | Median days to < 3 ug/mL |",
        "|---|---|---|---|---|---|",
    ]
    serum_rows = exposure_table[
        (exposure_table.quantity == "serum") & (exposure_table.days_after_switch == 0)
    ]
    for r in serum_rows.itertuples():
        b = below_table[
            (below_table.model == r.model)
            & (below_table.first_mg_kg == r.first_mg_kg)
            & (below_table.salvage_mg_kg == r.salvage_mg_kg)
            & (below_table.switch_day == r.switch_day)
            & (below_table.level_ug_ml == 3.0)
        ].iloc[0]
        days = b.median_days_to_below
        lines.append(
            f"| {r.model} | {r.first_mg_kg:g} / {r.salvage_mg_kg:g} | {r.switch_day} | "
            f"{r.median:.1f} ({r.q05:.1f}-{r.q95:.1f}) | {b.share_above_at_switch:.0%} | "
            f"{'> ' + str(max(OFFSETS)) if not np.isfinite(days) else f'{days:.0f}'} |"
        )
    lines += ["", f"- {summary['caveat']}"]
    write_summary(out / "summary.md", "E5 - residual exposure at switch", lines)
    return summary


def _figure(curves: list[dict[str, Any]], out: Any) -> None:
    days = np.arange(0.0, HORIZON + 1.0)
    shown = days >= 1
    styles = {0.0: "-", 5.0: "--", 10.0: ":"}
    figure, axes = new_figure(8.6, 6.4, nrows=2, ncols=2, sharex=True, sharey="row")
    for column, model_id in enumerate(MODELS):
        for row, (key, label) in enumerate(
            (("serum", "Serum infliximab (ug/mL)"), ("tissue_free", "Free colon tissue (ug/mL)"))
        ):
            axis = axes[row, column]
            for curve in (c for c in curves if c["model"] == model_id):
                colour = SERIES[FIRST_DOSES.index(curve["first_mg_kg"])]
                if key == "serum" and curve["salvage_mg_kg"] == 0.0:
                    axis.fill_between(
                        days[shown],
                        curve["serum_q05"][shown],
                        curve["serum_q95"][shown],
                        color=colour,
                        alpha=0.12,
                        lw=0,
                    )
                axis.plot(
                    days[shown],
                    curve[key][shown],
                    color=colour,
                    ls=styles[curve["salvage_mg_kg"]],
                    lw=1.4,
                    label=f"{curve['first_mg_kg']:g} mg/kg, salvage "
                    + ("none" if curve["salvage_mg_kg"] == 0 else f"{curve['salvage_mg_kg']:g}"),
                )
            axis.set_yscale("log")
            if key == "serum":
                axis.set_ylim(0.1, 400)
                for level in LEVELS:
                    axis.axhline(level, color=MUTED, lw=0.7, ls=(0, (1, 2)))
            for switch in SWITCH_DAYS:
                axis.axvline(switch, color=MUTED, lw=0.8)
            axis.set_title(
                f"{model_id}" + (" (dotted: 1, 3 and 5 ug/mL)" if key == "serum" else ""),
                fontsize=9,
                loc="left",
            )
            if column == 0:
                axis.set_ylabel(label)
            if row == 1:
                axis.set_xlabel("Day after first infusion (switch on day 7 or 14)")
    handles, names = axes[0, 0].get_legend_handles_labels()
    axes[0, 1].legend(
        handles, names, loc="upper right", ncol=2, fontsize=7, facecolor=SURFACE, edgecolor="none"
    )
    save_figure(
        figure,
        out / "residual_exposure",
        "Infliximab remaining after a switch on day 7 or 14 (median; band: 90%, no salvage)",
    )


if __name__ == "__main__":
    result = run()
    print(result["day7_switch_exposure_class_at_3_ug_ml"])
