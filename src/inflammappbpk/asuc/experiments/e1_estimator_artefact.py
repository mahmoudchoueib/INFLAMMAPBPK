"""E1 - estimator artefact with constant true clearance (linear truth, M0). Synthetic.

Pre-registered in docs/asuc/protocol.md, section 6. The truth is a linear
two-compartment model with constant clearance; only the estimator's fixed Q, V1
and V2 differ from the truth.
"""

from __future__ import annotations

from itertools import product
from typing import Any

import numpy as np
import pandas as pd

from inflammappbpk.asuc.estimators import (
    EstimatorConfig,
    estimate_clearance,
    estimate_windows,
    estimator_v1,
    q_readings,
)
from inflammappbpk.asuc.experiments.common import (
    DIVERGING,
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
from inflammappbpk.asuc.parameters import value
from inflammappbpk.asuc.pk import two_compartment_concentration

WEIGHT, FEMALE, DOSE_MG_KG = 75.0, False, 5.0
TRUE_CL = (0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1.0)
V1_SCALES = (0.8, 1.0, 1.25, 1.6)
V2_VALUES = (1.64, 2.5, 4.13)
SPECIAL_Q = (0.146, 0.1668, 0.344, 0.74, 1.2, 4.0032, 7.14)
#: Assumed standard schedule (weeks 0, 2, 6) used only for the day-30 and day-90 windows.
ASSUMED_SCHEDULE_DAYS = (0.0, 14.0, 42.0)
BIAS_THRESHOLD = 0.10
CONSISTENCY_BAND = 0.10


def true_q_grid() -> np.ndarray:
    """True intercompartmental clearances (L/day): log grid 0.05-10 plus named values."""
    return np.unique(np.round(np.r_[np.logspace(np.log10(0.05), 1.0, 24), SPECIAL_Q], 6))


def run() -> dict[str, Any]:
    """Run E1 and write results/asuc/e1_estimator_artefact; return the summary."""
    out = output_dir("e1_estimator_artefact")
    config: dict[str, Any] = {
        "weight_kg": WEIGHT,
        "female": FEMALE,
        "dose_mg_kg": DOSE_MG_KG,
        "true_cl": TRUE_CL,
        "v1_scales": V1_SCALES,
        "v2_values": V2_VALUES,
        "true_q": true_q_grid().tolist(),
        "infusion_day": value("ASUC_INFUSION"),
        "assumed_schedule_days": ASSUMED_SCHEDULE_DAYS,
    }
    grid = pd.DataFrame(
        list(product(TRUE_CL, true_q_grid(), V1_SCALES, V2_VALUES)),
        columns=["true_cl", "true_q", "v1_scale", "true_v2"],
    )
    v1_formula = float(estimator_v1(WEIGHT, FEMALE))
    grid["true_v1"] = grid.v1_scale * v1_formula
    dose = DOSE_MG_KG * WEIGHT
    infusion = value("ASUC_INFUSION")

    early_days = np.array([1.0, 3.0, 5.0, 7.0])
    first_only = two_compartment_concentration(
        grid.true_cl, grid.true_v1, grid.true_v2, grid.true_q, [0.0], [dose], infusion, early_days
    )
    grid["serum_day1"], grid["serum_day3"] = first_only[:, 0], first_only[:, 1]
    late_days = np.array([14.0, 30.0, 42.0, 90.0])
    schedule = np.array(ASSUMED_SCHEDULE_DAYS)
    scheduled = two_compartment_concentration(
        grid.true_cl,
        grid.true_v1,
        grid.true_v2,
        grid.true_q,
        schedule,
        np.full(3, dose),
        infusion,
        late_days,
    )
    for label, q in q_readings().items():
        cfg = EstimatorConfig().with_q(q)
        early = estimate_windows(
            early_days, first_only, [0.0], np.array([dose]), WEIGHT, FEMALE, cfg
        )
        late = estimate_windows(
            late_days, scheduled, schedule, np.full(3, dose), WEIGHT, FEMALE, cfg
        )
        for window, values in {**early, **late}.items():
            grid[f"est_{window}|{label}"] = values
            grid[f"bias_{window}|{label}"] = values / grid.true_cl - 1.0

    obs = targets()
    day1, day3 = obs.loc["T01"], obs.loc["T03"]
    grid["consistent_medians"] = ((grid.serum_day1 / day1.value - 1).abs() <= CONSISTENCY_BAND) & (
        (grid.serum_day3 / day3.value - 1).abs() <= CONSISTENCY_BAND
    )
    grid["consistent_iqr"] = grid.serum_day1.between(
        day1.lower, day1.upper
    ) & grid.serum_day3.between(day3.lower, day3.upper)
    q_low, q_high = value("ASUC_LIT_Q_LOW"), value("ASUC_LIT_Q_HIGH")
    grid["plausible_q"] = grid.true_q.between(q_low, q_high)
    write_table(out / "grid.csv", grid, config=config, seed=None)

    printed = "0.1668 L/day"
    lower_bound = EstimatorConfig().bounds[0]

    def describe(subset: pd.DataFrame) -> dict[str, Any]:
        if subset.empty:
            return {"scenarios": 0}
        bias3 = subset[f"bias_day3|{printed}"]
        ratio = subset[f"est_day7|{printed}"] / subset[f"est_day3|{printed}"]
        return {
            "scenarios": int(len(subset)),
            "true_cl_range": [float(subset.true_cl.min()), float(subset.true_cl.max())],
            "true_q_range": [float(subset.true_q.min()), float(subset.true_q.max())],
            "day3_estimate_range": [
                float(subset[f"est_day3|{printed}"].min()),
                float(subset[f"est_day3|{printed}"].max()),
            ],
            "day3_bias_range": [float(bias3.min()), float(bias3.max())],
            "day3_bias_median": float(bias3.median()),
            "share_abs_bias_at_least_10pct": float((bias3.abs() >= BIAS_THRESHOLD).mean()),
            "day7_over_day3_estimate_range": [float(ratio.min()), float(ratio.max())],
            "share_with_falling_estimate": float((ratio < 0.95).mean()),
            "day30_bias_range_assumed_schedule": [
                float(subset[f"bias_day30|{printed}"].min()),
                float(subset[f"bias_day30|{printed}"].max()),
            ],
        }

    primary = grid[grid.plausible_q & grid.consistent_medians]
    sensitivity = grid[grid.plausible_q & grid.consistent_iqr]
    refuted = bool(len(primary) and (primary[f"bias_day3|{printed}"].abs() < BIAS_THRESHOLD).all())
    by_reading = {}
    for label in q_readings():
        consistent = grid[grid.consistent_medians]
        est = consistent[f"est_day3|{label}"]
        by_reading[label] = {
            "day3_estimate_range_in_consistent_scenarios": [float(est.min()), float(est.max())],
            "share_at_lower_search_bound": float((est <= lower_bound * 1.01).mean()),
        }
    # Which true Q values can produce the observed early levels at all?
    by_q = (
        grid.groupby("true_q")
        .agg(consistent=("consistent_medians", "any"), consistent_iqr=("consistent_iqr", "any"))
        .reset_index()
    )
    q_consistent = by_q.loc[by_q.consistent, "true_q"]

    # Direct application of the estimator to the published group medians.
    medians = {}
    for arm, dose_kg, ids in [("5 mg/kg", 5.0, ("T01", "T03")), ("10 mg/kg", 10.0, ("T02", "T04"))]:
        levels = np.array([obs.loc[ids[0], "value"], obs.loc[ids[1], "value"]])
        medians[arm] = {
            label: {
                sex: float(
                    estimate_clearance(
                        [1.0, 3.0],
                        levels,
                        [0.0],
                        np.array([dose_kg * 74.6]),
                        74.6,
                        female,
                        EstimatorConfig().with_q(q),
                    )[0]
                )
                for sex, female in [("male", False), ("female", True)]
            }
            for label, q in q_readings().items()
        }

    summary: dict[str, Any] = {
        "experiment": "E1 estimator artefact, constant true clearance",
        "criterion": "Refuted if |bias| of the day-3 estimate (Q read as 0.1668 L/day) stays "
        "below 10% over scenarios with true Q in the published IQR (0.15-2.2 L/day) whose "
        "day-1 and day-3 levels are within 10% of the observed medians.",
        "verdict": "refuted" if refuted else ("supported" if len(primary) else "undetermined"),
        "primary_set": describe(primary),
        "sensitivity_set_iqr": describe(sensitivity),
        "true_q_values_consistent_with_medians": {
            "min": float(q_consistent.min()) if len(q_consistent) else None,
            "max": float(q_consistent.max()) if len(q_consistent) else None,
            "rapid_distribution_within_10pct_of_medians": bool(
                by_q.loc[by_q.true_q >= 4.0, "consistent"].any()
            ),
            "rapid_distribution_within_iqr_requires": _rapid_cases(grid),
        },
        "estimator_reading": by_reading,
        "lower_search_bound_l_day": lower_bound,
        "estimator_on_published_medians_day3_window": medians,
        "reference_patient": {"weight_kg": WEIGHT, "female": FEMALE, "v1_formula_l": v1_formula},
    }
    write_json(out / "summary.json", summary, config=config, seed=None)
    _figures(grid, out, printed)
    p = summary["primary_set"]
    lines = [
        f"- Verdict under the pre-registered criterion: **{summary['verdict']}**.",
        f"- Scenarios with plausible true Q and levels within 10% of the observed medians: "
        f"{p.get('scenarios', 0)}.",
    ]
    if p.get("scenarios"):
        lines += [
            f"- In that set the true clearance was {p['true_cl_range'][0]:.2f}-"
            f"{p['true_cl_range'][1]:.2f} L/day and the day-3 estimate "
            f"{p['day3_estimate_range'][0]:.2f}-{p['day3_estimate_range'][1]:.2f} L/day "
            f"(bias {100 * p['day3_bias_range'][0]:+.0f}% to {100 * p['day3_bias_range'][1]:+.0f}%; "
            f"{100 * p['share_abs_bias_at_least_10pct']:.0f}% of scenarios at or above 10%).",
            f"- Day-7 over day-3 estimate: {p['day7_over_day3_estimate_range'][0]:.2f}-"
            f"{p['day7_over_day3_estimate_range'][1]:.2f} with constant true clearance.",
        ]
    lines.append(
        "- Estimator applied to the published day-1/day-3 medians (74.6 kg, Q as 0.1668 L/day): "
        f"5 mg/kg {medians['5 mg/kg'][printed]['male']:.2f} (male V1) / "
        f"{medians['5 mg/kg'][printed]['female']:.2f} (female V1); 10 mg/kg "
        f"{medians['10 mg/kg'][printed]['male']:.2f} / {medians['10 mg/kg'][printed]['female']:.2f} L/day."
    )
    write_summary(out / "summary.md", "E1 - estimator artefact (constant true clearance)", lines)
    return summary


def _rapid_cases(grid: pd.DataFrame) -> dict[str, Any]:
    """Scenarios with true Q >= 4 L/day whose levels still fall inside the observed IQRs."""
    rapid = grid[(grid.true_q >= 4.0) & grid.consistent_iqr]
    if rapid.empty:
        return {"scenarios": 0}
    return {
        "scenarios": int(len(rapid)),
        "largest_total_volume_l": float((rapid.true_v1 + rapid.true_v2).max()),
        "smallest_true_cl_l_day": float(rapid.true_cl.min()),
        "formula_total_volume_l": float(
            grid.true_v1[np.isclose(grid.v1_scale, 1.0)].iloc[0] + 4.13
        ),
    }


def _figures(grid: pd.DataFrame, out: Any, printed: str) -> None:
    panel = grid[np.isclose(grid.v1_scale, 1.0) & np.isclose(grid.true_v2, 2.5)]
    labels = list(q_readings())
    figure, axes = new_figure(10.5, 3.9, ncols=3, sharey=True)
    for axis, label in zip(axes, labels, strict=True):
        table = panel.pivot(index="true_cl", columns="true_q", values=f"bias_day3|{label}") * 100
        mesh = axis.pcolormesh(
            np.arange(table.shape[1] + 1),
            np.arange(table.shape[0] + 1),
            table.to_numpy(),
            cmap=DIVERGING,
            vmin=-100,
            vmax=100,
        )
        consistent = panel.pivot(index="true_cl", columns="true_q", values="consistent_iqr")
        rows, cols = np.nonzero(consistent.to_numpy())
        axis.scatter(cols + 0.5, rows + 0.5, s=14, facecolor="none", edgecolor=INK, linewidth=0.8)
        ticks = np.arange(0, table.shape[1], 4)
        axis.set_xticks(ticks + 0.5, [f"{table.columns[i]:.2g}" for i in ticks])
        axis.set_yticks(np.arange(table.shape[0]) + 0.5, [f"{v:.1f}" for v in table.index])
        axis.set_xlabel("True Q (L/day)")
        axis.set_title(f"Estimator Q read as {label}", fontsize=9, color=MUTED, loc="left")
        axis.grid(False)
    axes[0].set_ylabel("True clearance (L/day)")
    figure.colorbar(mesh, ax=axes, label="Bias of day-3 estimate (%)", shrink=0.85)
    save_figure(
        figure,
        out / "bias_heatmap_day3",
        "Day-3 clearance estimate vs constant truth (circles: levels inside observed IQR)",
    )

    figure, axis = new_figure(7.2, 4.2)
    line = panel[np.isclose(panel.true_cl, 0.4)].sort_values("true_q")
    for color, window, name in zip(
        SERIES,
        ("day3", "day7", "day30"),
        ("Day 3", "Day 7", "Day 30 (assumed schedule)"),
        strict=True,
    ):
        axis.plot(line.true_q, line[f"est_{window}|{printed}"], color=color, lw=2, label=name)
        axis.annotate(
            name,
            (line.true_q.iloc[-1], line[f"est_{window}|{printed}"].iloc[-1]),
            xytext=(4, 0),
            textcoords="offset points",
            fontsize=8,
            color=INK,
            va="center",
        )
    axis.axhline(0.4, color=MUTED, lw=1, ls="--")
    axis.annotate(
        "true clearance 0.40",
        (0.05, 0.4),
        xytext=(0, 4),
        textcoords="offset points",
        fontsize=8,
        color=MUTED,
    )
    axis.set_xscale("log")
    axis.set_xlim(0.05, 40)
    axis.set_xlabel("True Q (L/day)")
    axis.set_ylabel("Estimated clearance (L/day), Q fixed at 0.1668 L/day")
    axis.legend(frameon=False, fontsize=8, loc="upper left")
    save_figure(figure, out / "estimate_vs_true_q", "Constant true clearance, estimate by window")


if __name__ == "__main__":
    print(run()["verdict"])
