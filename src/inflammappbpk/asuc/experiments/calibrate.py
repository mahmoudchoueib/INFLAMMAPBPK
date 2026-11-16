"""B5 calibration, hold-out test and identifiability for M0, M3 and M4. Synthetic.

Pre-registered in docs/asuc/protocol.md, sections 5 and 6. Writes the accepted
parameter sets used by E3, E4 and the measurement ranking.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from inflammappbpk.asuc.calibration import (
    ACCEPT_FRACTION,
    ARM_SIZES,
    CALIBRATION_STATISTICS,
    abc_rejection,
    held_out_assessment,
    identifiability,
)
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
from inflammappbpk.asuc.observations import faecal_supernatant
from inflammappbpk.asuc.truth_models import simulate
from inflammappbpk.asuc.vpop import (
    ALBUMIN_MEAN,
    CRP_MEDIAN,
    WEIGHT_MEAN,
    Covariates,
    draw_patients,
    hyperparameter_names,
)
from inflammappbpk.measurement_design import rank_measurements

SEEDS = {"M0": 11601, "M3": 11603, "M4": 11604}
DRAWS = {"M0": 4000, "M3": 12000, "M4": 12000}
#: Candidate measurements for the ranking; all are synthetic expected values.
MEASUREMENT_CHANNELS = (
    "serum",
    "faecal_concentration",
    "faecal_mass",
    "faecal_total",
    "tissue_free",
)
MEASUREMENT_DAYS = (1.0, 2.0, 3.0, 5.0, 7.0)
MEASUREMENT_NOTES = {
    "serum": "serum infliximab (as measured in PREDICT-UC)",
    "faecal_concentration": "faecal supernatant concentration (as measured in PREDICT-UC)",
    "faecal_mass": "24-h faecal infliximab mass: concentration x measured stool volume",
    "faecal_total": "24-h faecal mass with an assay that also recovers fragments",
    "tissue_free": "free infliximab in a colon biopsy",
}


def measurement_curves(accepted: pd.DataFrame, model_id: str, limit: int = 150) -> pd.DataFrame:
    """Expected measurements of a typical 5 mg/kg patient for each accepted set.

    One candidate per accepted parameter set (at most ``limit``, closest first);
    ``faecal_fraction`` is the dose fraction lost in faeces by day 7, the quantity
    the measurements are asked to resolve.
    """
    chosen = accepted.sort_values("distance").head(limit).reset_index(drop=True)
    n = len(chosen)
    hyper = {name: chosen[name].to_numpy() for name in chosen.columns if name in _all_hyper()}
    covariates = Covariates(
        weight=np.full(n, WEIGHT_MEAN),
        female=np.zeros(n, dtype=bool),
        albumin=np.full(n, ALBUMIN_MEAN),
        crp=np.full(n, CRP_MEDIAN),
    )
    patients = draw_patients(
        model_id, hyper, covariates, np.random.default_rng(0), variability=False
    )
    grid = np.arange(0.0, 8.0)
    truth = simulate(patients, [0.0], 5.0 * covariates.weight[:, None], grid)
    lost = truth.eliminated["faecal_serum"] + truth.eliminated["faecal_tissue"]
    fraction = lost[:, -1] / truth.dose_in[:, -1]
    rows = []
    for day in MEASUREMENT_DAYS:
        shed = truth.faecal_shed(day)
        column = truth.index(day)
        rows.append(
            pd.DataFrame(
                {
                    "candidate": [f"set_{i}" for i in range(n)],
                    "day": day,
                    "serum": truth.serum[:, column],
                    "faecal_concentration": faecal_supernatant(
                        shed, 1.0, hyper["recovery"], hyper["stool_water"], lloq=0.0
                    ),
                    "faecal_mass": shed * hyper["recovery"],
                    "faecal_total": shed,
                    "tissue_free": truth.tissue_free[:, column],
                    "faecal_fraction": fraction,
                }
            )
        )
    return pd.concat(rows, ignore_index=True)


def _all_hyper() -> set[str]:
    from inflammappbpk.asuc.vpop import HYPERPARAMETERS

    return set(HYPERPARAMETERS)


def rank_additional_measurements(curves: pd.DataFrame) -> pd.DataFrame:
    """Which single extra measurement best resolves the faecal loss fraction?

    Two complementary scores per measurement type (best day reported):
    the share of variance of log faecal fraction explained across accepted sets
    (rank correlation squared), and the worst-pair separation reached by the
    existing greedy design screen when that type alone is added (pairs of
    accepted sets differing at least 1.5-fold in faecal fraction).
    """
    names = curves.candidate.unique().tolist()
    last = curves[curves.day == max(MEASUREMENT_DAYS)].set_index("candidate")
    target = np.log(last.faecal_fraction.clip(lower=1e-12))
    rows = []
    for channel in MEASUREMENT_CHANNELS:
        best_day, best_r2 = None, -1.0
        for day in MEASUREMENT_DAYS:
            values = curves[curves.day == day].set_index("candidate")[channel].reindex(names)
            r = pd.Series(np.log(values.clip(lower=1e-12))).corr(
                target.reindex(names), method="spearman"
            )
            if np.isfinite(r) and r * r > best_r2:
                best_day, best_r2 = day, float(r * r)
        chosen, status = rank_measurements(
            curves,
            names,
            MEASUREMENT_DAYS,
            [channel],
            budget=1,
            cv=0.2,
            noise_floor=0.03,
            target_column="faecal_fraction",
            allowed_channels=MEASUREMENT_CHANNELS,
        )
        rows.append(
            {
                "measurement": channel,
                "description": MEASUREMENT_NOTES[channel],
                "best_day": best_day,
                "rank_variance_explained": best_r2,
                "design_screen_status": status["status"],
                "pairs_to_resolve": status["pairs"],
                "worst_pair_separation": float(chosen.worst_pair_separation.iloc[0])
                if len(chosen)
                else 0.0,
            }
        )
    return pd.DataFrame(rows).sort_values("rank_variance_explained", ascending=False)


def posterior_figure(frames: dict[str, pd.DataFrame], out: Path) -> None:
    """Prior draws and accepted sets of the population-median true clearance, per model."""
    published = float(targets().loc["T09", "value"])
    figure, axes = new_figure(10.0, 3.8, ncols=len(frames))
    for axis, color, (model_id, frame) in zip(axes, SERIES, frames.items(), strict=False):
        accepted = frame[frame.accepted]
        axis.hist(
            frame.true_cl_median,
            bins=30,
            color=MUTED,
            alpha=0.35,
            density=True,
            label="prior draws",
        )
        axis.hist(
            accepted.true_cl_median,
            bins=20,
            color=color,
            alpha=0.85,
            density=True,
            label="accepted",
        )
        axis.axvline(published, color=INK, lw=1, ls="--")
        axis.set_ylim(0, axis.get_ylim()[1] * 1.3)
        axis.annotate(
            f"published day-3\nestimate {published:g}",
            (published, axis.get_ylim()[1]),
            xytext=(4, -24),
            textcoords="offset points",
            fontsize=7,
            color=INK,
        )
        axis.set_title(model_id, fontsize=9, color=MUTED, loc="left")
        axis.set_xlabel("True clearance, population median (L/day)")
        axis.legend(frameon=False, fontsize=7, loc="center right")
    axes[0].set_ylabel("Density")
    save_figure(
        figure,
        out / "true_clearance_posterior",
        "True clearance compatible with the aggregate targets",
    )


def run() -> dict[str, Any]:
    """Run the calibration for M0, M3 and M4; write results/asuc/calibration."""
    out = output_dir("calibration")
    config = {
        "draws": DRAWS,
        "accept_fraction": ACCEPT_FRACTION,
        "arm_sizes": {f"{k:g}": v for k, v in ARM_SIZES.items()},
        "calibration_statistics": {k: list(v) for k, v in CALIBRATION_STATISTICS.items()},
    }
    obs = targets()
    summary: dict[str, Any] = {"experiment": "B5 calibration by ABC rejection", "models": {}}
    frames: dict[str, pd.DataFrame] = {}
    for model_id, seed in SEEDS.items():
        frame = abc_rejection(model_id, DRAWS[model_id], seed)
        write_table(out / f"abc_{model_id}.csv", frame, config=config, seed=seed)
        accepted = frame[frame.accepted]
        write_table(out / f"accepted_{model_id}.csv", accepted, config=config, seed=seed)
        held = held_out_assessment(frame)
        write_table(out / f"held_out_{model_id}.csv", held, config=config, seed=seed)
        ident = identifiability(frame)
        write_table(out / f"identifiability_{model_id}.csv", ident, config=config, seed=seed)
        fit = {
            name: {
                "observed": float(obs.loc[tid, field]),
                "accepted_median": float(accepted[name].median()),
                "accepted_p05": float(accepted[name].quantile(0.05)),
                "accepted_p95": float(accepted[name].quantile(0.95)),
            }
            for name, (tid, field, _, _) in CALIBRATION_STATISTICS.items()
            if not (name.startswith("faecal") and model_id == "M0")
        }
        diagnostics = {
            name: [float(accepted[name].quantile(q)) for q in (0.05, 0.5, 0.95)]
            for name in (
                "true_cl_median",
                "true_proteolytic_cl_median",
                "true_faecal_share_median",
                "dose_fraction_in_faeces_day7_mean",
                "est_day3_all_median",
                "day3_bias_median",
                "est_early_ratio_10_over_5",
            )
        }
        entry: dict[str, Any] = {
            "seed": seed,
            "draws": int(len(frame)),
            "accepted": int(len(accepted)),
            "tolerance_reached": float(accepted.distance.max()),
            "best_distance": float(frame.distance.min()),
            "calibration_fit": fit,
            "held_out": held.to_dict("records"),
            "held_out_predicted": int(held.predicted.sum()),
            "identifiability": ident.to_dict("records"),
            "truth_diagnostics_p05_median_p95": diagnostics,
            "free_parameters": hyperparameter_names(model_id),
        }
        if model_id in {"M3", "M4"}:
            curves = measurement_curves(accepted, model_id)
            ranking = rank_additional_measurements(curves)
            write_table(
                out / f"measurement_ranking_{model_id}.csv", ranking, config=config, seed=seed
            )
            entry["measurement_ranking"] = ranking.to_dict("records")
        summary["models"][model_id] = entry
        frames[model_id] = frame
    posterior_figure(frames, out)
    write_json(out / "summary.json", summary, config=config, seed=SEEDS)
    lines = []
    for model_id, entry in summary["models"].items():
        d = entry["truth_diagnostics_p05_median_p95"]
        lines += [
            f"## {model_id}",
            f"- {entry['accepted']} of {entry['draws']} draws accepted (tolerance {entry['tolerance_reached']:.2f}; "
            f"best {entry['best_distance']:.2f}).",
            f"- True clearance, population median: {d['true_cl_median'][1]:.2f} "
            f"({d['true_cl_median'][0]:.2f}-{d['true_cl_median'][2]:.2f}) L/day; simulated day-3 estimate "
            f"{d['est_day3_all_median'][1]:.2f} L/day.",
            f"- Held-out targets predicted: {entry['held_out_predicted']} of {len(entry['held_out'])}.",
            "- Identified parameters (IQR ratio < 0.5): "
            + (
                ", ".join(r["parameter"] for r in entry["identifiability"] if r["identified"])
                or "none"
            )
            + ".",
            "",
        ]
    write_summary(out / "summary.md", "B5 - calibration, hold-out and identifiability", lines)
    return summary


if __name__ == "__main__":
    result = run()
    for name, entry in result["models"].items():
        print(name, entry["accepted"], entry["tolerance_reached"], entry["held_out_predicted"])
