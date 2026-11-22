"""Approximate Bayesian computation against published aggregate targets (synthetic).

No individual data are fitted. Virtual populations are simulated from prior draws
of population-level parameters; the draws whose summary statistics lie closest to
the pre-registered calibration targets are accepted (docs/asuc/protocol.md,
section 5). Held-out targets are never part of the distance.
"""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np
import pandas as pd
from scipy.stats import rankdata

from inflammappbpk.asuc.vpop import (
    HYPERPARAMETERS,
    assign_salvage,
    hyperparameter_names,
    sample_covariates,
    sample_prior,
    simulate_trial,
)
from inflammappbpk.paths import data_root

#: Virtual patients per arm in each simulated population (2:1 as in the trial).
ARM_SIZES = {5.0: 100, 10.0: 50}
#: Populations simulated together in one stacked solve. The solver's step size and
#: error norm are shared across the stack, so results are reproducible for a fixed
#: BATCH, ARM_SIZES and seed; changing either moves values at about rtol level.
BATCH = 20
#: Accepted fraction of prior draws.
ACCEPT_FRACTION = 0.05
#: Calibration statistics -> (target id, field of targets.csv, log offset, tolerance scale).
CALIBRATION_STATISTICS: dict[str, tuple[str, str, float, float]] = {
    **{
        f"serum_day{day}_{dose}_{stat}": (tid, field, 0.0, 0.10 if stat == "median" else 0.20)
        for (day, dose), tid in {
            (1, 5): "T01",
            (1, 10): "T02",
            (3, 5): "T03",
            (3, 10): "T04",
        }.items()
        for stat, field in (("median", "value"), ("q1", "lower"), ("q3", "upper"))
    },
    **{
        f"faecal_day{day}_5_{stat}": (tid, field, 0.1, 0.5 if stat == "median" else 1.0)
        for day, tid in {1: "T05", 3: "T07"}.items()
        for stat, field in (("median", "value"), ("q1", "lower"), ("q3", "upper"))
    },
}
#: Held-out label -> (statistic column, target id, field of targets.csv).
HELD_OUT = {
    "H1 faecal day 1, 10 mg/kg (median)": ("faecal_day1_10_median", "T06", "value"),
    "H1 faecal day 3, 10 mg/kg (median)": ("faecal_day3_10_median", "T08", "value"),
    "H2 early clearance, 5 mg/kg (median)": ("est_early_5_median", "T13", "value"),
    "H2 early clearance, 10 mg/kg (median)": ("est_early_10_median", "T14", "value"),
    "H3 day-7 clearance, all (median)": ("est_day7_all_median", "T10", "value"),
    "H4 rho faecal day 1 vs early clearance": ("rho_faecal_day1_clearance", "T19", "value"),
    "H4 rho faecal day 3 vs early clearance": ("rho_faecal_day3_clearance", "T20", "value"),
}


def targets() -> pd.DataFrame:
    """Published aggregate targets (data/asuc/targets.csv), indexed by target id."""
    return pd.read_csv(data_root() / "asuc/targets.csv").set_index("target_id")


def _spearman_rows(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Row-wise Spearman correlation of two (K, n) arrays, ignoring NaN pairs."""
    result = np.full(a.shape[0], np.nan)
    for k in range(a.shape[0]):
        keep = np.isfinite(a[k]) & np.isfinite(b[k])
        if keep.sum() > 3 and np.ptp(a[k][keep]) > 0 and np.ptp(b[k][keep]) > 0:
            result[k] = np.corrcoef(rankdata(a[k][keep]), rankdata(b[k][keep]))[0, 1]
    return result


def simulate_populations(
    model_id: str, hyper: Mapping[str, np.ndarray], rng: np.random.Generator
) -> pd.DataFrame:
    """Summary statistics of one virtual trial per row of ``hyper``.

    ``hyper`` maps every population-level parameter to an array of shape (K,).
    Each population has ``ARM_SIZES`` patients per arm, salvage doses at the
    published frequencies (assigned at random) and correct dosing records in the
    estimator. Returns K rows: serum and faecal quartiles by arm, estimated
    clearance by window and arm, faecal-clearance rank correlations, and truth
    diagnostics (true clearance, faecal share of elimination, dose fraction lost
    in faeces by day 7).
    """
    populations = len(next(iter(hyper.values())))
    per_population = int(sum(ARM_SIZES.values()))
    total = populations * per_population
    per_patient = {
        name: np.repeat(np.asarray(values, dtype=float), per_population)
        for name, values in hyper.items()
    }
    arm = np.concatenate([np.full(size, dose) for dose, size in ARM_SIZES.items()])
    dose = np.tile(arm, populations)
    covariates = sample_covariates(total, rng)
    trial = simulate_trial(
        model_id, per_patient, covariates, dose, rng, salvage_mg_kg=assign_salvage(total, rng)
    )
    estimates = trial.estimates()
    shape = (populations, per_population)
    arms = {5.0: arm == 5.0, 10.0: arm == 10.0}

    def block(values: np.ndarray) -> np.ndarray:
        return np.asarray(values, dtype=float).reshape(shape)

    stats: dict[str, np.ndarray] = {}
    for index, day in ((0, 1), (1, 3)):
        for dose_value, mask in arms.items():
            serum = block(trial.serum[:, index])[:, mask]
            faecal = block(trial.faecal[float(day)])[:, mask]
            tag = f"day{day}_{dose_value:g}"
            for name, q in (("q1", 25), ("median", 50), ("q3", 75)):
                stats[f"serum_{tag}_{name}"] = np.percentile(serum, q, axis=1)
                stats[f"faecal_{tag}_{name}"] = np.percentile(faecal, q, axis=1)
            stats[f"faecal_{tag}_detectable"] = (faecal > 0).mean(axis=1)
    early, day3, day7 = (
        block(estimates["early"]),
        block(estimates["day3"]),
        block(estimates["day7"]),
    )
    for dose_value, mask in arms.items():
        stats[f"est_early_{dose_value:g}_median"] = np.nanmedian(early[:, mask], axis=1)
        stats[f"est_day3_{dose_value:g}_median"] = np.nanmedian(day3[:, mask], axis=1)
    stats["est_early_ratio_10_over_5"] = stats["est_early_10_median"] / stats["est_early_5_median"]
    stats["est_day3_all_median"] = np.nanmedian(day3, axis=1)
    stats["est_day7_all_median"] = np.nanmedian(day7, axis=1)
    stats["est_early_all_median"] = np.nanmedian(early, axis=1)
    for day in (1, 3):
        stats[f"rho_faecal_day{day}_clearance"] = _spearman_rows(
            block(trial.faecal[float(day)]), early
        )
    truth = trial.truth
    oracle = truth.oracle_clearance(0.0, 7.0)
    faecal_cl = oracle["faecal_serum"] + oracle["faecal_tissue"] + oracle["enteric_protein_loss"]
    stats["true_cl_median"] = np.median(block(oracle["total"]), axis=1)
    stats["true_proteolytic_cl_median"] = np.median(block(oracle["proteolysis"]), axis=1)
    stats["true_faecal_share_median"] = np.median(block(faecal_cl / oracle["total"]), axis=1)
    lost = (
        truth.eliminated["faecal_serum"]
        + truth.eliminated["faecal_tissue"]
        + truth.eliminated["enteric_protein_loss"]
    )[:, -1]
    stats["dose_fraction_in_faeces_day7_mean"] = block(lost / truth.dose_in[:, -1]).mean(axis=1)
    stats["day3_bias_median"] = np.nanmedian(day3 / block(oracle["total"]) - 1.0, axis=1)
    return pd.DataFrame(stats)


def distance(stats: pd.DataFrame, model_id: str) -> np.ndarray:
    """Normalised distance to the calibration targets (root mean squared, unit = tolerance)."""
    table = targets()
    terms = []
    for name, (target_id, field, offset, scale) in CALIBRATION_STATISTICS.items():
        if name.startswith("faecal") and model_id not in {"M3", "M4", "M5"}:
            continue  # models without a faecal pathway are judged on serum only
        observed = float(table.loc[target_id, field])
        terms.append((np.log(stats[name].to_numpy() + offset) - np.log(observed + offset)) / scale)
    result: np.ndarray = np.sqrt(np.mean(np.square(terms), axis=0))
    return result


def abc_rejection(model_id: str, draws: int, seed: int) -> pd.DataFrame:
    """Prior draws, simulated statistics, distance and acceptance flag for ``model_id``.

    Columns: every hyperparameter, every statistic of ``simulate_populations``,
    ``distance`` and ``accepted`` (closest ``ACCEPT_FRACTION`` of draws). Fully
    determined by ``seed``.
    """
    rng = np.random.default_rng(seed)
    prior = sample_prior(model_id, draws, rng)
    parts = []
    for start in range(0, draws, BATCH):
        chunk = {name: values[start : start + BATCH] for name, values in prior.items()}
        parts.append(simulate_populations(model_id, chunk, rng))
    stats = pd.concat(parts, ignore_index=True)
    frame = pd.concat([pd.DataFrame(prior), stats], axis=1)
    frame["distance"] = distance(stats, model_id)
    finite = np.isfinite(frame.distance.to_numpy())
    cutoff = np.quantile(frame.distance[finite], ACCEPT_FRACTION)
    frame["accepted"] = finite & (frame.distance <= cutoff)
    frame.insert(0, "model", model_id)
    return frame


def held_out_assessment(frame: pd.DataFrame) -> pd.DataFrame:
    """Pre-registered hold-out test on the accepted draws.

    A target is ``predicted`` if the observed value lies inside the central 90%
    interval of the accepted simulations and the interval is narrower than a
    five-fold range (for correlations: narrower than 0.6 in absolute width).
    """
    table = targets()
    accepted = frame[frame.accepted]
    rows = []
    for label, (column, target_id, field) in HELD_OUT.items():
        observed = float(table.loc[target_id, field])
        values = accepted[column].dropna().to_numpy()
        if not len(values):
            rows.append(
                {"target": label, "observed": observed, "predicted": False, "note": "not simulated"}
            )
            continue
        low, mid, high = np.percentile(values, [5, 50, 95])
        is_rho = column.startswith("rho")
        narrow = (high - low) < 0.6 if is_rho else (low > 0 and high / low < 5.0)
        rows.append(
            {
                "target": label,
                "observed": observed,
                "simulated_p05": low,
                "simulated_median": mid,
                "simulated_p95": high,
                "inside_interval": bool(low <= observed <= high),
                "interval_narrow_enough": bool(narrow),
                "predicted": bool(low <= observed <= high and narrow),
            }
        )
    return pd.DataFrame(rows)


def identifiability(frame: pd.DataFrame) -> pd.DataFrame:
    """Posterior : prior inter-quartile-range ratio per free parameter (on its sampling scale).

    A parameter is called identified from the calibration targets if the ratio is
    below 0.5 (pre-registered).
    """
    model_id = str(frame.model.iloc[0])
    accepted = frame[frame.accepted]
    rows = []
    for name in hyperparameter_names(model_id):
        scale = HYPERPARAMETERS[name][1]
        prior = np.log(frame[name]) if scale == "log" else frame[name]
        posterior = np.log(accepted[name]) if scale == "log" else accepted[name]
        ratio = float(np.subtract(*np.percentile(posterior, [75, 25]))) / float(
            np.subtract(*np.percentile(prior, [75, 25]))
        )
        rows.append(
            {
                "parameter": name,
                "parameter_id": HYPERPARAMETERS[name][0],
                "prior_median": float(frame[name].median()),
                "posterior_p05": float(accepted[name].quantile(0.05)),
                "posterior_median": float(accepted[name].median()),
                "posterior_p95": float(accepted[name].quantile(0.95)),
                "iqr_ratio": ratio,
                "identified": bool(ratio < 0.5),
            }
        )
    return pd.DataFrame(rows)
