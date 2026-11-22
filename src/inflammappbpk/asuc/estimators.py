"""Published infliximab clearance estimators, re-implemented as printed.

1. The PREDICT-UC on-treatment estimator (Li Wai Suen et al., Gastroenterology
   2026;170:118-131, p.121): two-compartment model with first-order elimination,
   V1 = 3.29 x (weight/77)^0.538 x 0.863^female, V2 = 4.13 L and Q = 0.1668 fixed;
   individual clearance by maximum likelihood under log-normal error. With one free
   parameter and a common error variance this is least squares on log concentration.
2. The Battat/Fasanmade pre-dose formula (Con et al., JCC 2026, p.7).
3. The oracle clearance of a truth model: amount eliminated per pathway divided by
   serum AUC over the same window.

The unit of Q is not printed in the source. ``Q_READINGS`` holds the three readings
examined in this study; none is asserted to be the one the authors used.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field, replace

import numpy as np

from inflammappbpk.asuc.parameters import value
from inflammappbpk.asuc.pk import two_compartment_concentration
from inflammappbpk.units import clearance_l_per_h_to_l_per_day

#: Nominal sampling days of each published estimation window (p.121).
WINDOWS: dict[str, tuple[float, ...]] = {
    "day3": (1.0, 3.0),
    "day7": (5.0, 7.0),
    "day30": (14.0, 30.0),
    "day90": (42.0, 90.0),
    "early": (1.0, 3.0, 5.0, 7.0),
}


def q_readings() -> dict[str, float]:
    """The three readings of the fixed Q examined here, all in L/day."""
    printed = value("ASUC_EST_Q")
    return {
        "0.1668 L/day": printed,
        "0.1668 L/h": clearance_l_per_h_to_l_per_day(printed),
        "Fasanmade 7.14 L/day": value("ASUC_FAS_Q"),
    }


@dataclass(frozen=True)
class EstimatorConfig:
    """Fixed quantities of the PREDICT-UC estimator.

    Volumes in L, ``q`` in L/day, ``infusion_day`` in days, ``lloq`` in ug/mL,
    ``bounds`` (L/day) limit the clearance search.
    """

    v1_reference: float = field(default_factory=lambda: value("ASUC_EST_V1_REF"))
    weight_reference: float = field(default_factory=lambda: value("ASUC_EST_V1_WEIGHT_REF"))
    weight_exponent: float = field(default_factory=lambda: value("ASUC_EST_V1_WEIGHT_EXP"))
    female_factor: float = field(default_factory=lambda: value("ASUC_EST_V1_FEMALE"))
    v2: float = field(default_factory=lambda: value("ASUC_EST_V2"))
    q: float = field(default_factory=lambda: value("ASUC_EST_Q"))
    infusion_day: float = field(default_factory=lambda: value("ASUC_INFUSION"))
    lloq: float = field(default_factory=lambda: value("ASUC_SERUM_LLOQ"))
    bounds: tuple[float, float] = (0.005, 50.0)

    def with_q(self, q_l_day: float) -> EstimatorConfig:
        """Copy with a different fixed intercompartmental clearance (L/day)."""
        return replace(self, q=q_l_day)


def estimator_v1(
    weight_kg: np.ndarray | float, female: np.ndarray | bool, config: EstimatorConfig | None = None
) -> np.ndarray:
    """Fixed central volume (L) of the estimator for weight (kg) and sex."""
    c = config or EstimatorConfig()
    weight = np.asarray(weight_kg, dtype=float)
    sex = np.asarray(female, dtype=float)
    result: np.ndarray = (
        c.v1_reference * (weight / c.weight_reference) ** c.weight_exponent * c.female_factor**sex
    )
    return result


def _log_sse(
    log_cl: np.ndarray,
    log_observed: np.ndarray,
    valid: np.ndarray,
    v1: np.ndarray,
    config: EstimatorConfig,
    dose_times: np.ndarray,
    dose_amounts: np.ndarray,
    times: np.ndarray,
) -> np.ndarray:
    predicted = two_compartment_concentration(
        np.exp(log_cl),
        v1,
        config.v2,
        config.q,
        dose_times,
        dose_amounts,
        config.infusion_day,
        times,
    )
    residual = np.where(valid, np.log(np.maximum(predicted, 1e-300)) - log_observed, 0.0)
    result: np.ndarray = np.sum(residual * residual, axis=1)
    return result


def estimate_clearance(
    times: Sequence[float] | np.ndarray,
    concentrations: np.ndarray,
    dose_times: Sequence[float] | np.ndarray,
    dose_amounts: np.ndarray,
    weight_kg: np.ndarray | float,
    female: np.ndarray | bool,
    config: EstimatorConfig | None = None,
) -> np.ndarray:
    """PREDICT-UC individual clearance (L/day) from serum levels.

    ``times`` (T,) days after the first infusion start; ``concentrations`` (P, T)
    or (T,) in ug/mL, with NaN for a missing sample and any value below the LLOQ
    (including 0) treated as undetectable and replaced by half the LLOQ, as in the
    paper; ``dose_times`` (D,) days and ``dose_amounts`` (D,) or (P, D) in mg are
    the doses *as entered into the estimator*; ``weight_kg`` and ``female`` are
    scalars or (P,). Returns (P,), NaN where a patient has no usable sample.

    The likelihood is maximised over log clearance by a coarse grid followed by a
    vectorised golden-section search (relative precision better than 1e-7).
    """
    c = config or EstimatorConfig()
    observed = np.atleast_2d(np.asarray(concentrations, dtype=float))
    patients = observed.shape[0]
    t = np.asarray(times, dtype=float)
    starts = np.asarray(dose_times, dtype=float)
    amounts = np.broadcast_to(np.asarray(dose_amounts, dtype=float), (patients, starts.shape[0]))
    v1 = np.broadcast_to(estimator_v1(weight_kg, female, c), (patients,)).astype(float)
    valid = np.isfinite(observed)
    filled = np.where(valid & (observed < c.lloq), 0.5 * c.lloq, observed)
    log_observed = np.log(np.where(valid, filled, 1.0))

    def objective(log_cl: np.ndarray) -> np.ndarray:
        return _log_sse(log_cl, log_observed, valid, v1, c, starts, amounts, t)

    grid = np.linspace(np.log(c.bounds[0]), np.log(c.bounds[1]), 121)
    surface = np.stack([objective(np.full(patients, g)) for g in grid], axis=1)
    best = np.argmin(surface, axis=1)
    low = grid[np.maximum(best - 1, 0)]
    high = grid[np.minimum(best + 1, len(grid) - 1)]
    ratio = (np.sqrt(5.0) - 1.0) / 2.0
    x1, x2 = high - ratio * (high - low), low + ratio * (high - low)
    f1, f2 = objective(x1), objective(x2)
    for _ in range(36):
        left = f1 < f2
        high = np.where(left, x2, high)
        low = np.where(left, low, x1)
        x1_new = high - ratio * (high - low)
        x2_new = low + ratio * (high - low)
        f1_new, f2_new = objective(x1_new), objective(x2_new)
        x1, x2, f1, f2 = x1_new, x2_new, f1_new, f2_new
    estimate = np.exp(0.5 * (low + high))
    result: np.ndarray = np.where(valid.any(axis=1), estimate, np.nan)
    return result


def estimate_windows(
    sample_times: Sequence[float] | np.ndarray,
    concentrations: np.ndarray,
    dose_times: Sequence[float] | np.ndarray,
    dose_amounts: np.ndarray,
    weight_kg: np.ndarray | float,
    female: np.ndarray | bool,
    config: EstimatorConfig | None = None,
    windows: Mapping[str, tuple[float, ...]] | None = None,
) -> dict[str, np.ndarray]:
    """Clearance (L/day) for each published window whose nominal days were sampled.

    ``sample_times`` (T,) must contain the nominal days of a window for it to be
    estimated; windows with missing nominal days are skipped.
    """
    t = np.asarray(sample_times, dtype=float)
    observed = np.atleast_2d(np.asarray(concentrations, dtype=float))
    estimates: dict[str, np.ndarray] = {}
    for name, days in (windows or WINDOWS).items():
        index = [int(np.argmin(np.abs(t - day))) for day in days]
        if any(abs(t[i] - day) > 1e-9 for i, day in zip(index, days, strict=True)):
            continue
        estimates[name] = estimate_clearance(
            t[index], observed[:, index], dose_times, dose_amounts, weight_kg, female, config
        )
    return estimates


def predose_clearance(
    albumin_g_l: np.ndarray | float,
    female: np.ndarray | bool,
    antibodies: np.ndarray | bool = False,
) -> np.ndarray:
    """Battat/Fasanmade pre-dose clearance (L/day).

    CL = 0.407 x (ALB / 4.1)^-1.54 x 1.471^ATI x 0.764^SEX with albumin in g/dL
    (argument in g/L is converted), SEX = 1 for female, ATI = 1 if antibodies to
    infliximab are present (0 in infliximab-naive patients).
    """
    albumin_g_dl = np.asarray(albumin_g_l, dtype=float) / 10.0
    if np.any(albumin_g_dl <= 0):
        raise ValueError("Albumin must be positive")
    result: np.ndarray = (
        value("ASUC_BAT_CL_REF")
        * (albumin_g_dl / value("ASUC_BAT_ALB_REF")) ** value("ASUC_BAT_ALB_EXP")
        * value("ASUC_BAT_ATI") ** np.asarray(antibodies, dtype=float)
        * value("ASUC_BAT_FEMALE") ** np.asarray(female, dtype=float)
    )
    return result


def oracle_clearance(
    eliminated_start: Mapping[str, np.ndarray],
    eliminated_end: Mapping[str, np.ndarray],
    auc_start: np.ndarray,
    auc_end: np.ndarray,
) -> dict[str, np.ndarray]:
    """True time-averaged clearance (L/day) per elimination pathway over a window.

    ``eliminated_*`` map pathway name to cumulative amount eliminated at the window
    start and end; ``auc_*`` are cumulative serum AUC in the matching unit (for
    example nmol and nmol*day/L, or mg and ug*day/mL).
    Returns the per-pathway values and their sum under ``"total"``.
    """
    exposure = np.asarray(auc_end, dtype=float) - np.asarray(auc_start, dtype=float)
    if np.any(exposure <= 0):
        raise ValueError("Serum AUC must increase over the window")
    result = {
        name: (np.asarray(eliminated_end[name]) - np.asarray(eliminated_start[name])) / exposure
        for name in eliminated_end
    }
    result["total"] = np.sum(list(result.values()), axis=0)
    return result
