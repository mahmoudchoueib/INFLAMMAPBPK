"""Assay-aware local tissue identifiability laboratory; not a calibrated PBPK model.

Concentrations share a hypothetical tissue-equivalent ug/mL basis. Linear binding
is a local approximation with no receptor capacity or clinical efficacy model.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import asdict, dataclass, replace
from functools import lru_cache
from typing import Any

import numpy as np
import pandas as pd
from scipy.linalg import expm


@dataclass(frozen=True)
class TissueParameters:
    """Assumed local tissue rates and assay fractions (synthetic; registry rows TL_*).

    Units: influx, exit, binding, dissociation and internalisation are 1/day
    (influx multiplies plasma ug/mL to give tissue-equivalent ug/mL per day);
    recovery, blood_fraction and bound_detection are fractions.
    """

    influx: float = 0.15
    exit: float = 0.2
    binding: float = 0.8
    dissociation: float = 0.1
    internalisation: float = 0.05
    recovery: float = 0.7
    blood_fraction: float = 0.05
    bound_detection: float = 1.0

    def validate(self) -> None:
        values = asdict(self)
        if not all(np.isfinite(v) and v >= 0 for v in values.values()):
            raise ValueError("Parameters must be finite and nonnegative")
        if not 0 < self.recovery <= 1:
            raise ValueError("Recovery must be in (0, 1]")
        if not 0 <= self.blood_fraction < 1 or self.bound_detection > 1:
            raise ValueError("Assay fractions must be in [0, 1]; blood fraction < 1")
        if self.exit == 0 or self.dissociation + self.internalisation == 0:
            raise ValueError("Tissue exit and bound turnover must be positive")


def system_matrix(p: TissueParameters, half_life: float) -> np.ndarray:
    """States: plasma, free, bound, input, exit, internalised, free AUC, bound AUC."""
    p.validate()
    if not np.isfinite(half_life) or half_life <= 0:
        raise ValueError("Half-life must be positive and finite")
    m = np.zeros((8, 8))
    m[0, 0] = -np.log(2) / half_life
    m[1, :3] = [p.influx, -p.exit - p.binding, p.dissociation]
    m[2, 1:3] = [p.binding, -p.dissociation - p.internalisation]
    m[3, 0], m[4, 1], m[5, 2] = p.influx, p.exit, p.internalisation
    m[6, 1], m[7, 2] = 1, 1
    return m


def simulate(
    p: TissueParameters,
    times: Sequence[float] | np.ndarray,
    half_life: float = 26,
    plasma_initial: float = 20,
) -> pd.DataFrame:
    """Exact matrix propagation from empty tissue and a prescribed plasma decay.

    ``times`` and ``half_life`` are in days, ``plasma_initial`` in ug/mL; returned
    concentrations are tissue-equivalent ug/mL and AUCs ug*day/mL. Plasma is an
    external driver without tissue feedback. The balance audit is for this local
    subsystem in concentration-equivalent units, not whole-body mass.
    """
    t = np.asarray(times, dtype=float)
    if t.ndim != 1 or not len(t) or not np.isfinite(t).all():
        raise ValueError("Times must be a nonempty finite vector")
    if t[0] < 0 or np.any(np.diff(t) <= 0):
        raise ValueError("Times must be nonnegative and strictly increasing")
    if not np.isfinite(plasma_initial) or plasma_initial <= 0:
        raise ValueError("Initial plasma concentration must be positive and finite")
    matrix = system_matrix(p, half_life)

    @lru_cache(maxsize=256)
    def step(dt: float) -> np.ndarray:
        result: np.ndarray = expm(matrix * dt)
        return result

    state = np.array([plasma_initial, 0, 0, 0, 0, 0, 0, 0.0])
    states, previous = [], 0.0
    for point in t:
        state = step(round(float(point - previous), 12)) @ state
        states.append(state.copy())
        previous = point
    frame = pd.DataFrame(
        states,
        columns=[
            "plasma",
            "free",
            "bound",
            "input",
            "exit",
            "internalised",
            "free_auc",
            "bound_auc",
        ],
    )
    frame.insert(0, "day", t)
    frame["total"] = frame.free + frame.bound
    frame["biopsy"] = p.recovery * (
        p.blood_fraction * frame.plasma
        + (1 - p.blood_fraction) * (frame.free + p.bound_detection * frame.bound)
    )
    frame["balance_error"] = frame.total + frame.exit + frame.internalised - frame.input
    return frame


def transfer_coefficients(p: TissueParameters) -> np.ndarray:
    """Coefficients of total/plasma = influx*(s+z)/(s**2+a*s+b)."""
    p.validate()
    z = p.binding + p.dissociation + p.internalisation
    b = p.exit * (p.dissociation + p.internalisation) + p.binding * p.internalisation
    return np.array([p.influx, z, p.exit + z, b])


def equivalent_parameters(p: TissueParameters, internalisation: float) -> TissueParameters:
    """Construct an exact total-tissue-equivalent model, where rates remain physical.

    ``internalisation`` is in 1/day. The equivalence applies to free+bound, and to
    biopsy only if bound_detection=1. No optimisation against clinical data is
    performed.
    """
    _, z, _, b = transfer_coefficients(p)
    q = float(internalisation)
    if not np.isfinite(q) or q < 0 or abs(p.exit - q) < 1e-12:
        raise ValueError("Invalid internalisation value for this equivalence family")
    off = (b - q * (p.exit + z) + q * q) / (p.exit - q)
    result = replace(p, internalisation=q, dissociation=off, binding=z - off - q)
    result.validate()
    return result


RATE_NAMES = ("influx", "exit", "binding", "dissociation", "internalisation")


def sensitivity_audit(
    p: TissueParameters,
    times: Sequence[float] | np.ndarray,
    free_day: float | None = None,
    include_assay_nuisance: bool = False,
) -> dict[str, Any]:
    """Local log-output/log-rate Jacobian; assay nuisance quantities held known.

    ``times`` and ``free_day`` are in days. Rank uses a relative singular-value
    tolerance of 1e-6. Full local rank is not global identifiability or proof of
    useful precision in a real cohort.
    """

    def observed(parameters: TissueParameters) -> np.ndarray:
        y = simulate(parameters, times).biopsy.to_numpy()
        if free_day is not None:
            y = np.r_[y, simulate(parameters, [free_day]).free.to_numpy()]
        result: np.ndarray = np.log(y)
        return result

    columns = []
    eps = 1e-4
    names = RATE_NAMES + (("recovery", "blood_fraction") if include_assay_nuisance else ())
    for name in names:
        value = getattr(p, name)
        if value <= 0:
            raise ValueError("Log sensitivities require positive rates")
        high = observed(replace(p, **{name: value * np.exp(eps)}))
        low = observed(replace(p, **{name: value * np.exp(-eps)}))
        columns.append((high - low) / (2 * eps))
    singular = np.linalg.svd(np.column_stack(columns), compute_uv=False)
    return {
        "rank": int(np.sum(singular > singular[0] * 1e-6)),
        "parameters": len(names),
        "singular_values": singular.tolist(),
    }


def separation_score(
    a: Sequence[float] | np.ndarray | pd.Series,
    b: Sequence[float] | np.ndarray | pd.Series,
    cv: float = 0.15,
    noise_floor: float = 0.1,
) -> np.ndarray:
    """Pairwise signal separation, not statistical power or a clinical threshold.

    ``a`` and ``b`` are concentrations (ug/mL); ``cv`` is a fractional assay CV and
    ``noise_floor`` an additive SD in ug/mL (both assumed; registry MD_assay_noise_*).
    """
    if not np.isfinite([cv, noise_floor]).all() or cv <= 0 or noise_floor <= 0:
        raise ValueError("Noise assumptions must be positive and finite")
    a, b = np.asarray(a), np.asarray(b)
    noise = np.sqrt((cv * a) ** 2 + (cv * b) ** 2 + 2 * noise_floor**2)
    score: np.ndarray = np.abs(a - b) / noise
    return score


def design_screen(cv: float = 0.15, noise_floor: float = 0.1) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Rank candidate times by worst-case separation over 12 invented backgrounds."""
    days = np.array([0.5, 1, 2, 3, 5, 7, 10, 14, 21, 28, 42, 56])
    rows = []
    for half in [8.75, 14, 21, 26]:
        for scale in [0.5, 1, 2]:
            base = TissueParameters()
            base = replace(base, **{n: getattr(base, n) * scale for n in RATE_NAMES})
            a = simulate(equivalent_parameters(base, 0.005 * scale), days, half)
            b = simulate(equivalent_parameters(base, 0.06 * scale), days, half)
            for channel in ["biopsy", "free", "bound"]:
                score = separation_score(a[channel], b[channel], cv, noise_floor)
                for day, value in zip(days, score):
                    rows.append(
                        {
                            "day": day,
                            "channel": channel,
                            "half_life": half,
                            "rate_scale": scale,
                            "separation": float(value),
                        }
                    )
    raw = pd.DataFrame(rows)
    ranked = raw.groupby(["channel", "day"], as_index=False).agg(
        worst_case_separation=("separation", "min"),
        median_separation=("separation", "median"),
    )
    return raw, ranked.sort_values("worst_case_separation", ascending=False)
