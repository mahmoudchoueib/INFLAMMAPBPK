"""Closed-form linear two-compartment kinetics with zero-order infusions.

Units: clearances L/day, volumes L, time day, doses mg, concentrations ug/mL
(= mg/L). All functions are vectorised over patients (leading axis).
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

ArrayLike = float | np.ndarray


def _rate_term(rate: np.ndarray, duration: np.ndarray, elapsed: np.ndarray) -> np.ndarray:
    """Integral of exp(-rate * (elapsed - s)) for s over the delivered infusion time.

    ``duration`` is the infusion time already delivered (<= elapsed). The limit
    rate -> 0 (no decay) is ``duration``.
    """
    small = rate < 1e-12
    safe = np.where(small, 1.0, rate)
    decaying = -np.expm1(-safe * duration) / safe * np.exp(-safe * (elapsed - duration))
    return np.where(small, duration, decaying)


def two_compartment_concentration(
    clearance: ArrayLike,
    central_volume: ArrayLike,
    peripheral_volume: ArrayLike,
    intercompartmental_clearance: ArrayLike,
    dose_times: Sequence[float] | np.ndarray,
    dose_amounts: Sequence[float] | np.ndarray,
    infusion_duration: float,
    times: Sequence[float] | np.ndarray,
) -> np.ndarray:
    """Central concentration (ug/mL) of a linear two-compartment model.

    Parameters (P = patients, D = doses, T = sample times):
    ``clearance`` and ``intercompartmental_clearance`` in L/day and volumes in L,
    scalars or shape (P,); ``dose_times`` (D,) in days (infusion start);
    ``dose_amounts`` (D,) or (P, D) in mg; ``infusion_duration`` in days (> 0);
    ``times`` (T,) or (P, T) in days. Returns shape (P, T).

    A sample taken exactly at an infusion start is the pre-dose value. Doses of
    zero amount contribute nothing, so patient-specific schedules can be padded.
    """
    if infusion_duration <= 0:
        raise ValueError("Infusion duration (day) must be positive")
    cl, v1, v2, q = (
        np.atleast_1d(np.asarray(x, dtype=float))
        for x in (clearance, central_volume, peripheral_volume, intercompartmental_clearance)
    )
    cl, v1, v2, q = np.broadcast_arrays(cl, v1, v2, q)
    if np.any(v1 <= 0) or np.any(v2 <= 0) or np.any(cl < 0) or np.any(q < 0):
        raise ValueError("Volumes must be positive and clearances nonnegative")
    patients = cl.shape[0]
    starts = np.asarray(dose_times, dtype=float)
    amounts = np.asarray(dose_amounts, dtype=float)
    amounts = np.broadcast_to(amounts, (patients, starts.shape[0]))
    t = np.asarray(times, dtype=float)
    t = np.broadcast_to(t, (patients, t.shape[-1]))

    k10, k12, k21 = cl / v1, q / v1, q / v2
    total = k10 + k12 + k21
    root = np.sqrt(np.maximum(total * total - 4.0 * k10 * k21, 0.0))
    alpha, beta = 0.5 * (total + root), 0.5 * (total - root)
    gap = np.where(alpha - beta > 0, alpha - beta, 1.0)
    # Unit-bolus response C(t) * V1 = a * exp(-alpha t) + b * exp(-beta t).
    a = np.where(alpha - beta > 0, (alpha - k21) / gap, 1.0)
    b = np.where(alpha - beta > 0, (k21 - beta) / gap, 0.0)

    concentration = np.zeros(t.shape)
    for j, start in enumerate(starts):
        if np.all(t <= start):
            continue  # every sample precedes this infusion: its exact contribution is 0
        elapsed = np.maximum(t - start, 0.0)
        delivered = np.minimum(elapsed, infusion_duration)
        response = a[:, None] * _rate_term(alpha[:, None], delivered, elapsed) + b[
            :, None
        ] * _rate_term(beta[:, None], delivered, elapsed)
        concentration += amounts[:, j : j + 1] / infusion_duration / v1[:, None] * response
    return concentration
