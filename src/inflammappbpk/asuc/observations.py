"""Observation operators for virtual patients: serum ELISA, faecal supernatant, biomarkers.

All outputs are synthetic. An undetectable result is returned as 0.0, mirroring a
laboratory report; the PREDICT-UC estimator then substitutes half the LLOQ.
"""

from __future__ import annotations

import numpy as np

from inflammappbpk.asuc.parameters import value


def observe_serum(
    concentration: np.ndarray,
    rng: np.random.Generator | None = None,
    *,
    cv: float | None = None,
    lloq: float | None = None,
) -> np.ndarray:
    """Serum ELISA reading (ug/mL) of a true concentration (ug/mL).

    Multiplicative log-normal error with log-scale SD ``cv`` (default
    ASUC_SERUM_CV; no error if ``rng`` is None or ``cv`` is 0). Readings below
    ``lloq`` (default ASUC_SERUM_LLOQ) are reported as 0.0.
    """
    sd = value("ASUC_SERUM_CV") if cv is None else cv
    limit = value("ASUC_SERUM_LLOQ") if lloq is None else lloq
    truth = np.asarray(concentration, dtype=float)
    if sd < 0 or limit < 0:
        raise ValueError("Assay error and LLOQ must be nonnegative")
    reading = truth if rng is None or sd == 0 else truth * np.exp(rng.normal(0.0, sd, truth.shape))
    result: np.ndarray = np.where(reading < limit, 0.0, reading)
    return result


def faecal_supernatant(
    shed_mg: np.ndarray,
    window_day: float,
    recovery: np.ndarray | float,
    stool_water_l_day: np.ndarray | float,
    *,
    lloq: float | None = None,
) -> np.ndarray:
    """Faecal supernatant infliximab concentration (ug/mL).

    ``shed_mg`` is the intact drug that entered the lumen during the preceding
    ``window_day`` days; ``recovery`` is the product of assay recovery and the
    fraction still intact (0-1]; ``stool_water_l_day`` is the stool water volume
    (L/day). Concentration = shed rate x recovery / stool water volume, in mg/L =
    ug/mL. Values below ``lloq`` (default ASUC_FAECAL_LLOQ) are reported as 0.0.

    The reverse conversion, from a measured concentration to an amount lost, is
    deliberately not provided: it needs a stool volume that no cited study measured.
    """
    limit = value("ASUC_FAECAL_LLOQ") if lloq is None else lloq
    rec = np.asarray(recovery, dtype=float)
    volume = np.asarray(stool_water_l_day, dtype=float)
    if window_day <= 0 or np.any(volume <= 0) or np.any(rec < 0) or np.any(rec > 1):
        raise ValueError("Window and stool volume must be positive; recovery in [0, 1]")
    concentration = np.asarray(shed_mg, dtype=float) / window_day * rec / volume
    result: np.ndarray = np.where(concentration < limit, 0.0, concentration)
    return result


def crp_from_inflammation(crp_baseline_mg_l: np.ndarray, inflammation: np.ndarray) -> np.ndarray:
    """Assumed CRP (mg/L): baseline x I(t)^ASUC_E4_CRP_EXP. Exploratory use only (E4)."""
    result: np.ndarray = np.asarray(crp_baseline_mg_l, dtype=float) * np.maximum(
        np.asarray(inflammation, dtype=float), 0.0
    ) ** value("ASUC_E4_CRP_EXP")
    return result


def albumin_from_inflammation(
    albumin_baseline_g_l: np.ndarray, inflammation: np.ndarray
) -> np.ndarray:
    """Assumed albumin (g/L): baseline + ASUC_E4_ALB_GAIN x (1 - I(t)). Exploratory (E4)."""
    result: np.ndarray = np.asarray(albumin_baseline_g_l, dtype=float) + value(
        "ASUC_E4_ALB_GAIN"
    ) * (1.0 - np.asarray(inflammation, dtype=float))
    return result
