"""Supervised polynomial surrogate of synthetic coupled-model endpoints.

This approximates a specific simulator and schedule, never patient outcomes.
"""

from __future__ import annotations

import hashlib
import itertools
import json
from collections.abc import Sequence
from dataclasses import replace

import numpy as np

from inflammappbpk.paths import project_root
from inflammappbpk.systemic import PKParameters, default_schedule, registry, simulate_pk
from inflammappbpk.tissue_exposure import TissueParameters

FEATURES = ("clearance", "central_volume", "influx", "exit", "binding", "internalisation")
OUTPUTS = ("plasma_auc", "free_auc", "bound_auc", "plasma")


#: Fixed probe points (log2 multipliers) used to fingerprint simulator behaviour.
_PROBES = (
    (0.0, 0.0, 0.0, 0.0, 0.0, 0.0),
    (1.0, -1.0, 0.5, -0.5, 1.0, -1.0),
    (-1.0, 1.0, -0.5, 0.5, -1.0, 1.0),
)


def simulator_fingerprint() -> str:
    """Behavioural fingerprint of the simulator the surrogate approximates.

    SHA-256 over the systemic model registry content and the simulator endpoints at
    three fixed probe points, rounded to nine significant digits. It changes when the
    numerics, parameters or schedule change, but not for comments, type hints or
    line endings (the previous source-byte hash was invalidated by any edit).
    """
    probes = [[f"{value:.8e}" for value in simulator_endpoints(point)] for point in _PROBES]
    payload = json.dumps({"registry": registry(), "probes": probes}, sort_keys=True)
    return hashlib.sha256(payload.encode()).hexdigest()


def reference_parameters() -> PKParameters:
    """Frozen development-fit vedolizumab parameters (results/platform)."""
    path = project_root() / "results/platform/vedolizumab_frozen_fit.json"
    return PKParameters(**json.loads(path.read_text())["parameters"])


def simulator_endpoints(log2_multipliers: Sequence[float] | np.ndarray) -> np.ndarray:
    """Exact day-168 endpoints for six log2 multipliers of FEATURES.

    Returns OUTPUTS: plasma AUC (ug*day/mL), free and bound tissue AUC
    (tissue-equivalent ug*day/mL) and plasma concentration (ug/mL).
    """
    x = np.asarray(log2_multipliers, dtype=float)
    if x.shape != (6,) or not np.isfinite(x).all():
        raise ValueError("Expected six finite log2 multipliers")
    factors = np.exp2(x)
    p, tissue = reference_parameters(), TissueParameters()
    p = replace(p, clearance=p.clearance * factors[0], central_volume=p.central_volume * factors[1])
    tissue = replace(
        tissue,
        **{
            name: getattr(tissue, name) * factors[i] for i, name in enumerate(FEATURES[2:], start=2)
        },
    )
    endpoints: np.ndarray = (
        simulate_pk(p, default_schedule("vedolizumab", 168), [168.0], tissue)[list(OUTPUTS)]
        .iloc[0]
        .to_numpy()
    )
    return endpoints


def powers(degree: int) -> np.ndarray:
    """Exponent tuples of all six-variable monomials up to total ``degree``."""
    return np.array(
        [p for p in itertools.product(range(degree + 1), repeat=6) if sum(p) <= degree], dtype=int
    )


def features(x: Sequence[float] | np.ndarray, exponents: np.ndarray) -> np.ndarray:
    """Monomial design matrix for log2-multiplier rows ``x``."""
    x = np.atleast_2d(np.asarray(x, dtype=float))
    design: np.ndarray = np.prod(x[:, None, :] ** exponents[None, :, :], axis=2)
    return design


def train(x: np.ndarray, y: np.ndarray, degree: int) -> tuple[np.ndarray, np.ndarray]:
    """Least-squares polynomial fit of log endpoints; returns (exponents, coefficients)."""
    exponents = powers(degree)
    design = features(x, exponents)
    # Tiny ridge term stabilises numerical fitting without prescribing outputs.
    penalty = np.eye(design.shape[1]) * 1e-8
    coefficients = np.linalg.solve(design.T @ design + penalty, design.T @ np.log(y))
    return exponents, coefficients


def predict(
    x: Sequence[float] | np.ndarray, exponents: np.ndarray, coefficients: np.ndarray
) -> np.ndarray:
    """Surrogate endpoints (units as OUTPUTS) for log2 multipliers within [-1, 1]."""
    array = np.atleast_2d(np.asarray(x, dtype=float))
    if array.shape[1] != 6 or not np.isfinite(array).all() or np.any(abs(array) > 1 + 1e-12):
        raise ValueError("Surrogate only accepts six log2 multipliers within [-1, 1]")
    prediction: np.ndarray = np.exp(features(array, exponents) @ coefficients)
    return prediction


def load_surrogate() -> tuple[np.ndarray, np.ndarray]:
    """Load the trained surrogate after checking its audit and fingerprints."""
    path = project_root() / "results/platform/surrogate.npz"
    audit = json.loads(path.with_name("surrogate_audit.json").read_text())
    fit = path.with_name("vedolizumab_frozen_fit.json")
    if (
        not audit["passed"]
        or hashlib.sha256(path.read_bytes()).hexdigest() != audit["model_sha256"]
        or hashlib.sha256(fit.read_bytes()).hexdigest() != audit["reference_fit_sha256"]
        or simulator_fingerprint() != audit.get("simulator_sha256")
    ):
        raise ValueError("Surrogate audit or reference fingerprint is stale; rebuild before use")
    with np.load(path, allow_pickle=False) as data:
        return data["exponents"], data["coefficients"]
