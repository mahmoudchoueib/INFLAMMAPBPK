"""Supervised polynomial surrogate of synthetic coupled-model endpoints.

This approximates a specific simulator and schedule, never patient outcomes.
"""

import hashlib
import itertools
import json
from dataclasses import replace

import numpy as np

from inflammappbpk.paths import project_root
from inflammappbpk.systemic import PKParameters, default_schedule, simulate_pk
from inflammappbpk.tissue_exposure import TissueParameters

FEATURES = ("clearance", "central_volume", "influx", "exit", "binding", "internalisation")
OUTPUTS = ("plasma_auc", "free_auc", "bound_auc", "plasma")


def simulator_fingerprint():
    root = project_root()
    paths = [
        "src/inflammappbpk/systemic.py",
        "src/inflammappbpk/tissue_exposure.py",
        "data/metadata/systemic_models.json",
    ]
    return hashlib.sha256(b"".join((root / p).read_bytes() for p in paths)).hexdigest()


def reference_parameters():
    path = project_root() / "results/platform/vedolizumab_frozen_fit.json"
    return PKParameters(**json.loads(path.read_text())["parameters"])


def simulator_endpoints(log2_multipliers):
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
    return (
        simulate_pk(p, default_schedule("vedolizumab", 168), [168.0], tissue)[list(OUTPUTS)]
        .iloc[0]
        .to_numpy()
    )


def powers(degree):
    return np.array(
        [p for p in itertools.product(range(degree + 1), repeat=6) if sum(p) <= degree], dtype=int
    )


def features(x, exponents):
    x = np.atleast_2d(np.asarray(x, dtype=float))
    return np.prod(x[:, None, :] ** exponents[None, :, :], axis=2)


def train(x, y, degree):
    exponents = powers(degree)
    design = features(x, exponents)
    # Tiny ridge term stabilises numerical fitting without prescribing outputs.
    penalty = np.eye(design.shape[1]) * 1e-8
    coefficients = np.linalg.solve(design.T @ design + penalty, design.T @ np.log(y))
    return exponents, coefficients


def predict(x, exponents, coefficients):
    array = np.atleast_2d(np.asarray(x, dtype=float))
    if array.shape[1] != 6 or not np.isfinite(array).all() or np.any(abs(array) > 1 + 1e-12):
        raise ValueError("Surrogate only accepts six log2 multipliers within [-1, 1]")
    return np.exp(features(array, exponents) @ coefficients)


def load_surrogate():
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
