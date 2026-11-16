"""Train, select on validation, then audit an untouched synthetic test split."""

import hashlib
import itertools
import json
from pathlib import Path
from time import perf_counter

import numpy as np
import pandas as pd
from scipy.stats import qmc

from inflammappbpk.provenance import write_metadata
from inflammappbpk.surrogate import (
    FEATURES,
    OUTPUTS,
    predict,
    simulator_endpoints,
    simulator_fingerprint,
    train,
)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/platform"
# Model-selection gate applied to the validation split only. These are chosen
# (assumed) to sit inside the pre-specified test limits in
# configs/platform_acceptance.json (p95 <= 0.05, max <= 0.15) so that a model which
# passes selection has margin on the untouched test split. They are not in the
# acceptance plan itself; see docs/audit/issues.md (A2-07).
VALIDATION_P95_GATE = 0.04
VALIDATION_MAX_GATE = 0.12


def generate(seed, power):
    x = 2 * qmc.Sobol(d=6, scramble=True, seed=seed).random_base2(power) - 1
    ys = []
    for i, row in enumerate(x):
        ys.append(simulator_endpoints(row))
        if (i + 1) % 256 == 0:
            print(f"Seed {seed}: {i + 1}/{len(x)} simulator labels", flush=True)
    return x, np.array(ys)


def metrics(y, prediction):
    relative = abs(prediction / y - 1)
    return {
        "p95_relative_error": float(np.quantile(relative, 0.95)),
        "max_relative_error": float(relative.max()),
        "median_relative_error": float(np.median(relative)),
        "per_output_p95": dict(zip(OUTPUTS, np.quantile(relative, 0.95, axis=0).tolist())),
    }


def main():
    plan = json.loads((ROOT / "configs/platform_acceptance.json").read_text())["surrogate"]
    x_train, y_train = generate(plan["training_seed"], 10)
    x_validation, y_validation = generate(plan["validation_seed"], 8)
    selection = []
    chosen = None
    for degree in [2, 3, 4, 5]:
        exponents, coefficients = train(x_train, y_train, degree)
        score = metrics(y_validation, predict(x_validation, exponents, coefficients))
        selection.append({"degree": degree, **score})
        if (
            score["p95_relative_error"] <= VALIDATION_P95_GATE
            and score["max_relative_error"] <= VALIDATION_MAX_GATE
        ):
            chosen = (degree, exponents, coefficients)
            break
    if chosen is None:
        raise RuntimeError("No candidate surrogate met the validation gate; no test was consumed")
    degree, exponents, coefficients = chosen
    # Freeze the selected model before generating the test labels.
    np.savez_compressed(OUT / "surrogate.npz", exponents=exponents, coefficients=coefficients)
    x_test, y_test = generate(plan["test_seed"], 8)
    prediction = predict(x_test, exponents, coefficients)
    score = metrics(y_test, prediction)
    # Include training-free corner checks as a separate stress test.
    corners = np.array(list(itertools.product([-1.0, 1.0], repeat=6)))
    y_corners = np.array([simulator_endpoints(row) for row in corners])
    corner_score = metrics(y_corners, predict(corners, exponents, coefficients))
    exact_seconds, surrogate_seconds = [], []
    for _ in range(3):
        start = perf_counter()
        for row in x_test[:32]:
            simulator_endpoints(row)
        exact_seconds.append(perf_counter() - start)
        start = perf_counter()
        for _repeat in range(100):
            predict(x_test[:32], exponents, coefficients)
        surrogate_seconds.append((perf_counter() - start) / 100)
    speedup = float(np.median(exact_seconds) / np.median(surrogate_seconds))
    passed = (
        score["p95_relative_error"] <= plan["test_p95_relative_error_max"]
        and score["max_relative_error"] <= plan["test_max_relative_error_max"]
        and speedup >= plan["batch_speedup_min"]
    )
    all_data = []
    for split, x, y in [
        ("train", x_train, y_train),
        ("validation", x_validation, y_validation),
        ("test", x_test, y_test),
        ("corner_stress", corners, y_corners),
    ]:
        frame = pd.DataFrame(x, columns=["log2_" + name for name in FEATURES])
        for i, name in enumerate(OUTPUTS):
            frame[name] = y[:, i]
        frame["split"] = split
        all_data.append(frame)
    pd.concat(all_data).to_csv(OUT / "surrogate_dataset.csv", index=False)
    test_output = pd.DataFrame(
        {
            f"{name}_{kind}": arr[:, i]
            for i, name in enumerate(OUTPUTS)
            for kind, arr in [("exact", y_test), ("surrogate", prediction)]
        }
    )
    test_output.to_csv(OUT / "surrogate_test_predictions.csv", index=False)
    report = {
        "passed": passed,
        "model": "Supervised log-endpoint polynomial regression",
        "degree": degree,
        "features": FEATURES,
        "outputs": OUTPUTS,
        "train_count": len(x_train),
        "validation_count": len(x_validation),
        "test_count": len(x_test),
        "test": score,
        "corner_stress": corner_score,
        "validation_selection": selection,
        "batch_speedup": speedup,
        "exact_32_endpoint_seconds": float(np.median(exact_seconds)),
        "surrogate_32_endpoint_seconds": float(np.median(surrogate_seconds)),
        "benchmark_note": "Exact solver requests only endpoint; no dense trajectory overhead",
        "scope": plan["scope"],
        "domain": "Each multiplier in [0.5, 2]; fixed 168-day schedule",
        "clinical_evidence": "None; synthetic simulator approximation only",
        "model_sha256": hashlib.sha256((OUT / "surrogate.npz").read_bytes()).hexdigest(),
        "simulator_sha256": simulator_fingerprint(),
        "reference_fit_sha256": hashlib.sha256(
            (OUT / "vedolizumab_frozen_fit.json").read_bytes()
        ).hexdigest(),
        "seeds": {
            "training": plan["training_seed"],
            "validation": plan["validation_seed"],
            "test": plan["test_seed"],
        },
        "validation_gate": {"p95": VALIDATION_P95_GATE, "max": VALIDATION_MAX_GATE},
    }
    (OUT / "surrogate_audit.json").write_text(json.dumps(report, indent=2))
    write_metadata(
        OUT / "surrogate_audit.json",
        config=ROOT / "configs/platform_acceptance.json",
        seed=report["seeds"],
    )
    print(json.dumps(report, indent=2))
    if not passed:
        raise RuntimeError("Surrogate test acceptance failed; retained failure report")


if __name__ == "__main__":
    main()
