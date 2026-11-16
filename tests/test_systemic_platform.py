"""Independent analytic, numerical, assay-design and surrogate acceptance checks."""

from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy.linalg import expm
from streamlit.testing.v1 import AppTest

from inflammappbpk.measurement_design import (
    ensemble,
    filter_candidates,
    measured_plasma_driver,
    rank_measurements,
)
from inflammappbpk.surrogate import load_surrogate, predict, simulator_endpoints
from inflammappbpk.systemic import (
    Dose,
    PKParameters,
    default_schedule,
    model_parameters,
    registry,
    simulate_pk,
)
from inflammappbpk.tissue_exposure import TissueParameters

ROOT = Path(__file__).resolve().parents[1]


def test_overlapping_infusions_match_analytic_superposition():
    p = PKParameters(0.2, 3, 1, 0)
    doses = [Dose(0, 100, "iv", 2), Dose(1, 80, "iv", 0.5), Dose(4, 20, "iv", 1)]
    times = np.unique(np.r_[np.linspace(0, 10, 201), 1.5])
    expected = np.zeros_like(times)
    k = p.clearance / p.central_volume
    for d in doses:
        age = np.maximum(times - d.day, 0)
        expected += (
            d.amount_mg
            / d.duration_day
            / p.clearance
            * (1 - np.exp(-k * np.minimum(age, d.duration_day)))
            * np.exp(-k * np.maximum(age - d.duration_day, 0))
        )
    run = simulate_pk(p, doses, times)
    np.testing.assert_allclose(run.plasma, expected, rtol=1e-7, atol=1e-8)
    assert run.systemic_balance_error_mg.abs().max() < 1e-8


def test_subcutaneous_absorption_matches_bateman_and_mass_loss():
    p = PKParameters(0.3, 5, 1, 0, absorption=0.4, bioavailability=0.7)
    times = np.linspace(0, 30, 121)
    doses = [Dose(0, 100, "sc", 0), Dose(14, 50, "sc", 0)]
    expected = np.zeros_like(times)
    k = p.clearance / p.central_volume
    for d in doses:
        age = np.maximum(times - d.day, 0)
        expected += (
            d.amount_mg
            * p.bioavailability
            * p.absorption
            / p.central_volume
            / (p.absorption - k)
            * (np.exp(-k * age) - np.exp(-p.absorption * age))
        )
    run = simulate_pk(p, doses, times)
    np.testing.assert_allclose(run.plasma, expected, rtol=1e-7, atol=1e-8)
    assert run.loc[run.day == 14, "administered_mg"].item() == 150
    assert run.sc_loss_mg.iloc[-1] > 44
    assert run.systemic_balance_error_mg.abs().max() < 1e-8


@pytest.mark.parametrize("name", list(registry()))
def test_four_models_solver_agreement_and_independent_balances(name):
    p, doses, tissue = model_parameters(name), default_schedule(name), TissueParameters()
    times = np.linspace(0, 168, 85)
    a = simulate_pk(p, doses, times, tissue)
    b = simulate_pk(p, doses, times, tissue, method="Radau", rtol=1e-9, atol=1e-11)
    np.testing.assert_allclose(
        a[["plasma", "free", "bound", "free_auc"]],
        b[["plasma", "free", "bound", "free_auc"]],
        rtol=1e-5,
        atol=1e-7,
    )
    assert a.systemic_balance_error_mg.abs().max() < 1e-6
    assert a.local_balance_error.abs().max() < 1e-6
    assert registry()[name]["parameter_source"].startswith("https://")
    assert "unvalidated" in registry()[name]["tissue_status"].lower()


def test_invalid_routes_times_and_zero_time():
    p = model_parameters("adalimumab")
    with pytest.raises(ValueError, match="Apparent SC"):
        simulate_pk(p, [Dose(0, 10)], [1])
    with pytest.raises(ValueError, match="strictly increasing"):
        simulate_pk(p, [], [0, 1, 1])
    with pytest.raises(ValueError, match="positive infusion"):
        simulate_pk(replace(p, sc_only_apparent=False), [Dose(0, 10, "iv", 0)], [1])
    assert simulate_pk(p, [Dose(0, 10, "sc", 0)], [0]).depot_mg.item() == 10


def test_measured_constant_plasma_against_matrix_exponential():
    p = TissueParameters()
    times = np.linspace(0, 20, 41)
    result = measured_plasma_driver(
        pd.DataFrame({"day": [0, 5, 20], "plasma": [10, 10, 10]}), p, times
    )
    matrix = np.array(
        [
            [-p.exit - p.binding, p.dissociation, p.influx * 10],
            [p.binding, -p.dissociation - p.internalisation, 0],
            [0, 0, 0],
        ]
    )
    expected = np.array([(expm(matrix * t) @ [0, 0, 1])[:2] for t in times])
    np.testing.assert_allclose(result[["free", "bound"]], expected, rtol=1e-7, atol=1e-9)
    assert result.local_balance_error.abs().max() < 1e-8
    with pytest.raises(ValueError, match="coverage"):
        measured_plasma_driver(pd.DataFrame({"day": [0, 1], "plasma": [10, 5]}), p, [0, 2])
    with pytest.raises(ValueError, match="start at zero"):
        measured_plasma_driver(pd.DataFrame({"day": [1, 2], "plasma": [10, 5]}), p)


@pytest.fixture(scope="module")
def candidates():
    return ensemble(
        model_parameters("vedolizumab"), default_schedule("vedolizumab"), np.linspace(0, 168, 337)
    )[0]


def test_assay_identifiability_with_realistic_systemic_input(candidates):
    equivalent = candidates[candidates.candidate.str.startswith("equivalent_")]
    groups = list(equivalent.groupby("candidate"))
    for _, g in groups:
        np.testing.assert_allclose(g.biopsy, groups[0][1].biopsy, rtol=1e-6, atol=1e-7)
    names = equivalent.candidate.unique().tolist()
    aucs = equivalent.groupby("candidate").free_auc.last()
    assert aucs.max() / aucs.min() > 2
    total, status = rank_measurements(equivalent, names, [7, 14, 28, 56, 100, 168], ["biopsy"])
    assert total.empty and "do not resolve" in status["status"]
    free, status = rank_measurements(
        equivalent,
        names,
        [7, 14, 28, 56, 100, 168],
        ["free"],
        budget=4,
        costs={"free": 2},
        minimum_gap=30,
    )
    assert not free.empty and free.cost.sum() <= 4
    assert len(free) <= 1 or np.diff(sorted(free.day)).min() >= 30


def test_candidate_filter_respects_observations_and_rejects_bad_assays(candidates):
    ref = candidates[candidates.candidate == "reference"]
    obs = pd.DataFrame(
        {
            "day": [14, 56],
            "channel": "biopsy",
            "value": np.interp([14, 56], ref.day, ref.biopsy),
            "sd": 0.1,
        }
    )
    audit = filter_candidates(candidates, obs)
    assert audit.set_index("candidate").loc["reference", "accepted"]
    obs["value"] = 1e6
    assert not filter_candidates(candidates, obs).accepted.any()
    obs["sd"] = 0
    with pytest.raises(ValueError, match="SD must be positive"):
        filter_candidates(candidates, obs)


def test_trained_surrogate_reference_and_out_of_domain():
    exponents, coefficients = load_surrogate()
    approximation = predict(np.zeros(6), exponents, coefficients)[0]
    exact = simulator_endpoints(np.zeros(6))
    np.testing.assert_allclose(approximation, exact, rtol=0.05)
    with pytest.raises(ValueError, match="within"):
        predict([1.01, 0, 0, 0, 0, 0], exponents, coefficients)


def test_platform_workspaces_and_four_biologics():
    app = AppTest.from_file(str(ROOT / "dashboard/app.py"), default_timeout=60).run()
    app.radio(key="page").set_value("Systemic-to-tissue platform").run()
    for name in registry():
        app.selectbox(key="platform_biologic").set_value(name).run()
        assert not app.exception, name
        assert len(app.get("plotly_chart")) == 2
    for section in ["Measurement design", "Evidence", "ML surrogate"]:
        app.segmented_control(key="platform_section").set_value(section).run(timeout=60)
        assert not app.exception, section
    app.button(key="ml_compare").click().run()
    assert not app.exception
    assert "exact" in app.dataframe[0].value
