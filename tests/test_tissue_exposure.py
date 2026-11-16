from dataclasses import replace

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from inflammappbpk.tissue_exposure import (
    TissueParameters,
    design_screen,
    equivalent_parameters,
    sensitivity_audit,
    simulate,
    system_matrix,
    transfer_coefficients,
)


def test_exact_family_and_exposure_ambiguity():
    p = TissueParameters()
    times = np.linspace(0, 56, 113)
    a = simulate(equivalent_parameters(p, 0.005), times)
    for q in np.linspace(0.005, 0.06, 13):
        candidate = equivalent_parameters(p, q)
        np.testing.assert_allclose(transfer_coefficients(candidate), transfer_coefficients(p))
        b = simulate(candidate, times)
        np.testing.assert_allclose(a.biopsy, b.biopsy, atol=1e-10)
        assert b.balance_error.abs().max() < 1e-9
        assert b[["free", "bound", "exit", "internalised"]].min().min() >= -1e-12
    assert a.free_auc.iloc[-1] / b.free_auc.iloc[-1] > 3


def test_matrix_solution_against_independent_integrator():
    p = TissueParameters()
    times = np.array([0, 0.01, 0.5, 2.3, 7, 28, 56])
    matrix = system_matrix(p, 26)
    reference = solve_ivp(
        lambda t, y: matrix @ y,
        (0, 56),
        [20, 0, 0, 0, 0, 0, 0, 0],
        t_eval=times,
        rtol=1e-10,
        atol=1e-12,
        method="DOP853",
    )
    actual = simulate(p, times)
    np.testing.assert_allclose(
        actual[
            ["plasma", "free", "bound", "input", "exit", "internalised", "free_auc", "bound_auc"]
        ],
        reference.y.T,
        rtol=1e-8,
        atol=1e-9,
    )


def test_equivalence_with_nonexponential_plasma_forcing():
    p = TissueParameters()
    times = np.linspace(0, 20, 81)
    outputs = []
    for q in [0.005, 0.06]:
        candidate = equivalent_parameters(p, q)

        def rhs(t, y):
            cp = 10 + 3 * np.sin(t) + 0.2 * t
            free, bound = y
            return [
                candidate.influx * cp
                - (candidate.exit + candidate.binding) * free
                + candidate.dissociation * bound,
                candidate.binding * free
                - (candidate.dissociation + candidate.internalisation) * bound,
            ]

        outputs.append(
            solve_ivp(rhs, (0, 20), [0, 0], t_eval=times, rtol=1e-10, atol=1e-12).y.sum(axis=0)
        )
    np.testing.assert_allclose(*outputs, atol=1e-7)


def test_assay_selectivity_breaks_total_equivalence():
    p = replace(TissueParameters(), bound_detection=0.5)
    a = simulate(equivalent_parameters(p, 0.005), [14])
    b = simulate(equivalent_parameters(p, 0.06), [14])
    assert abs(a.biopsy.iloc[0] - b.biopsy.iloc[0]) > 0.1


def test_free_readout_increases_local_rank_and_design_separation():
    p = TissueParameters()
    times = [0.5, 1, 3, 7, 14, 28, 56]
    assert sensitivity_audit(p, times)["rank"] == 4
    assert sensitivity_audit(p, times, 28)["rank"] == 5
    unknown = sensitivity_audit(p, times, 28, include_assay_nuisance=True)
    assert unknown["rank"] < unknown["parameters"]
    _, rank = design_screen()
    assert rank[rank.channel == "biopsy"].worst_case_separation.max() < 1e-9
    assert rank[rank.channel == "free"].worst_case_separation.max() > 1


@pytest.mark.parametrize("times", [[], [2, 1], [-1, 0], [0, 0], [0, np.nan]])
def test_invalid_times_rejected(times):
    with pytest.raises(ValueError):
        simulate(TissueParameters(), times)


def test_invalid_rates_and_assay_rejected():
    for p in [
        replace(TissueParameters(), recovery=0),
        replace(TissueParameters(), bound_detection=2),
        replace(TissueParameters(), binding=-1),
    ]:
        with pytest.raises(ValueError):
            simulate(p, [0, 1])
    with pytest.raises(ValueError):
        equivalent_parameters(TissueParameters(), 0.2)


def test_lab_interaction_and_static_chart_mode():
    from streamlit.testing.v1 import AppTest

    from inflammappbpk.paths import project_root

    app = AppTest.from_file(str(project_root() / "dashboard/app.py"), default_timeout=40).run()
    app.radio(key="page").set_value("Experimental validation").run()
    assert not app.exception
    app.slider(key="tissue_lab_bound_detection").set_value(0.5).run()
    assert not app.exception
    assert float(app.metric[1].value) > 0.1
    app.slider(key="tissue_lab_bound_detection").set_value(1.0).run()
    assert not app.exception
    assert float(app.metric[1].value) < 1e-8
    app.radio(key="chart_display").set_value("Static images").run()
    assert not app.exception
    assert len(app.get("image")) >= 3


def test_curated_benchmarks_keep_external_predictions_separate():
    import pandas as pd

    from inflammappbpk.paths import project_root

    frame = pd.read_csv(project_root() / "data/benchmarks/vedolizumab_japanese_aggregate_pk.csv")
    assert len(frame) == 22
    assert (frame.model_owner == "Parikh et al.; not InflammaPBPK").all()
    np.testing.assert_allclose(
        frame.published_model_prediction / frame.observed_mean,
        frame.published_prediction_over_observed,
        atol=0.011,
        rtol=0,
    )
