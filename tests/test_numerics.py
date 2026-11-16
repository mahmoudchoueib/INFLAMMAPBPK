"""Audit checks: per-pathway mass balance, dosing semantics, convergence, non-negativity."""

from dataclasses import replace

import numpy as np
import pandas as pd
import pytest

import inflammappbpk.systemic as systemic
from inflammappbpk.compartments.baseline import LinearPK
from inflammappbpk.measurement_design import measured_plasma_driver
from inflammappbpk.simulation.engine import Dose as BolusDose
from inflammappbpk.simulation.engine import simulate
from inflammappbpk.systemic import (
    Dose,
    PKParameters,
    default_schedule,
    model_parameters,
    registry,
    simulate_pk,
)
from inflammappbpk.tissue_exposure import TissueParameters
from inflammappbpk.tissue_exposure import simulate as simulate_tissue


@pytest.mark.parametrize("name", list(registry()))
def test_per_pathway_mass_balance(name):
    """Dose in = states + linear + saturable + SC loss, each pathway reported separately."""
    p = model_parameters(name)
    run = simulate_pk(p, default_schedule(name), np.linspace(0, 168, 85), TissueParameters())
    states = run.central_mg + run.peripheral_mg + run.depot_mg
    pathways = run.eliminated_linear_mg + run.eliminated_saturable_mg + run.sc_loss_mg
    np.testing.assert_allclose(states + pathways, run.administered_mg, rtol=0, atol=1e-7)
    np.testing.assert_allclose(
        run.eliminated_linear_mg, p.clearance * run.plasma_auc, rtol=0, atol=1e-12
    )
    if p.vmax == 0:
        assert run.eliminated_saturable_mg.abs().max() < 1e-7
    else:
        assert run.eliminated_saturable_mg.iloc[-1] > 1
    assert (run.eliminated_saturable_mg > -1e-7).all()
    # Local subsystem: input = free + bound + exit + internalised.
    local = run.free + run.bound + run.local_exit + run.internalised
    np.testing.assert_allclose(local, run.local_input, rtol=0, atol=1e-7)


@pytest.mark.parametrize("name", list(registry()))
def test_tolerance_convergence_and_stiff_solver_agreement(name):
    """Halving-style check: default tolerance sits on the converged plateau."""
    p, doses = model_parameters(name), default_schedule(name)
    times = np.linspace(0, 168, 43)
    columns = ["plasma", "plasma_auc", "free", "bound", "free_auc"]
    loose = simulate_pk(p, doses, times, TissueParameters(), rtol=1e-6, atol=1e-8)[columns]
    default = simulate_pk(p, doses, times, TissueParameters())[columns]
    tight = simulate_pk(p, doses, times, TissueParameters(), rtol=1e-12, atol=1e-12)[columns]
    error_loose = np.abs(loose - tight).to_numpy().max()
    error_default = np.abs(default - tight).to_numpy().max()
    # Interpolated samples are accurate to solver tolerance since the step cap
    # (issues A2-09); before it this error was about 1e-6 on AUC columns.
    scale = np.maximum(np.abs(tight.to_numpy()), 1.0)
    relative_default = (np.abs(default - tight).to_numpy() / scale).max()
    relative_loose = (np.abs(loose - tight).to_numpy() / scale).max()
    assert relative_default < 1e-9
    # With the step cap even the loose tolerance is close to converged; it must not
    # be worse than its own tolerance, and the default must be on the plateau.
    assert relative_loose < 1e-6
    assert error_default <= max(error_loose, 1e-9 * scale.max())
    for method in ["LSODA", "BDF"]:
        stiff = simulate_pk(
            p, doses, times, TissueParameters(), method=method, rtol=1e-9, atol=1e-11
        )
        np.testing.assert_allclose(stiff[columns], default, rtol=2e-5, atol=1e-6)


def test_sample_at_dose_time_is_unambiguous():
    p = PKParameters(0.2, 3, 1, 0, absorption=0.4, bioavailability=0.7)
    # IV: sample at infusion start is the predose trough; at infusion end it is the peak.
    iv = [Dose(0, 100, "iv", 0.1), Dose(7, 100, "iv", 0.1)]
    run = simulate_pk(p, iv, [0.0, 0.1, 7.0, 7.1]).set_index("day")
    assert run.loc[0.0, "plasma"] == 0
    assert run.loc[0.0, "administered_mg"] == 0
    assert 0 < run.loc[7.0, "plasma"] < run.loc[0.1, "plasma"] < run.loc[7.1, "plasma"]
    assert run.loc[7.0, "administered_mg"] == pytest.approx(100)
    # SC: depot is post-injection at the event time, plasma is still predose.
    sc = simulate_pk(p, [Dose(0, 50, "sc", 0), Dose(3, 50, "sc", 0)], [0.0, 3.0]).set_index("day")
    assert sc.loc[0.0, "depot_mg"] == 50 and sc.loc[0.0, "plasma"] == 0
    assert sc.loc[3.0, "administered_mg"] == 100
    assert sc.loc[3.0, "depot_mg"] > 50


def test_dose_inserted_mid_sampling_window_and_after_horizon():
    p = PKParameters(0.3, 3.2, 4.0, 0.5)
    times = np.array([1.0, 3.0, 5.0, 7.0])
    base = simulate_pk(p, [Dose(0, 375, "iv", 2 / 24)], times)
    salvage = simulate_pk(p, [Dose(0, 375, "iv", 2 / 24), Dose(4, 375, "iv", 2 / 24)], times)
    np.testing.assert_allclose(salvage.plasma[:2], base.plasma[:2], rtol=1e-9)
    assert (salvage.plasma[2:] > base.plasma[2:] * 1.5).all()
    assert salvage.administered_mg.tolist() == pytest.approx([375, 375, 750, 750])
    # A dose scheduled after the last sample has no effect and is not counted.
    later = simulate_pk(p, [Dose(0, 375, "iv", 2 / 24), Dose(9, 375, "iv", 2 / 24)], times)
    np.testing.assert_allclose(later.plasma, base.plasma, rtol=1e-12)
    assert later.administered_mg.iloc[-1] == pytest.approx(375)


def test_infusion_running_at_last_sample_is_partially_delivered():
    p = PKParameters(0.3, 3.2, 4.0, 0.5)
    run = simulate_pk(p, [Dose(0, 100, "iv", 1.0)], [0.25, 0.5])
    assert run.administered_mg.tolist() == pytest.approx([25, 50])


def test_short_infusion_approaches_bolus_limit():
    p = PKParameters(0.4, 3.0, 4.13, 0.5)
    matrix = np.array(
        [
            [
                -(p.clearance + p.intercompartmental_clearance) / p.central_volume,
                p.intercompartmental_clearance / p.peripheral_volume,
            ],
            [
                p.intercompartmental_clearance / p.central_volume,
                -p.intercompartmental_clearance / p.peripheral_volume,
            ],
        ]
    )
    from scipy.linalg import expm

    times = np.array([1.0, 3.0, 7.0])
    bolus = np.array([(expm(matrix * t) @ [375.0, 0.0])[0] / p.central_volume for t in times])
    run = simulate_pk(p, [Dose(0, 375, "iv", 1e-6)], times)
    np.testing.assert_allclose(run.plasma, bolus, rtol=1e-6)


def test_negative_state_raises_instead_of_clipping(monkeypatch):
    p = PKParameters(0.2, 3, 1, 0)
    monkeypatch.setattr(systemic, "NEGATIVE_STATE_TOLERANCE", -1.0)
    with pytest.raises(RuntimeError, match="Negative state"):
        simulate_pk(p, [Dose(0, 10)], [1.0])


def test_mass_balance_violation_raises():
    p = PKParameters(0.2, 3, 1, 0)
    with pytest.raises(RuntimeError, match="mass balance"):
        simulate_pk(p, [Dose(0, 10)], [1.0, 50.0], balance_rtol=1e-18)


def test_bolus_engine_rejects_negative_states():
    class Sink:
        names = ["a"]
        iv_index = 0
        sc_index = 0

        def initial(self):
            return np.zeros(1)

        def rhs(self, time, state):
            return np.array([-1.0])

    with pytest.raises(RuntimeError, match="Negative state"):
        simulate(Sink(), [0.0, 1.0, 2.0], [BolusDose(0, 0.5)])
    # A well-posed model passes the same check.
    ok = simulate(LinearPK(), np.linspace(0, 48, 5), [BolusDose(0, 100)])
    assert ok.amounts.min() > -1e-6


def test_bolus_engine_sample_at_dose_time_is_post_dose():
    run = simulate(LinearPK(), [0.0, 24.0, 48.0], [BolusDose(0, 100), BolusDose(24, 50)])
    central = run.state("central")
    assert central[0] == 100
    predose = 100 * np.exp(-LinearPK().clearance / LinearPK().vc * 24)
    assert central[1] == pytest.approx(predose + 50, rel=1e-6)


def test_measured_plasma_boundaries_and_no_extrapolation():
    tissue = TissueParameters()
    table = pd.DataFrame({"day": [0.0, 2.0, 5.0], "plasma": [10.0, 6.0, 3.0]})
    # Boundary samples are allowed and equal the measured values exactly.
    run = measured_plasma_driver(table, tissue, [0.0, 2.0, 5.0])
    assert run.plasma.tolist() == [10.0, 6.0, 3.0]
    assert run.free.iloc[0] == 0 and run.bound.iloc[0] == 0
    # Interior values are linear interpolation (documented assumption).
    assert measured_plasma_driver(table, tissue, [1.0]).plasma.item() == pytest.approx(8.0)
    for bad in ([-0.1, 1.0], [1.0, 5.0001]):
        with pytest.raises(ValueError, match="coverage"):
            measured_plasma_driver(table, tissue, bad)
    # Tolerance convergence of the driven tissue ODE.
    reference = measured_plasma_driver(table, tissue, np.linspace(0, 5, 21))
    assert reference.local_balance_error.abs().max() < 1e-9


def test_tissue_lab_matrix_solution_is_step_independent():
    p = TissueParameters()
    coarse = simulate_tissue(p, [7.0, 28.0, 56.0])
    fine = simulate_tissue(p, np.linspace(0.5, 56, 112))
    for day in [7.0, 28.0, 56.0]:
        a = coarse.loc[coarse.day == day, ["free", "bound", "free_auc"]].to_numpy()
        b = fine.loc[fine.day == day, ["free", "bound", "free_auc"]].to_numpy()
        np.testing.assert_allclose(a, b, rtol=1e-10, atol=1e-12)
    assert fine.balance_error.abs().max() < 1e-10
    assert fine[["free", "bound"]].to_numpy().min() >= 0


def test_registered_models_are_not_stiff_enough_to_need_an_implicit_default():
    """Fastest registered/tissue rate stays far below the explicit stability limit."""
    rates = []
    for name in registry():
        p = model_parameters(name)
        rates += [
            (p.clearance + p.intercompartmental_clearance + p.vmax / p.km) / p.central_volume,
            p.intercompartmental_clearance / p.peripheral_volume,
            p.absorption,
        ]
    t = replace(
        TissueParameters(),
        **{
            n: getattr(TissueParameters(), n) * 2
            for n in ["exit", "binding", "dissociation", "internalisation"]
        },
    )
    rates += [t.exit + t.binding, t.dissociation + t.internalisation]
    assert max(rates) < 5.0  # per day; DOP853 handles this without stability-limited steps


def test_whole_body_elimination_is_reported_per_pathway():
    from inflammappbpk.simulation.whole_body import ELIMINATION_PATHWAYS, WholeBody
    from inflammappbpk.tmdd.mechanism import Target

    model = WholeBody(
        clearance=0.01,
        ada_clearance=0.02,
        soluble={"colon": Target(baseline=0.2)},
        membrane={"colon": Target(baseline=0.4, complex_loss=0.3)},
    )
    doses = [BolusDose(0, 10), BolusDose(12, 20, "sc")]
    run = simulate(model, np.linspace(0, 72, 37), doses)
    pathways = model.eliminated_by_pathway(run.amounts)
    assert set(pathways) == set(ELIMINATION_PATHWAYS)
    total = sum(pathways.values())
    np.testing.assert_allclose(total, run.state("eliminated"), rtol=0, atol=1e-9)
    for name, values in pathways.items():
        assert values[-1] > 0, name
        assert np.all(np.diff(values) >= -1e-10), name
    administered = np.array([sum(d.amount for d in doses if d.time <= t) for t in run.time])
    np.testing.assert_allclose(model.drug_total(run.amounts) + total, administered, atol=5e-7)
    # ADA clearance is twice the linear clearance here, pathway by pathway.
    np.testing.assert_allclose(
        pathways["ada_clearance"], 2 * pathways["linear_clearance"], rtol=1e-6, atol=1e-10
    )
