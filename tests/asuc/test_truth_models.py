"""Truth-model hierarchy: nesting, per-pathway mass balance, convergence (synthetic)."""

from dataclasses import replace

import numpy as np
import pytest

import inflammappbpk.asuc.truth_models as truth_models
from inflammappbpk.asuc.estimators import EstimatorConfig, estimate_windows, estimator_v1
from inflammappbpk.asuc.parameters import load_parameters, value
from inflammappbpk.asuc.pk import two_compartment_concentration
from inflammappbpk.asuc.truth_models import (
    MODEL_IDS,
    PATHWAYS,
    TruthParameters,
    restrict_to_model,
    simulate,
)
from inflammappbpk.parameters import load_registry

TIMES = np.array([0.0, 1.0, 2.0, 3.0, 5.0, 7.0])


def rich_parameters():
    """Every mechanism active, three different patients."""
    return TruthParameters(
        cl=np.array([0.3, 0.45, 0.7]),
        v1=np.array([2.8, 3.2, 4.0]),
        v2=2.5,
        q=np.array([0.2, 0.7, 1.5]),
        rc0=value("ASUC_BER_BMAX"),
        qt=np.array([0.05, 0.2, 0.6]),
        kp=0.3,
        rt0=np.array([0.46, 20.0, 150.0]),
        kss_t=0.49,
        kint_t=0.2,
        kdeg_t=1.0,
        cl_bleed=0.03,
        k_shed=np.array([0.1, 0.5, 2.0]),
        k_infl=0.4,
        f_tnf=np.array([0.2, 0.6, 0.9]),
        theta_cl=0.8,
        phi_tnf=0.5,
        fcrn_pmax=0.926,
        fcrn_km=140000.0,
        igg=np.array([30000.0, 60000.0, 80700.0]),
        cl_ple=np.array([0.02, 0.1, 0.3]),
    )


@pytest.mark.parametrize("model_id", MODEL_IDS)
def test_mass_balance_per_pathway_and_nonnegativity(model_id):
    p = restrict_to_model(rich_parameters(), model_id)
    doses = np.array([[375.0, 0.0], [375.0, 750.0], [750.0, 375.0]])
    r = simulate(p, [0.0, 4.0], doses, TIMES)
    states = sum(r.amounts.values())
    eliminated = sum(r.eliminated.values())
    np.testing.assert_allclose(states + eliminated, r.dose_in, rtol=0, atol=1e-5)
    np.testing.assert_allclose(r.dose_in[:, -1], doses.sum(axis=1), rtol=1e-9)
    assert set(r.eliminated) == set(PATHWAYS)
    for name, data in r.eliminated.items():
        assert (np.diff(data, axis=1) >= -1e-9).all(), name
    assert min(a.min() for a in r.amounts.values()) > -1e-9
    level = MODEL_IDS.index(model_id)
    assert (r.eliminated["serum_target"][:, -1] > 0).all() == (level >= 1)
    assert (r.eliminated["tissue_target"][:, -1] > 0).all() == (level >= 2)
    assert (r.eliminated["faecal_serum"][:, -1] > 0).all() == (level >= 3)
    assert (r.eliminated["faecal_tissue"][:, -1] > 0).all() == (level >= 3)
    assert np.allclose(r.inflammation, 1.0) == (level < 4)
    assert (r.eliminated["enteric_protein_loss"][:, -1] > 0).all() == (level >= 5)


def test_m0_matches_closed_form_and_oracle_equals_clearance():
    p = restrict_to_model(rich_parameters(), "M0")
    doses = np.array([[375.0, 750.0]])
    r = simulate(p, [0.0, 4.0], doses, TIMES)
    p_b, _ = p.broadcast()
    expected = two_compartment_concentration(
        p_b["cl"], p_b["v1"], p_b["v2"], p_b["q"], [0.0, 4.0], doses, value("ASUC_INFUSION"), TIMES
    )
    np.testing.assert_allclose(r.serum, expected, rtol=1e-7, atol=1e-9)
    oracle = r.oracle_clearance(1.0, 7.0)
    np.testing.assert_allclose(oracle["total"], p_b["cl"], rtol=1e-7)
    np.testing.assert_allclose(oracle["proteolysis"], p_b["cl"], rtol=1e-7)


def test_estimator_recovers_truth_model_clearance_when_structure_matches():
    """Acceptance test against the ODE truth model, not only the closed form."""
    config = EstimatorConfig()
    weight, female = np.array([60.0, 90.0]), np.array([True, False])
    p = TruthParameters(
        cl=np.array([0.4, 0.8]), v1=estimator_v1(weight, female), v2=config.v2, q=config.q
    )
    doses = np.column_stack([5 * weight, 10 * weight])
    r = simulate(p, [0.0, 4.0], doses, TIMES)
    columns = [r.index(t) for t in (1.0, 3.0, 5.0, 7.0)]
    estimates = estimate_windows(
        [1.0, 3.0, 5.0, 7.0], r.serum[:, columns], [0.0, 4.0], doses, weight, female, config
    )
    for name in ("day3", "day7", "early"):
        np.testing.assert_allclose(estimates[name], [0.4, 0.8], rtol=1e-2, err_msg=name)


def test_models_are_nested_exactly():
    base = restrict_to_model(rich_parameters(), "M0")
    doses = np.array([[375.0, 0.0]])
    reference = simulate(base, [0.0, 4.0], doses, TIMES).serum
    # Switching a mechanism on with zero strength reproduces the simpler model.
    for change in [
        dict(rt0=0.0, qt=0.0),
        dict(cl_bleed=0.0, k_shed=0.0),
        dict(k_infl=0.0),
        dict(fcrn_pmax=0.0, cl_ple=0.0),
    ]:
        same = simulate(replace(base, **change), [0.0, 4.0], doses, TIMES).serum
        np.testing.assert_allclose(same, reference, rtol=1e-10)
    full, restricted = rich_parameters(), restrict_to_model(rich_parameters(), MODEL_IDS[-1])
    for name in full.__dataclass_fields__:
        assert np.array_equal(getattr(full, name), getattr(restricted, name)), name
    below = restrict_to_model(full, "M4")
    assert np.all(below.fcrn_pmax == 0) and np.all(below.cl_ple == 0)
    assert below.k_infl == full.k_infl and np.array_equal(below.k_shed, full.k_shed)
    with pytest.raises(ValueError, match="Unknown model"):
        restrict_to_model(base, "M9")


def test_serum_target_of_berends_is_negligible_for_pharmacokinetics():
    """Berends 2019 p.549: the non-linear term is negligible; the model agrees."""
    m0 = restrict_to_model(rich_parameters(), "M0")
    m1 = restrict_to_model(rich_parameters(), "M1")
    doses = np.array([[375.0, 0.0]])
    a = simulate(m0, [0.0, 4.0], doses, TIMES)
    b = simulate(m1, [0.0, 4.0], doses, TIMES)
    np.testing.assert_allclose(b.serum[:, 1:], a.serum[:, 1:], rtol=1e-4)
    share = b.eliminated["serum_target"][:, -1] / b.dose_in[:, -1]
    assert share.max() < 1e-4


def test_free_tissue_drug_is_buffered_by_a_large_target_and_shed_only_when_free():
    p = replace(rich_parameters(), k_infl=0.0, f_tnf=0.0, theta_cl=0.0, phi_tnf=0.0)
    small = replace(p, rt0=0.46)
    large = replace(p, rt0=300.0)
    doses = np.array([[375.0, 0.0]])
    a = simulate(small, [0.0, 4.0], doses, TIMES)
    b = simulate(large, [0.0, 4.0], doses, TIMES)
    assert (b.tissue_free[:, 1] < a.tissue_free[:, 1]).all()
    assert (b.eliminated["faecal_tissue"][:, 1] < a.eliminated["faecal_tissue"][:, 1]).all()
    assert (b.tissue_target_free_ratio[:, 1] < 1).all()


def test_inflammation_falls_only_in_proportion_to_the_tnf_driven_fraction():
    p = replace(rich_parameters(), f_tnf=np.array([0.0, 0.5, 1.0]), rt0=20.0, qt=0.3, k_shed=0.3)
    r = simulate(p, [0.0, 4.0], np.array([[750.0, 0.0]]), TIMES)
    final = r.inflammation[:, -1]
    assert final[0] == pytest.approx(1.0, abs=1e-9)
    assert final[2] < final[1] < final[0]
    assert (final >= 0).all()


def test_tolerance_convergence_and_stiff_solver_agreement():
    p = rich_parameters()
    doses = np.array([[375.0, 750.0]])
    default = simulate(p, [0.0, 4.0], doses, TIMES)
    tight = simulate(p, [0.0, 4.0], doses, TIMES, rtol=1e-11, atol=1e-13)
    stiff = simulate(p, [0.0, 4.0], doses, TIMES, method="LSODA", rtol=1e-9, atol=1e-12)
    for other, tolerance in [(tight, 1e-6), (stiff, 1e-5)]:
        np.testing.assert_allclose(default.serum[:, 1:], other.serum[:, 1:], rtol=tolerance)
        np.testing.assert_allclose(
            default.eliminated["faecal_tissue"][:, 1:],
            other.eliminated["faecal_tissue"][:, 1:],
            rtol=10 * tolerance,
        )


def test_invalid_inputs_and_balance_violation_raise(monkeypatch):
    p = rich_parameters()
    with pytest.raises(ValueError, match="strictly increasing"):
        simulate(p, [0.0], np.array([[375.0]]), [1.0, 1.0])
    with pytest.raises(ValueError, match="nonnegative"):
        simulate(replace(p, cl=-0.1), [0.0], np.array([[375.0]]), TIMES)
    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        simulate(replace(p, f_tnf=1.2), [0.0], np.array([[375.0]]), TIMES)
    with pytest.raises(KeyError):
        simulate(p, [0.0], np.array([[375.0]]), TIMES).index(4.0)
    monkeypatch.setattr(truth_models, "MASS_BALANCE_RTOL", -1.0)
    with pytest.raises(RuntimeError, match="mass balance"):
        simulate(p, [0.0], np.array([[375.0]]), TIMES)


def test_every_asuc_parameter_is_sourced_classified_and_mirrored_in_the_registry():
    table = load_parameters()
    assert len(table) >= 60
    for item in table.values():
        assert item.unit and item.source and item.evidence_class
    registry = load_registry().set_index("parameter_id")
    for pid, item in table.items():
        assert float(registry.loc[pid, "value"]) == pytest.approx(item.value, rel=1e-12), pid
        assert registry.loc[pid, "evidence_class"] == item.evidence_class


def test_m5_reduces_to_m4_exactly_when_fcrn_and_protein_loss_are_off():
    doses = np.array([[375.0, 0.0], [375.0, 750.0], [750.0, 375.0]])
    m4 = simulate(restrict_to_model(rich_parameters(), "M4"), [0.0, 4.0], doses, TIMES)
    off = replace(rich_parameters(), fcrn_pmax=0.0, cl_ple=0.0)
    m5 = simulate(restrict_to_model(off, "M5"), [0.0, 4.0], doses, TIMES)
    assert np.array_equal(m4.serum, m5.serum)
    for name in PATHWAYS:
        assert np.array_equal(m4.eliminated[name], m5.eliminated[name]), name


def test_m5_fcrn_saturation_raises_proteolysis_with_dose_but_only_slightly():
    """Infliximab adds ~2% to the FcRn load of ~81 uM endogenous IgG (protocol M5 addendum)."""
    # Inflammation and the tissue target are switched off so that only FcRn depends on dose.
    rich = replace(rich_parameters(), cl_ple=0.0, igg=80700.0, k_infl=0.0, rt0=0.0)
    p = restrict_to_model(rich, "M5")
    low = simulate(p, [0.0], np.array([[375.0]]), TIMES).oracle_clearance(0.0, 7.0)
    high = simulate(p, [0.0], np.array([[750.0]]), TIMES).oracle_clearance(0.0, 7.0)
    ratio = high["proteolysis"] / low["proteolysis"]
    assert (ratio > 1.0).all() and (ratio < 1.02).all()
    # Less endogenous IgG means more FcRn protection and lower proteolytic clearance.
    lean = simulate(replace(p, igg=30000.0), [0.0], np.array([[375.0]]), TIMES)
    assert (lean.oracle_clearance(0.0, 7.0)["proteolysis"] < low["proteolysis"]).all()


def test_m5_protein_loss_is_its_own_pathway_and_reaches_the_lumen():
    p = restrict_to_model(replace(rich_parameters(), k_infl=0.0), "M5")
    r = simulate(p, [0.0], np.array([[375.0]]), TIMES)
    oracle = r.oracle_clearance(0.0, 7.0)
    np.testing.assert_allclose(oracle["enteric_protein_loss"], [0.02, 0.1, 0.3], rtol=1e-6)
    shed = r.faecal_shed(3.0)
    expected = sum(
        r.eliminated[k][:, r.index(3.0)] - r.eliminated[k][:, r.index(2.0)]
        for k in ("faecal_serum", "faecal_tissue", "enteric_protein_loss")
    )
    np.testing.assert_allclose(shed, expected, rtol=1e-12)
