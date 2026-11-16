"""PREDICT-UC estimator, pre-dose formula and closed-form kinetics (synthetic checks)."""

import numpy as np
import pytest
from scipy.linalg import expm

from inflammappbpk.asuc.estimators import (
    WINDOWS,
    EstimatorConfig,
    estimate_clearance,
    estimate_windows,
    estimator_v1,
    oracle_clearance,
    predose_clearance,
    q_readings,
)
from inflammappbpk.asuc.pk import two_compartment_concentration


def test_fixed_volume_formula_as_printed():
    # V1 = 3.29 x (weight/77)^0.538 x 0.863^female (Li Wai Suen 2026, p.121).
    assert estimator_v1(77.0, False) == pytest.approx(3.29)
    assert estimator_v1(77.0, True) == pytest.approx(3.29 * 0.863)
    assert estimator_v1(100.0, False) == pytest.approx(3.29 * (100 / 77) ** 0.538)
    config = EstimatorConfig()
    assert (config.v2, config.q) == (4.13, 0.1668)


def test_three_readings_of_q():
    readings = q_readings()
    assert readings["0.1668 L/day"] == 0.1668
    assert readings["0.1668 L/h"] == pytest.approx(4.0032)
    assert readings["Fasanmade 7.14 L/day"] == 7.14


def test_closed_form_matches_matrix_exponential_with_infusions():
    cl, v1, v2, q, duration = 0.45, 3.1, 2.6, 0.7, 2 / 24
    matrix = np.array([[-(cl + q) / v1, q / v2], [q / v1, -q / v2]])
    doses = [(0.0, 375.0), (4.0, 750.0)]
    times = np.array([0.0, 0.04, duration, 1.0, 3.0, 4.0, 4.05, 5.0, 7.0])
    expected = []
    for t in times:
        amount = np.zeros(2)
        for start, dose in doses:
            if t <= start:
                continue
            delivered = min(t - start, duration)
            # Integrate the infusion numerically on a fine grid of exact propagations.
            grid = np.linspace(0.0, delivered, 801)
            values = np.array(
                [expm(matrix * (t - start - s)) @ [dose / duration, 0.0] for s in grid]
            )
            amount += np.trapezoid(values, grid, axis=0)
        expected.append(amount[0] / v1)
    actual = two_compartment_concentration(
        cl, v1, v2, q, np.array([0.0, 4.0]), np.array([375.0, 750.0]), duration, times
    )[0]
    np.testing.assert_allclose(actual, expected, rtol=2e-6, atol=1e-9)
    assert actual[0] == 0 and actual[5] < actual[4]  # sample at dose start is pre-dose


def test_closed_form_limits():
    t = np.array([0.5, 2.0, 10.0])
    one = two_compartment_concentration(0.4, 3.0, 4.0, 0.0, [0.0], [300.0], 1e-6, t)[0]
    np.testing.assert_allclose(one, 100.0 * np.exp(-0.4 / 3.0 * t), rtol=1e-5)
    no_loss = two_compartment_concentration(0.0, 3.0, 4.0, 0.5, [0.0], [300.0], 1e-6, [1e4])
    assert no_loss[0, 0] == pytest.approx(300.0 / 7.0, rel=1e-6)
    with pytest.raises(ValueError, match="Infusion duration"):
        two_compartment_concentration(0.4, 3.0, 4.0, 0.5, [0.0], [300.0], 0.0, t)


@pytest.mark.parametrize("reading", list(q_readings()))
@pytest.mark.parametrize("true_cl", [0.2, 0.62, 1.4])
def test_estimator_recovers_clearance_when_structure_matches(reading, true_cl):
    """Acceptance test: same linear structure and parameters -> within 1%.

    The LLOQ is set to zero so that late, very low levels at high clearance are not
    replaced by the half-LLOQ rule, which is tested separately.
    """
    config = EstimatorConfig(lloq=0.0).with_q(q_readings()[reading])
    weight = np.array([55.0, 75.0, 110.0])
    female = np.array([True, False, False])
    v1 = estimator_v1(weight, female, config)
    dose_times = np.array([0.0, 4.0, 14.0, 42.0])
    doses = np.column_stack([5 * weight, 10 * weight, 5 * weight, 5 * weight])
    times = np.array([1.0, 3.0, 5.0, 7.0, 14.0, 30.0, 42.0, 90.0])
    truth = two_compartment_concentration(
        true_cl, v1, config.v2, config.q, dose_times, doses, config.infusion_day, times
    )
    estimates = estimate_windows(times, truth, dose_times, doses, weight, female, config)
    assert set(estimates) == set(WINDOWS)
    for name, values in estimates.items():
        np.testing.assert_allclose(values, true_cl, rtol=1e-2, err_msg=name)
        np.testing.assert_allclose(values, true_cl, rtol=1e-5, err_msg=name)


def test_preliminary_scenario_from_the_study_brief():
    """Regression: constant true CL 0.40 L/day, true Q 0.5 L/day, 75 kg male, 5 mg/kg bolus."""
    weight = 75.0
    v1 = float(estimator_v1(weight, False))
    times = np.array([1.0, 3.0, 5.0, 7.0])
    bolus = 1e-6
    levels = two_compartment_concentration(0.40, v1, 4.13, 0.5, [0.0], [5 * weight], bolus, times)
    assert levels[0, 0] == pytest.approx(88.5, abs=0.5)
    assert levels[0, 1] == pytest.approx(55.3, abs=0.5)
    config = EstimatorConfig(infusion_day=bolus)
    estimates = estimate_windows(
        times, levels, [0.0], np.array([5 * weight]), weight, False, config
    )
    assert estimates["day3"][0] == pytest.approx(0.65, abs=0.01)
    assert estimates["day7"][0] == pytest.approx(0.53, abs=0.01)
    # Fasanmade's rapid distribution would put day-1 levels far below those observed.
    fast = two_compartment_concentration(0.40, v1, 4.13, 7.14, [0.0], [5 * weight], bolus, [1.0])
    assert fast[0, 0] == pytest.approx(47.7, abs=0.5)


def test_undetectable_and_missing_samples():
    config = EstimatorConfig()
    weight, dose = 75.0, 375.0
    v1 = float(estimator_v1(weight, False))
    times = np.array([42.0, 90.0])
    truth = two_compartment_concentration(
        2.5, v1, config.v2, config.q, [0.0], [dose], config.infusion_day, times
    )[0]
    assert truth[1] < config.lloq
    reported = np.where(truth < config.lloq, 0.0, truth)
    half = np.where(truth < config.lloq, 0.5 * config.lloq, truth)
    a = estimate_clearance(times, reported, [0.0], np.array([dose]), weight, False, config)
    b = estimate_clearance(times, half, [0.0], np.array([dose]), weight, False, config)
    assert a[0] == pytest.approx(b[0], rel=1e-9)
    missing = estimate_clearance(
        times,
        np.array([[np.nan, np.nan], [truth[0], np.nan]]),
        [0.0],
        np.array([dose]),
        weight,
        False,
    )
    assert np.isnan(missing[0]) and missing[1] == pytest.approx(2.5, rel=1e-4)


def test_omitting_a_salvage_dose_lowers_the_estimate():
    config = EstimatorConfig()
    weight = 75.0
    v1 = float(estimator_v1(weight, False))
    times = np.array([5.0, 7.0])
    doses = np.array([375.0, 750.0])
    levels = two_compartment_concentration(
        0.6, v1, config.v2, config.q, [0.0, 4.0], doses, config.infusion_day, times
    )
    correct = estimate_clearance(times, levels, [0.0, 4.0], doses, weight, False, config)
    omitted = estimate_clearance(times, levels, [0.0], doses[:1], weight, False, config)
    assert correct[0] == pytest.approx(0.6, rel=1e-5)
    assert omitted[0] < 0.5 * correct[0]


def test_predose_formula_as_printed():
    # CL = 0.407 x (ALB/4.1)^-1.54 x 1.471^ATI x 0.764^SEX, albumin in g/dL.
    assert predose_clearance(41.0, False) == pytest.approx(0.407)
    assert predose_clearance(41.0, True) == pytest.approx(0.407 * 0.764)
    assert predose_clearance(41.0, False, True) == pytest.approx(0.407 * 1.471)
    assert predose_clearance(27.1, False) == pytest.approx(0.407 * (2.71 / 4.1) ** -1.54)
    # The 0.627 L/day cut-off corresponds to albumin 31.0 g/L in men and 26.0 g/L in women.
    assert predose_clearance(30.97, False) == pytest.approx(0.627, abs=0.001)
    assert predose_clearance(26.0, True) == pytest.approx(0.627, abs=0.002)
    with pytest.raises(ValueError, match="Albumin"):
        predose_clearance(0.0, False)


def test_oracle_clearance_per_pathway():
    start = {"a": np.array([1.0]), "b": np.array([0.0])}
    end = {"a": np.array([4.0]), "b": np.array([1.0])}
    result = oracle_clearance(start, end, np.array([10.0]), np.array([20.0]))
    assert result["a"][0] == pytest.approx(0.3) and result["b"][0] == pytest.approx(0.1)
    assert result["total"][0] == pytest.approx(0.4)
    with pytest.raises(ValueError, match="AUC"):
        oracle_clearance(start, end, np.array([10.0]), np.array([10.0]))
