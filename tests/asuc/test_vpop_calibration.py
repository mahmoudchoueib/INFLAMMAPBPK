"""Virtual populations, observation operators, calibration and experiment helpers (synthetic)."""

import json

import numpy as np
import pandas as pd
import pytest

import inflammappbpk.asuc.experiments.e1_estimator_artefact as e1
from inflammappbpk.asuc import calibration
from inflammappbpk.asuc.experiments import common
from inflammappbpk.asuc.experiments.e3_cutoff_portability import cohen_kappa
from inflammappbpk.asuc.experiments.e4_failure_signatures import (
    auroc,
    cross_validated_auroc,
    fit_logistic,
)
from inflammappbpk.asuc.observations import faecal_supernatant, observe_serum
from inflammappbpk.asuc.parameters import bounds, value
from inflammappbpk.asuc.vpop import (
    HYPERPARAMETERS,
    SALVAGE_FRACTION,
    assign_salvage,
    default_hyperparameters,
    hyperparameter_names,
    sample_covariates,
    sample_prior,
    simulate_trial,
)
from inflammappbpk.measurement_design import rank_measurements


def test_covariates_follow_the_published_cohort_summaries():
    c = sample_covariates(40_000, np.random.default_rng(1))
    assert c.weight.mean() == pytest.approx(74.6, abs=1.5)  # truncation at 40 kg shifts it slightly
    assert (~c.female).mean() == pytest.approx(0.54, abs=0.01)
    assert c.albumin.mean() == pytest.approx(27.1, abs=0.2)
    q1, median, q3 = np.percentile(c.crp, [25, 50, 75])
    assert median == pytest.approx(20.6, rel=0.05)
    assert q3 / q1 == pytest.approx(44.0 / 5.7, rel=0.08)
    assert c.weight.min() >= 40 and c.albumin.min() >= 12


def test_prior_respects_recorded_ranges_and_model_nesting():
    rng = np.random.default_rng(2)
    assert hyperparameter_names("M0") == ["cl_median", "v1_scale", "v2", "q"]
    assert set(hyperparameter_names("M5")) == set(HYPERPARAMETERS)
    assert set(hyperparameter_names("M4")) == set(HYPERPARAMETERS) - {
        "fcrn_km",
        "fcrn_pmax",
        "alb_synth",
    }
    prior = sample_prior("M3", 500, rng)
    for name in hyperparameter_names("M3"):
        low, high = bounds(HYPERPARAMETERS[name][0])
        assert prior[name].min() >= low and prior[name].max() <= high
    # Parameters of mechanisms above the model stay at their central value.
    assert np.all(prior["k_infl"] == value("ASUC_K_INFL"))


def test_observation_operators():
    rng = np.random.default_rng(3)
    truth = np.array([0.01, 10.0, 100.0])
    assert observe_serum(truth).tolist() == [0.0, 10.0, 100.0]  # below LLOQ -> undetectable
    noisy = observe_serum(np.full(20_000, 50.0), rng, cv=0.1)
    assert np.log(noisy).std() == pytest.approx(0.1, rel=0.05)
    # 6 mg shed in 24 h, half recovered intact, 1.5 L stool water -> 2 mg/L = 2 ug/mL.
    assert faecal_supernatant(np.array([6.0]), 1.0, 0.5, 1.5)[0] == pytest.approx(2.0)
    assert faecal_supernatant(np.array([0.01]), 1.0, 1.0, 1.0)[0] == 0.0
    with pytest.raises(ValueError, match="stool volume"):
        faecal_supernatant(np.array([1.0]), 1.0, 0.5, 0.0)


def test_virtual_trial_structure_and_omitted_salvage():
    rng = np.random.default_rng(4)
    n = 400
    covariates = sample_covariates(n, rng)
    salvage = assign_salvage(n, rng)
    assert (salvage > 0).mean() == pytest.approx(SALVAGE_FRACTION, abs=0.08)
    hyper = default_hyperparameters()
    linear = simulate_trial("M0", hyper, covariates, np.full(n, 5.0), rng, salvage_mg_kg=salvage)
    assert linear.serum.shape == (n, 4) and (linear.faecal[1.0] == 0).all()
    correct, omitted = linear.estimates(), linear.estimates(omit_salvage=True)
    given = salvage > 0
    assert (omitted["day7"][given] < correct["day7"][given]).all()
    np.testing.assert_allclose(omitted["day3"], correct["day3"])  # day-3 window precedes salvage
    leaky = simulate_trial("M3", hyper, covariates, np.full(n, 10.0), rng)
    assert (leaky.faecal[1.0] > 0).mean() > 0.5
    assert leaky.predose().shape == (n,)


def test_post_hoc_sample_availability_scenario_is_labelled_and_consistent():
    from inflammappbpk.asuc.experiments.e2_dose_dependence import sample_availability_scenario

    result = sample_availability_scenario(np.random.default_rng(6), n=300)
    assert result["status"].startswith("post hoc")
    grid = pd.DataFrame(result["grid"])
    assert len(grid) == 121
    # Equal availability in both arms of a linear truth: no dose effect to speak of.
    equal = grid[grid.share_two_samples_5 == grid.share_two_samples_10]
    assert (equal.ratio_10_over_5 - 1.0).abs().max() < 0.08
    # The largest ratio is the one where only the 10 mg/kg arm lacks late samples.
    corner = grid[(grid.share_two_samples_5 == 0.0) & (grid.share_two_samples_10 == 1.0)]
    assert corner.ratio_10_over_5.iloc[0] == pytest.approx(result["largest_ratio_10_over_5"])


def test_population_statistics_and_small_abc_run(monkeypatch):
    monkeypatch.setattr(calibration, "ARM_SIZES", {5.0: 30, 10.0: 15})
    monkeypatch.setattr(calibration, "BATCH", 10)
    a = calibration.abc_rejection("M3", 40, seed=7)
    b = calibration.abc_rejection("M3", 40, seed=7)
    pd.testing.assert_frame_equal(a, b)  # fully determined by the seed
    assert len(a) == 40 and a.accepted.sum() == 2 and np.isfinite(a.distance).all()
    for name in calibration.CALIBRATION_STATISTICS:
        assert name in a
    held = calibration.held_out_assessment(a)
    assert set(held.target) == set(calibration.HELD_OUT)
    assert held.predicted.dtype == bool
    ident = calibration.identifiability(a)
    assert set(ident.parameter) == set(hyperparameter_names("M3"))
    # Held-out columns never enter the distance.
    used = {v[0] for v in calibration.CALIBRATION_STATISTICS.values()}
    assert not used & {v[1] for v in calibration.HELD_OUT.values()}


def test_distance_is_zero_at_the_targets():
    table = pd.read_csv(calibration.data_root() / "asuc/targets.csv").set_index("target_id")
    stats = pd.DataFrame(
        {
            name: [float(table.loc[tid, field])]
            for name, (tid, field, _, _) in calibration.CALIBRATION_STATISTICS.items()
        }
    )
    assert calibration.distance(stats, "M3")[0] == pytest.approx(0.0, abs=1e-12)
    worse = stats.assign(serum_day1_5_median=stats.serum_day1_5_median * 1.3)
    assert calibration.distance(worse, "M0")[0] > 0.5


def test_agreement_and_classifier_helpers():
    a = np.array([1, 1, 0, 0, 1, 0], dtype=bool)
    assert cohen_kappa(a, a) == pytest.approx(1.0)
    assert cohen_kappa(a, ~a) == pytest.approx(-1.0)
    assert np.isnan(cohen_kappa(np.ones(4, bool), np.ones(4, bool)))
    assert auroc(np.array([0.1, 0.4, 0.35, 0.8]), np.array([0, 0, 1, 1], bool)) == pytest.approx(
        0.75
    )
    rng = np.random.default_rng(5)
    x = rng.normal(size=(600, 2))
    y = rng.uniform(size=600) < 1 / (1 + np.exp(-(2.0 * x[:, 0] - 0.5)))
    beta = fit_logistic(x, y)
    assert beta[1] == pytest.approx(2.0, abs=0.5) and abs(beta[2]) < 0.4
    mean, _ = cross_validated_auroc(x, y, rng)
    assert 0.8 < mean < 0.95


def test_measurement_ranking_accepts_another_target_and_channels():
    days = [1.0, 3.0]
    rows = []
    for i, fraction in enumerate([0.01, 0.02, 0.05, 0.10]):
        for day in days:
            rows.append(
                {
                    "candidate": f"c{i}",
                    "day": day,
                    "serum": 50.0,
                    "faecal_mass": 300 * fraction / day,
                    "faecal_fraction": fraction,
                }
            )
    curves = pd.DataFrame(rows)
    names = curves.candidate.unique().tolist()
    channels = ("serum", "faecal_mass")
    blind, status = rank_measurements(
        curves,
        names,
        days,
        ["serum"],
        budget=1,
        target_column="faecal_fraction",
        allowed_channels=channels,
    )
    assert blind.empty and "do not resolve" in status["status"]
    chosen, status = rank_measurements(
        curves,
        names,
        days,
        ["faecal_mass"],
        budget=1,
        target_column="faecal_fraction",
        allowed_channels=channels,
    )
    assert len(chosen) == 1 and chosen.channel.iloc[0] == "faecal_mass"
    with pytest.raises(ValueError, match="supported assay"):
        rank_measurements(curves, names, days, ["serum"], target_column="faecal_fraction")


def test_e1_runs_and_writes_labelled_results(tmp_path, monkeypatch):
    def fake_output_dir(name):
        path = tmp_path / name
        path.mkdir(parents=True, exist_ok=True)
        return path

    monkeypatch.setattr(e1, "output_dir", fake_output_dir)
    monkeypatch.setattr(e1, "TRUE_CL", (0.4, 0.6))
    monkeypatch.setattr(e1, "V1_SCALES", (1.0,))
    monkeypatch.setattr(e1, "V2_VALUES", (2.5, 4.13))
    summary = e1.run()
    out = tmp_path / "e1_estimator_artefact"
    saved = json.loads((out / "summary.json").read_text())
    assert saved["notice"].startswith("SYNTHETIC")
    assert {"git_commit", "config_sha256", "seed", "packages", "timestamp_utc"} <= set(
        saved["metadata"]
    )
    assert saved["metadata"]["synthetic"] is True
    assert (out / "grid.csv.meta.json").exists()
    for stem in ("bias_heatmap_day3", "estimate_vs_true_q"):
        assert (out / f"{stem}.png").stat().st_size > 5000 and (out / f"{stem}.svg").exists()
    assert "SYNTHETIC" in (out / "summary.md").read_text()
    # Same structure and parameters as the estimator -> no bias at that grid point.
    grid = pd.read_csv(out / "grid.csv")
    exact = grid[np.isclose(grid.true_q, 0.1668) & np.isclose(grid.true_v2, 4.13)]
    assert exact["bias_day3|0.1668 L/day"].abs().max() < 1e-4
    assert summary["verdict"] in {"supported", "refuted", "undetermined"}
    assert common.targets().loc["T01", "value"] == 91.8


def test_m5_protein_loss_state_closes_the_albumin_and_igg_balances():
    from inflammappbpk.asuc.vpop import protein_loss_state

    albumin = np.array([15.0, 27.1, 38.2])
    weight = np.full(3, 70.0)
    loss, igg = protein_loss_state(albumin, weight, 140.0, 0.926, 1.0)
    # Healthy albumin with healthy synthesis: no loss and healthy IgG (Kim 2007 Table 1).
    assert loss[2] == pytest.approx(0.0, abs=1e-12)
    assert igg[2] == pytest.approx(value("ASUC_KIM_IGG_REF"), rel=1e-9)
    assert loss[0] > loss[1] > 0 and igg[0] < igg[1] < igg[2]
    # The IgG root satisfies synthesis = (FcRn-dependent catabolism + loss) x IgG.
    uptake = value("ASUC_KIM_IGG_KINT") * value("ASUC_KIM_IGG_V1")
    jmax = 0.926 * uptake * 140.0
    ref = value("ASUC_KIM_IGG_REF")
    synthesis = (uptake - jmax / (140.0 + ref)) * ref
    balance = (uptake - jmax / (140.0 + igg) + loss / weight) * igg
    np.testing.assert_allclose(balance, synthesis, rtol=1e-9)
    # Less synthesis leaves less of the albumin deficit to be explained by loss.
    assert (protein_loss_state(albumin, weight, 140.0, 0.926, 0.5)[0] <= loss).all()
