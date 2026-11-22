"""Small end-to-end run of the ASUC experiments after E1 (synthetic).

Sizes are reduced so that the whole chain runs in seconds. The test checks that
each step runs from the previous step's files, labels its output as synthetic and
records its provenance; it does not check scientific conclusions.
"""

import json

import numpy as np
import pandas as pd
import pytest

from inflammappbpk.asuc import calibration
from inflammappbpk.asuc.experiments import (
    calibrate,
    e2_dose_dependence,
    e3_cutoff_portability,
    e4_failure_signatures,
    e5_residual_exposure,
)
from inflammappbpk.asuc.vpop import default_hyperparameters


@pytest.fixture
def small_study(tmp_path, monkeypatch):
    def fake_output_dir(name):
        path = tmp_path / "results/asuc" / name
        path.mkdir(parents=True, exist_ok=True)
        return path

    for module in (calibrate, e2_dose_dependence, e3_cutoff_portability, e4_failure_signatures):
        monkeypatch.setattr(module, "output_dir", fake_output_dir)
    for module in (e3_cutoff_portability, e4_failure_signatures):
        monkeypatch.setattr(module, "project_root", lambda: tmp_path)
        monkeypatch.setattr(module, "PARAMETER_SETS", 2)
    monkeypatch.setattr(e2_dose_dependence, "DRAWS", 40)
    monkeypatch.setattr(calibration, "ARM_SIZES", {5.0: 30, 10.0: 15})
    monkeypatch.setattr(calibration, "BATCH", 10)
    monkeypatch.setattr(calibrate, "DRAWS", {"M0": 40, "M3": 40, "M4": 40})
    monkeypatch.setattr(e3_cutoff_portability, "PATIENTS_PER_SET", 60)
    monkeypatch.setattr(e4_failure_signatures, "PATIENTS_PER_SET", 400)
    return tmp_path / "results/asuc"


def _labelled(path):
    saved = json.loads((path / "summary.json").read_text())
    assert saved["notice"].startswith("SYNTHETIC")
    assert saved["metadata"]["synthetic"] is True and "git_commit" in saved["metadata"]
    assert "SYNTHETIC" in (path / "summary.md").read_text()
    return saved


def test_e2_runs_and_keeps_post_hoc_work_apart(small_study):
    summary = e2_dose_dependence.run()
    out = small_study / "e2_dose_dependence"
    saved = _labelled(out)
    assert set(saved["models"]) == set(e2_dose_dependence.MODELS)
    table = pd.read_csv(out / "parameter_sets.csv")
    assert len(table) == 40 * len(e2_dose_dependence.MODELS)
    # A linear truth cannot make the estimate depend on dose.
    linear = table[table.model == "M0"]
    np.testing.assert_allclose(linear.clearance_ratio, 1.0, atol=1e-6)
    assert not linear.a_clearance.any() and not linear.b_faecal.any()
    assert summary["post_hoc_sample_availability_scenario"]["status"].startswith("post hoc")
    assert "POST HOC" in (out / "summary.md").read_text()
    assert (out / "dose_dependence.png").stat().st_size > 5000


def test_calibration_feeds_e3_and_e4(small_study):
    summary = calibrate.run()
    out = small_study / "calibration"
    _labelled(out)
    for model_id, entry in summary["models"].items():
        assert entry["draws"] == 40 and entry["accepted"] == 2
        assert len(entry["held_out"]) == len(calibration.HELD_OUT)
        accepted = pd.read_csv(out / f"accepted_{model_id}.csv")
        assert accepted.accepted.all() and len(accepted) == 2
        assert (out / f"accepted_{model_id}.csv.meta.json").exists()
    assert "measurement_ranking" in summary["models"]["M3"]
    assert "measurement_ranking" not in summary["models"]["M0"]
    assert (out / "true_clearance_posterior.svg").exists()

    e3 = e3_cutoff_portability.run()
    saved = _labelled(small_study / "e3_cutoff_portability")
    assert e3["verdict_interchangeable"] in {"refuted", "supported", "scenario-dependent"}
    scenarios = pd.DataFrame(saved["scenarios"])
    assert len(scenarios) == 10 and (scenarios.patients == 120).all()
    assert scenarios.misclassification_predose_vs_on_treatment_trial_mix.between(0, 1).all()

    e4 = e4_failure_signatures.run()
    saved = _labelled(small_study / "e4_failure_signatures")
    assert e4["virtual_patients"] == 800
    assert e4["pk_failures"] + e4["pd_failures"] == e4["non_responders_at_5"]
    assert "by construction" in (e4_failure_signatures.__doc__ or "")
    assert {row["features"] for row in saved["classifier"]} == set(
        e4_failure_signatures.FEATURE_SETS
    )


def test_e5_labels_output_and_exposure_declines_after_last_dose(tmp_path, monkeypatch):
    calibration_dir = tmp_path / "results/asuc/calibration"
    calibration_dir.mkdir(parents=True)
    accepted = pd.DataFrame([{**default_hyperparameters(), "distance": d} for d in (0.1, 0.2)])
    for model_id in e5_residual_exposure.MODELS:
        accepted.to_csv(calibration_dir / f"accepted_{model_id}.csv", index=False)
    out = tmp_path / "results/asuc/e5_residual_exposure"
    out.mkdir(parents=True)
    monkeypatch.setattr(e5_residual_exposure, "output_dir", lambda name: out)
    monkeypatch.setattr(e5_residual_exposure, "project_root", lambda: tmp_path)
    monkeypatch.setattr(e5_residual_exposure, "PATIENTS_PER_SET", 4)
    summary = e5_residual_exposure.run()
    _labelled(out)
    assert summary["virtual_patients_per_model"] == 2 * 4
    assert (out / "residual_exposure.png").stat().st_size > 5000
    exposure = pd.read_csv(out / "exposure.csv")
    arms = 2 * len(e5_residual_exposure.FIRST_DOSES) * len(e5_residual_exposure.SALVAGE_DOSES)
    assert len(exposure) == arms * 2 * len(e5_residual_exposure.OFFSETS) * 3
    # No infliximab after day 4: serum and free tissue drug fall from the switch onwards.
    # (Target-bound tissue drug may rise while free target is resynthesised.)
    free = exposure[exposure.quantity.isin(["serum", "tissue_free"])]
    for _, group in free.groupby(
        ["model", "first_mg_kg", "salvage_mg_kg", "switch_day", "quantity"]
    ):
        assert np.all(np.diff(group.sort_values("days_after_switch")["median"]) < 0)
    below = pd.read_csv(out / "time_below_levels.csv")
    assert below.share_above_at_switch.between(0, 1).all()


def test_m5_runs_end_to_end_and_labels_the_calibration_reduced(small_study, monkeypatch):
    from inflammappbpk.asuc.experiments import m5_fcrn

    monkeypatch.setattr(m5_fcrn, "output_dir", e2_dose_dependence.output_dir)
    monkeypatch.setattr(m5_fcrn, "project_root", e3_cutoff_portability.project_root)
    monkeypatch.setattr(m5_fcrn, "ABC_DRAWS", 40)
    monkeypatch.setattr(m5_fcrn, "PARAMETER_SETS", 2)
    monkeypatch.setattr(m5_fcrn, "PATIENTS_PER_SET", 60)
    summary = m5_fcrn.run()
    saved = _labelled(small_study / "m5")
    assert saved["reduced_calibration"]["label"].startswith("REDUCED")
    assert summary["e2_on_m5"]["parameter_sets"] == 40
    assert summary["albumin_check"]["all_sets"]["verdict"] in {
        "reproduces",
        "direction only",
        "fails",
    }
    assert len(summary["e3_on_m5"]["kappa"]) == 2
    assert (small_study / "calibration/accepted_M5.csv").exists()
    assert (small_study / "m5/m5_fcrn.png").stat().st_size > 5000
