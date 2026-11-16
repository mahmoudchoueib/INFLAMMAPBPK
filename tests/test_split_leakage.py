"""The vedolizumab development/external split must match configs/platform_acceptance.json."""

import importlib.util
import json
from pathlib import Path

import pandas as pd
import pytest

from inflammappbpk.validation.data import assert_disjoint

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def split():
    spec = importlib.util.spec_from_file_location(
        "evaluate_systemic_platform", ROOT / "scripts/evaluate_systemic_platform.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    observed = pd.read_csv(ROOT / "data/benchmarks/vedolizumab_japanese_aggregate_pk.csv")
    profile = pd.read_csv(ROOT / "data/benchmarks/vedolizumab_digitised_profiles.csv")
    return module.development_split(observed, profile), observed, profile


def test_development_rows_are_only_the_kobayashi_150_mg_cohort(split):
    (dev, dev_profile, _), _, _ = split
    assert len(dev) == 6 and set(dev.dose_mg) == {150} and set(dev.table) == {"S1"}
    assert dev.original_source.str.contains("Kobayashi").all()
    assert len(dev_profile) == 8
    assert set(dev_profile.dose_mg) == {150} and set(dev_profile.split) == {"development"}
    assert set(dev_profile.phase) == {"ordinary"}


def test_external_rows_match_the_registered_plan_and_are_disjoint(split):
    (dev, _, external), observed, _ = split
    plan = json.loads((ROOT / "configs/platform_acceptance.json").read_text())["data_split"]
    registered = {entry.split()[0] for entry in plan["external_evaluation"]}
    assert registered == {"NCT02039505", "NCT02038920"}
    assert set(external.original_source) == registered
    assert len(external) == 10
    # No row is both development and external; study identities do not overlap.
    assert not set(dev.index) & set(external.index)
    assert_disjoint(
        dev.assign(study_id=dev.original_source),
        external.assign(study_id=external.original_source),
    )
    # The 300 mg Kobayashi cohort is reserved from fitting but is not counted as external.
    within = observed[(observed.table == "S1") & (observed.dose_mg == 300)]
    assert len(within) == 6 and not set(within.index) & (set(dev.index) | set(external.index))


def test_recorded_evaluation_uses_the_same_split():
    path = ROOT / "results/platform/vedolizumab_evaluation.csv"
    if not path.exists():
        pytest.skip("platform results not generated in this checkout")
    table = pd.read_csv(path)
    fitted = table[table.model == "development_fit"]
    counts = fitted.groupby(["split", "study"]).size().to_dict()
    assert counts == {
        ("development", "Kobayashi2019"): 6,
        ("within_study_check", "Kobayashi2019"): 6,
        ("external_evaluation", "NCT02039505"): 5,
        ("external_evaluation", "NCT02038920"): 5,
    }
    frozen = json.loads((path.with_name("vedolizumab_frozen_fit.json")).read_text())
    assert frozen["aggregate_fit_points"] == 6 and frozen["profile_fit_points"] == 8
