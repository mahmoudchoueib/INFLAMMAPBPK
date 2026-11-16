"""Every parameter used by the systemic platform and tissue lab is registered with a class."""

import json
from dataclasses import asdict

import pytest

from inflammappbpk.parameters import EVIDENCE_CLASSES, MISSING_CLASS, evidence_class, load_registry
from inflammappbpk.paths import project_root
from inflammappbpk.systemic import Dose, registry
from inflammappbpk.tissue_exposure import TissueParameters


@pytest.fixture(scope="module")
def table():
    return load_registry().set_index("parameter_id")


def test_registry_is_complete_and_classified(table):
    assert set(table.evidence_class) <= set(EVIDENCE_CLASSES) | {MISSING_CLASS}
    used = table[table.evidence_class != MISSING_CLASS]
    assert (used.value != "").all() and (used.unit != "").all() and (used.source != "").all()
    with pytest.raises(ValueError, match="Unknown registry status"):
        evidence_class("guessed")


def test_systemic_model_parameters_match_registry(table):
    for drug, spec in registry().items():
        for key, value in spec["parameters"].items():
            if key == "sc_only_apparent":
                continue
            row = table.loc[f"SP_{drug}_{key}"]
            assert float(row.value) == float(value)
            assert row.source == spec["parameter_source"]
            assert row.evidence_class in {"literature estimate", "assumed"}


def test_frozen_fit_is_registered_as_fitted_here(table):
    path = project_root() / "results/platform/vedolizumab_frozen_fit.json"
    if not path.exists():
        pytest.skip("platform results not generated in this checkout")
    fitted = json.loads(path.read_text())["parameters"]
    for key in ["clearance", "central_volume"]:
        row = table.loc[f"SP_vedolizumab_{key}_fit"]
        assert row.evidence_class == "fitted here"
        assert float(row.value) == pytest.approx(fitted[key], rel=1e-12)


def test_tissue_lab_and_design_defaults_match_registry(table):
    for key, value in asdict(TissueParameters()).items():
        row = table.loc[f"TL_{key}"]
        assert float(row.value) == value and row.evidence_class == "assumed"
    assert float(table.loc["MD_default_iv_infusion_duration", "value"]) == Dose(0, 1).duration_day
    assert float(table.loc["MD_assay_noise_cv", "value"]) == 0.15
    assert float(table.loc["MD_assay_noise_floor", "value"]) == 0.1
