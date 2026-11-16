"""Result metadata records code, configuration, seed, versions and time."""

import json
import re

from inflammappbpk.provenance import config_hash, run_metadata, write_metadata
from inflammappbpk.surrogate import simulator_fingerprint


def test_run_metadata_fields(tmp_path):
    block = run_metadata(config={"b": 2, "a": 1}, seed={"training": 1201}, extra={"note": "x"})
    assert block["config_sha256"] == config_hash({"a": 1, "b": 2})
    assert block["seed"] == {"training": 1201} and block["synthetic"] is True
    assert block["git_commit"] is None or re.fullmatch(r"[0-9a-f]{40}", block["git_commit"])
    assert block["packages"]["numpy"] and block["packages"]["scipy"]
    assert re.match(r"\d{4}-\d{2}-\d{2}T", block["timestamp_utc"]) and block["note"] == "x"
    target = tmp_path / "result.json"
    target.write_text("{}")
    sidecar = write_metadata(target, config=target, seed=7)
    saved = json.loads(sidecar.read_text())
    assert sidecar.name == "result.json.meta.json" and saved["seed"] == 7
    assert saved["config_sha256"] == config_hash(target)


def test_deterministic_run_records_no_seed():
    assert run_metadata()["seed"] is None and run_metadata()["config_sha256"] is None


def test_simulator_fingerprint_is_stable_and_behavioural():
    first = simulator_fingerprint()
    assert re.fullmatch(r"[0-9a-f]{64}", first) and simulator_fingerprint() == first
