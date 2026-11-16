"""Rebuild the milestone, acquiring the hash-pinned public supplement if absent."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import requests

ROOT = Path(__file__).resolve().parents[1]


def main():
    manifest = json.loads((ROOT / "data/metadata/tissue_identifiability_sources.json").read_text())[
        0
    ]
    source = ROOT / "data/raw/tissue_identifiability/Parikh2026_supplement.docx"
    content = (
        source.read_bytes()
        if source.exists()
        else requests.get(manifest["url"], timeout=40).content
    )
    if hashlib.sha256(content).hexdigest() != manifest["sha256"]:
        raise RuntimeError(
            "Supplement does not match the reviewed source hash; no silent repinning"
        )
    if not source.exists():
        source.parent.mkdir(parents=True, exist_ok=True)
        source.write_bytes(content)
    for name in [
        "curate_vedolizumab_supplement",
        "digitise_vedolizumab",
        "evaluate_systemic_platform",
        "train_platform_surrogate",
        "audit_systemic_platform",
    ]:
        subprocess.run(
            [sys.executable, str(ROOT / "scripts" / (name + ".py"))], cwd=ROOT, check=True
        )
    subprocess.run(
        [sys.executable, "-m", "pytest", "tests/test_systemic_platform.py", "-q"],
        cwd=ROOT,
        check=True,
    )


if __name__ == "__main__":
    main()
