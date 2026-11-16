"""Run metadata written beside every result file: code, configuration, seed, versions, time."""

from __future__ import annotations

import hashlib
import json
import platform
import subprocess
from collections.abc import Iterable, Mapping
from datetime import UTC, datetime
from importlib import metadata
from pathlib import Path
from typing import Any

from inflammappbpk.paths import project_root

#: Packages whose versions can change numerical output.
NUMERICAL_PACKAGES = ("numpy", "scipy", "pandas", "scikit-learn", "inflammappbpk")


def config_hash(config: Any) -> str:
    """SHA-256 of a JSON-serialisable configuration (sorted keys) or of a file's bytes."""
    if isinstance(config, Path):
        return hashlib.sha256(config.read_bytes()).hexdigest()
    return hashlib.sha256(json.dumps(config, sort_keys=True, default=str).encode()).hexdigest()


def git_state(root: Path | None = None) -> dict[str, Any]:
    """Current commit hash and whether tracked files differ from it (None outside git)."""
    root = project_root() if root is None else root
    try:
        commit = subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True, check=True
        ).stdout.strip()
        dirty = bool(
            subprocess.run(
                ["git", "status", "--porcelain", "--untracked-files=no"],
                cwd=root,
                capture_output=True,
                text=True,
                check=True,
            ).stdout.strip()
        )
    except (OSError, subprocess.CalledProcessError):
        return {"git_commit": None, "git_dirty": None}
    return {"git_commit": commit, "git_dirty": dirty}


def package_versions(names: Iterable[str] = NUMERICAL_PACKAGES) -> dict[str, str | None]:
    """Installed versions of the named distributions (None if absent)."""
    versions: dict[str, str | None] = {}
    for name in names:
        try:
            versions[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            versions[name] = None
    return versions


def run_metadata(
    *,
    config: Any = None,
    seed: int | Mapping[str, int] | None = None,
    synthetic: bool = True,
    extra: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Metadata block for a result file.

    ``seed`` is the explicit random seed (or named seeds) used, or None for a
    deterministic computation. ``synthetic`` must stay True unless the output is a
    comparison against independent observed data.
    """
    block: dict[str, Any] = {
        **git_state(),
        "config_sha256": None if config is None else config_hash(config),
        "seed": dict(seed) if isinstance(seed, Mapping) else seed,
        "python": platform.python_version(),
        "packages": package_versions(),
        "timestamp_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "synthetic": synthetic,
    }
    if extra:
        block.update(extra)
    return block


def write_metadata(path: Path, **kwargs: Any) -> Path:
    """Write ``run_metadata(**kwargs)`` to ``<path>.meta.json`` and return that path."""
    target = path.with_name(path.name + ".meta.json")
    target.write_text(json.dumps(run_metadata(**kwargs), indent=2) + "\n", encoding="utf-8")
    return target
