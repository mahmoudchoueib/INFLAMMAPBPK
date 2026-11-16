"""Shared output helpers: results with run metadata, figures as PNG and SVG."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure

from inflammappbpk.asuc import SYNTHETIC_NOTICE
from inflammappbpk.paths import data_root, project_root
from inflammappbpk.provenance import run_metadata

#: Chart roles (validated reference palette; categorical slots in fixed order).
SURFACE, INK, MUTED, GRID = "#fcfcfb", "#0b0b0b", "#52514e", "#e3e2de"
SERIES = ("#2a78d6", "#eb6834", "#1baf7a")
SEQUENTIAL = LinearSegmentedColormap.from_list("asuc_blue", ["#eef4fc", "#2a78d6", "#0f3a73"])
DIVERGING = LinearSegmentedColormap.from_list("asuc_div", ["#2a78d6", "#ecebe7", "#eb6834"])


def output_dir(experiment: str) -> Path:
    """results/asuc/<experiment>, created if needed."""
    path = project_root() / "results" / "asuc" / experiment
    path.mkdir(parents=True, exist_ok=True)
    return path


def targets() -> pd.DataFrame:
    """Published aggregate targets (data/asuc/targets.csv), indexed by target id."""
    return pd.read_csv(data_root() / "asuc/targets.csv").set_index("target_id")


def _plain(item: Any) -> Any:
    if isinstance(item, dict):
        return {str(k): _plain(v) for k, v in item.items()}
    if isinstance(item, (list, tuple)):
        return [_plain(v) for v in item]
    if isinstance(item, np.ndarray):
        return _plain(item.tolist())
    if isinstance(item, (np.floating, float)):
        return None if not np.isfinite(item) else float(item)
    if isinstance(item, (np.integer,)):
        return int(item)
    if isinstance(item, (np.bool_,)):
        return bool(item)
    return item


def write_json(path: Path, payload: dict[str, Any], *, config: Any, seed: Any) -> None:
    """Write a result with a synthetic-data notice and run metadata inside the file."""
    document = {
        "notice": SYNTHETIC_NOTICE,
        **_plain(payload),
        "metadata": run_metadata(config=_plain(config), seed=seed, synthetic=True),
    }
    path.write_text(json.dumps(document, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def write_table(path: Path, frame: pd.DataFrame, *, config: Any, seed: Any) -> None:
    """Write a CSV table and a ``<name>.meta.json`` sidecar with run metadata."""
    frame.to_csv(path, index=False, lineterminator="\n")
    sidecar = path.with_name(path.name + ".meta.json")
    meta = {
        "notice": SYNTHETIC_NOTICE,
        **run_metadata(config=_plain(config), seed=seed, synthetic=True),
    }
    sidecar.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")


def new_figure(width: float = 7.2, height: float = 4.2, **kwargs: Any) -> tuple[Figure, Any]:
    """Figure and axes with recessive grid and axes on the chart surface."""
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.edgecolor": MUTED,
            "axes.labelcolor": INK,
            "xtick.color": MUTED,
            "ytick.color": MUTED,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.color": GRID,
            "grid.linewidth": 0.6,
            "svg.fonttype": "none",
        }
    )
    figure, axes = plt.subplots(
        figsize=(width, height), facecolor=SURFACE, layout="constrained", **kwargs
    )
    figure.get_layout_engine().set(rect=(0.0, 0.05, 1.0, 0.95))
    for axis in np.atleast_1d(axes).ravel():
        axis.set_facecolor(SURFACE)
        axis.set_axisbelow(True)
    return figure, axes


def save_figure(figure: Figure, path_stem: Path, title: str) -> None:
    """Save ``<stem>.png`` and ``<stem>.svg`` with a title and the synthetic label."""
    figure.suptitle(title, x=0.01, ha="left", fontsize=10, color=INK, fontweight="bold")
    figure.text(
        0.01,
        0.005,
        "Synthetic: simulated virtual patients; not patient data.",
        fontsize=7,
        color=MUTED,
        ha="left",
        va="bottom",
    )
    figure.savefig(path_stem.with_suffix(".png"), dpi=160, facecolor=SURFACE)
    figure.savefig(path_stem.with_suffix(".svg"), facecolor=SURFACE)
    plt.close(figure)


def write_summary(path: Path, title: str, lines: list[str]) -> None:
    """Short markdown summary of an experiment, headed by the synthetic notice."""
    text = f"# {title}\n\n> {SYNTHETIC_NOTICE}\n\n" + "\n".join(lines) + "\n"
    path.write_text(text, encoding="utf-8")
