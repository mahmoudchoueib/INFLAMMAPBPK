"""Finite candidate-set discrimination with user-specified assays and constraints."""

from __future__ import annotations

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import asdict, replace
from itertools import combinations
from typing import Any

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from inflammappbpk.systemic import Dose, PKParameters, simulate_pk, simulate_pk_batch
from inflammappbpk.tissue_exposure import TissueParameters, equivalent_parameters

CHANNELS = ("plasma", "biopsy", "free", "bound")


def tissue_candidates() -> list[tuple[str, TissueParameters]]:
    """Finite synthetic candidate set: equivalence family, single-rate and recovery variants."""
    base = TissueParameters()
    result = []
    for q in np.linspace(0.005, 0.06, 15):
        result.append((f"equivalent_binding_{q:.4f}", equivalent_parameters(base, q)))
    result.append(("reference", base))
    for name in ["influx", "exit", "binding", "internalisation"]:
        for factor in [0.5, 2]:
            result.append(
                (f"{name}_x{factor:g}", replace(base, **{name: getattr(base, name) * factor}))
            )
    for value in [0.4, 1.0]:
        result.append((f"assay_recovery_{value:g}", replace(base, recovery=value)))
    return result


def measured_plasma_driver(
    table: pd.DataFrame,
    tissue: TissueParameters,
    times: Sequence[float] | np.ndarray | None = None,
    initial_free: float = 0.0,
    initial_bound: float = 0.0,
) -> pd.DataFrame:
    """Drive the local ODE with a piecewise-linear measured plasma profile.

    ``table`` needs ``day`` (days, first value 0, strictly increasing) and
    ``plasma`` (ug/mL, nonnegative). ``times`` (days) default to the sample times;
    initial tissue concentrations are tissue-equivalent ug/mL.

    Boundary behaviour. There is no extrapolation: any requested time before the
    first or after the last plasma sample raises ``ValueError``. Requested times
    equal to the first or last sample are allowed and use the measured value.
    Between samples plasma is linearly interpolated (an assumption; peaks between
    samples are not reconstructed). Time zero is the first sample and tissue
    initial conditions must be supplied or acknowledged as zero.
    """
    if not {"day", "plasma"} <= set(table):
        raise ValueError("Plasma CSV requires day and plasma (ug/mL) columns")
    x, cp = table.day.to_numpy(dtype=float), table.plasma.to_numpy(dtype=float)
    if (
        len(x) < 2
        or not np.isfinite(x).all()
        or not np.isfinite(cp).all()
        or x[0] != 0
        or np.any(np.diff(x) <= 0)
        or np.any(cp < 0)
    ):
        raise ValueError(
            "Plasma times must start at zero, increase strictly, and have nonnegative values"
        )
    tissue.validate()
    if not np.isfinite([initial_free, initial_bound]).all() or min(initial_free, initial_bound) < 0:
        raise ValueError("Initial tissue concentrations must be finite and nonnegative")
    requested = x if times is None else np.asarray(times, dtype=float)
    if (
        requested.ndim != 1
        or not len(requested)
        or not np.isfinite(requested).all()
        or requested[0] < x[0]
        or requested[-1] > x[-1]
        or np.any(np.diff(requested) <= 0)
    ):
        raise ValueError("Evaluation times must increase and lie within measured coverage")
    state = np.array([initial_free, initial_bound, 0, 0, 0, 0, 0.0])
    output = np.zeros((len(requested), 7))
    for start, end in zip(x[:-1], x[1:]):

        def rhs(t: float, y: np.ndarray) -> list[float]:
            free, bound = y[:2]
            incoming = tissue.influx * np.interp(t, x, cp)
            exiting, internal = tissue.exit * free, tissue.internalisation * bound
            bind, off = tissue.binding * free, tissue.dissociation * bound
            return [
                incoming - exiting - bind + off,
                bind - off - internal,
                incoming,
                exiting,
                internal,
                free,
                bound,
            ]

        sol = solve_ivp(
            rhs, (start, end), state, dense_output=True, rtol=1e-9, atol=1e-11, method="DOP853"
        )
        if not sol.success:
            raise RuntimeError(sol.message)
        mask = (requested >= start) & (requested <= end)
        if mask.any():
            output[mask] = sol.sol(requested[mask]).T
        state = sol.y[:, -1]
    frame = pd.DataFrame(
        output,
        columns=[
            "free",
            "bound",
            "local_input",
            "local_exit",
            "internalised",
            "free_auc",
            "bound_auc",
        ],
    )
    frame["day"] = requested
    frame["plasma"] = np.interp(requested, x, cp)
    frame["total"] = frame.free + frame.bound
    frame["biopsy"] = tissue.recovery * (
        tissue.blood_fraction * frame.plasma
        + (1 - tissue.blood_fraction) * (frame.free + tissue.bound_detection * frame.bound)
    )
    frame["local_balance_error"] = (
        frame.total
        + frame.local_exit
        + frame.internalised
        - frame.local_input
        - initial_free
        - initial_bound
    )
    return frame


def ensemble(
    parameters: PKParameters,
    doses: Iterable[Dose],
    times: Sequence[float] | np.ndarray,
    plasma_table: pd.DataFrame | None = None,
    *,
    batched: bool = True,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Simulate every tissue candidate under simulated or measured plasma (times in days).

    With simulated plasma all candidates share one systemic solve
    (``simulate_pk_batch``); ``batched=False`` runs one ``simulate_pk`` per
    candidate and agrees to solver tolerance (tests/test_performance_regression.py).
    """
    doses = list(doses)
    candidates = tissue_candidates()
    if plasma_table is not None:
        runs = [measured_plasma_driver(plasma_table, tissue, times) for _, tissue in candidates]
    elif batched:
        runs = simulate_pk_batch(parameters, doses, times, [tissue for _, tissue in candidates])
    else:
        runs = [simulate_pk(parameters, doses, times, tissue) for _, tissue in candidates]
    curves = [run.assign(candidate=name) for run, (name, _) in zip(runs, candidates, strict=True)]
    metadata = [{"candidate": name, **asdict(tissue)} for name, tissue in candidates]
    return pd.concat(curves, ignore_index=True), pd.DataFrame(metadata)


def filter_candidates(
    curves: pd.DataFrame, observations: pd.DataFrame, tolerance: float = 2.0
) -> pd.DataFrame:
    """Accept if every residual is within tolerance*SD; not a confidence region.

    ``observations`` needs day (days), channel, value and sd (ug/mL). Candidate
    curves are linearly interpolated to observation days; days outside the
    simulated range are rejected, never extrapolated.
    """
    required = {"day", "channel", "value", "sd"}
    if not required <= set(observations) or observations.empty:
        raise ValueError("Observations require nonempty day, channel, value, sd columns")
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("Tolerance must be positive")
    if not np.isfinite(observations[["day", "value", "sd"]].to_numpy(dtype=float)).all():
        raise ValueError("Observation numeric fields must be finite")
    if (observations.sd <= 0).any() or (observations.value < 0).any():
        raise ValueError("SD must be positive and concentrations nonnegative")
    if not set(observations.channel) <= set(CHANNELS):
        raise ValueError("Unknown assay channel")
    if observations.day.min() < curves.day.min() or observations.day.max() > curves.day.max():
        raise ValueError("Observation times outside simulated coverage")
    rows = []
    for name, group in curves.groupby("candidate", sort=False):
        residuals = [
            abs(np.interp(row.day, group.day, group[row.channel]) - row.value) / row.sd
            for row in observations.itertuples()
        ]
        rows.append(
            {
                "candidate": name,
                "max_standardised_residual": max(residuals),
                "accepted": max(residuals) <= tolerance,
            }
        )
    return pd.DataFrame(rows)


def rank_measurements(
    curves: pd.DataFrame,
    accepted: Iterable[str],
    candidate_days: Sequence[float] | np.ndarray,
    channels: Sequence[str] = ("free",),
    budget: float = 2,
    costs: Mapping[str, float] | None = None,
    cv: float = 0.15,
    noise_floor: float = 0.1,
    minimum_gap: float = 1.0,
    target_fold: float = 1.5,
    *,
    target_column: str = "free_auc",
    allowed_channels: Sequence[str] = CHANNELS,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Greedy maximin discrimination of pairs with different free AUC.

    Each channel/day is one assay unit. Scores sum independent squared signal
    separations across selected measurements. Simultaneous channels are allowed;
    minimum_gap applies to distinct sampling days. Costs are abstract user units.

    ``target_column`` names the quantity whose value (last row per candidate) must
    differ at least ``target_fold``-fold for a pair to count (default: free tissue
    AUC); ``allowed_channels`` lists the assay columns that may be requested, so
    the same screen can be reused for other models (for example the ASUC study).
    """
    days = np.asarray(candidate_days, dtype=float)
    if (
        days.ndim != 1
        or not len(days)
        or not np.isfinite(days).all()
        or days.min() < curves.day.min()
        or days.max() > curves.day.max()
    ):
        raise ValueError("Candidate days must lie within simulated coverage")
    if not channels or not set(channels) <= set(allowed_channels):
        raise ValueError("Select at least one supported assay")
    if not np.isfinite([budget, cv, noise_floor, minimum_gap, target_fold]).all():
        raise ValueError("Design settings must be finite")
    if min(budget, cv, noise_floor) <= 0 or minimum_gap < 0 or target_fold <= 1:
        raise ValueError("Invalid design budget, noise, spacing or exposure contrast")
    unit_costs = {c: float((costs or {}).get(c, 1.0)) for c in channels}
    if any(not np.isfinite(v) or v <= 0 for v in unit_costs.values()):
        raise ValueError("Assay costs must be positive")
    names = list(accepted)
    if not set(names) <= set(curves.candidate):
        raise ValueError("Unknown candidate")
    if len(names) < 2:
        return pd.DataFrame(), {"status": "Fewer than two admissible candidates", "pairs": 0}
    groups = {n: curves[curves.candidate == n].sort_values("day") for n in names}
    auc = {n: float(g[target_column].iloc[-1]) for n, g in groups.items()}
    pairs = [
        (a, b)
        for a, b in combinations(names, 2)
        if min(auc[a], auc[b]) > 0 and max(auc[a], auc[b]) / min(auc[a], auc[b]) >= target_fold
    ]
    if not pairs:
        return pd.DataFrame(), {
            "status": f"No candidate pairs exceed requested {target_column} contrast",
            "pairs": 0,
        }
    options = []
    for channel in channels:
        for day in sorted(set(days)):
            vals = {n: float(np.interp(day, g.day, g[channel])) for n, g in groups.items()}
            # separation_score(...) ** 2 inline: sqrt-then-square would not be bit-identical.
            separation = np.array(
                [
                    (vals[a] - vals[b]) ** 2
                    / ((cv * vals[a]) ** 2 + (cv * vals[b]) ** 2 + 2 * noise_floor**2)
                    for a, b in pairs
                ]
            )
            options.append((channel, float(day), separation))
    cumulative = np.zeros(len(pairs))
    selected: list[dict[str, Any]] = []
    used: set[int] = set()
    remaining = float(budget)
    while True:
        legal = []
        for i, (channel, day, signal) in enumerate(options):
            if i in used or unit_costs[channel] > remaining + 1e-9:
                continue
            if any(1e-9 < abs(day - r["day"]) < minimum_gap for r in selected):
                continue
            score = float(np.sqrt(np.min(cumulative + signal)))
            legal.append((score, -unit_costs[channel], -day, i))
        if not legal:
            break
        score, _, _, index = max(legal)
        if score <= np.sqrt(cumulative.min()) + 1e-7:
            break
        channel, day, signal = options[index]
        cumulative += signal
        remaining -= unit_costs[channel]
        used.add(index)
        selected.append(
            {
                "order": len(selected) + 1,
                "channel": channel,
                "day": day,
                "cost": unit_costs[channel],
                "worst_pair_separation": score,
            }
        )
    return pd.DataFrame(selected), {
        "status": "Ranked"
        if selected
        else "Available assays do not resolve the limiting candidate pair under these assumptions",
        "pairs": len(pairs),
        "remaining_budget": remaining,
        "free_auc_min": min(auc.values()),
        "free_auc_max": max(auc.values()),
        "meaning": "Finite candidate-set, greedy independent-noise screen; not clinical power",
    }
