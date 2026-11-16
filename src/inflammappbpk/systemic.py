"""Event-aware systemic PK and one-way local tissue research models.

Amounts are mg, volumes L, time days; mg/L equals ug/mL. Local tissue states
are concentration equivalents and do not feed back into systemic mass balance.

Solver choice. The default integrator is the explicit DOP853 method at
rtol = atol = 1e-10. The systems here are not stiff: the fastest rate in any
registered model or tissue candidate is below 2 per day against a step limited
by dose boundaries, and the implicit Radau method agrees to 1e-5 relative
(tests/test_systemic_platform.py, tests/test_numerics.py). Stiff variants
should pass ``method="Radau"``, ``"BDF"`` or ``"LSODA"``.
"""

from __future__ import annotations

import json
from collections.abc import Iterable, Sequence
from dataclasses import asdict, dataclass
from typing import Any

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from inflammappbpk.paths import project_root
from inflammappbpk.tissue_exposure import TissueParameters

#: Largest tolerated negative state (mg or ug/mL equivalent) before an error is raised.
NEGATIVE_STATE_TOLERANCE = 1e-6
#: Largest solver step (day) in segments whose samples are interpolated (see _step_cap).
INTERPOLATION_STEP_CAP = 0.25
#: Default relative mass-balance tolerance (configs/platform_acceptance.json, numerics).
MASS_BALANCE_RTOL = 1e-6


@dataclass(frozen=True)
class PKParameters:
    """Two-compartment PK with optional first-order SC absorption and saturable loss.

    Units: clearance and intercompartmental_clearance L/day; central_volume and
    peripheral_volume L; absorption 1/day; bioavailability fraction in (0, 1];
    vmax mg/day; km ug/mL. ``sc_only_apparent`` marks CL/F and V/F estimates that
    must not be used for IV administration.
    """

    clearance: float
    central_volume: float
    peripheral_volume: float
    intercompartmental_clearance: float
    absorption: float = 0.0
    bioavailability: float = 1.0
    vmax: float = 0.0
    km: float = 1.0
    sc_only_apparent: bool = False

    def validate(self) -> None:
        values = [v for k, v in asdict(self).items() if k != "sc_only_apparent"]
        if not np.isfinite(values).all() or min(values) < 0:
            raise ValueError("PK parameters must be finite and nonnegative")
        if min(self.central_volume, self.peripheral_volume, self.km) <= 0:
            raise ValueError("Volumes and Km must be positive")
        if not 0 < self.bioavailability <= 1:
            raise ValueError("Bioavailability must be in (0, 1]")


@dataclass(frozen=True)
class Dose:
    """One administration: start time (day), amount (mg), route and infusion length (day).

    IV doses are zero-order infusions of positive duration (default 30 min); SC doses
    are instantaneous depot additions (duration 0).
    """

    day: float
    amount_mg: float
    route: str = "iv"
    duration_day: float = 0.5 / 24

    def validate(self) -> None:
        if not np.isfinite([self.day, self.amount_mg, self.duration_day]).all():
            raise ValueError("Dose values must be finite")
        if self.day < 0 or self.amount_mg <= 0 or self.duration_day < 0:
            raise ValueError("Invalid administration time, amount or duration")
        if self.route not in {"iv", "sc"}:
            raise ValueError("Route must be iv or sc")
        if self.route == "iv" and self.duration_day <= 0:
            raise ValueError("IV administration requires a positive infusion duration")
        if self.route == "sc" and self.duration_day != 0:
            raise ValueError("SC dose must have zero infusion duration")


def registry() -> dict[str, Any]:
    """Sourced systemic model registry (data/metadata/systemic_models.json)."""
    result: dict[str, Any] = json.loads(
        (project_root() / "data/metadata/systemic_models.json").read_text("utf-8")
    )
    return result


def model_parameters(name: str) -> PKParameters:
    """Published typical-value parameters for a registered biologic (units as PKParameters)."""
    spec = registry()[name]
    return PKParameters(**spec["parameters"])


def default_schedule(name: str, horizon: float = 168) -> list[Dose]:
    """Registered induction plus maintenance doses starting on or before ``horizon`` (day)."""
    spec = registry()[name]["schedule"]
    doses = [Dose(**item) for item in spec["induction"]]
    maintenance = spec.get("maintenance")
    if maintenance:
        for day in np.arange(maintenance["start_day"], horizon + 1e-9, maintenance["interval_day"]):
            doses.append(
                Dose(
                    float(day),
                    maintenance["amount_mg"],
                    maintenance["route"],
                    maintenance["duration_day"],
                )
            )
    return sorted(doses, key=lambda dose: dose.day)


def _prepare(
    p: PKParameters, doses: Iterable[Dose], times: Sequence[float] | np.ndarray
) -> tuple[np.ndarray, list[Dose], list[float]]:
    """Validate inputs; return sample times (day), doses and integration boundaries (day)."""
    p.validate()
    t = np.asarray(times, dtype=float)
    if t.ndim != 1 or not len(t) or not np.isfinite(t).all() or t[0] < 0 or np.any(np.diff(t) <= 0):
        raise ValueError("Times must be finite, nonnegative and strictly increasing")
    doses = list(doses)
    for dose in doses:
        dose.validate()
        if p.sc_only_apparent and dose.route != "sc":
            raise ValueError("Apparent SC parameters cannot be used for IV administration")
        if dose.route == "sc" and p.absorption <= 0:
            raise ValueError("SC administration requires an absorption rate")
    horizon = float(t[-1])
    boundaries = sorted(
        {0.0, horizon}
        | {d.day for d in doses if d.day <= horizon}
        | {
            d.day + d.duration_day
            for d in doses
            if d.route == "iv" and d.day + d.duration_day <= horizon
        }
    )
    return t, doses, boundaries


def simulate_pk(
    p: PKParameters,
    doses: Iterable[Dose],
    times: Sequence[float] | np.ndarray,
    tissue: TissueParameters | None = None,
    *,
    method: str = "DOP853",
    rtol: float = 1e-10,
    atol: float = 1e-10,
    balance_rtol: float = MASS_BALANCE_RTOL,
) -> pd.DataFrame:
    """Integrate every infusion boundary explicitly, including overlapping infusions.

    Arguments: ``times`` in days (finite, nonnegative, strictly increasing); doses in
    mg; ``rtol``/``atol`` are solver tolerances (atol in mg or ug/mL equivalents);
    ``balance_rtol`` is the relative mass-balance tolerance.

    Returns one row per requested time. Amount columns are mg, ``plasma`` is ug/mL,
    ``plasma_auc`` is ug*day/mL, local tissue columns are tissue-equivalent ug/mL
    (``free_auc``/``bound_auc`` in ug*day/mL). Elimination is reported per pathway:
    ``eliminated_linear_mg`` (CL x plasma AUC), ``eliminated_saturable_mg``
    (Michaelis-Menten) and ``sc_loss_mg`` (non-bioavailable SC fraction).

    Sampling convention. Plasma is continuous for both routes, so a sample at an
    infusion start time is the predose (trough) value and a sample at the infusion
    end is the peak. A sample at an SC injection time reports the post-injection
    depot; plasma there is still the predose value. Doses starting after the last
    requested time are ignored; an infusion still running at the last time is
    integrated up to it.

    Raises ``RuntimeError`` if any state falls below ``-NEGATIVE_STATE_TOLERANCE``
    or the systemic or local mass balance is violated; states are never clipped.
    """
    if tissue is not None:
        tissue.validate()
    t, doses, boundaries = _prepare(p, doses, times)
    y = np.zeros(14)
    output = np.empty((len(t), 14))
    written = np.zeros(len(t), dtype=bool)
    for index, start in enumerate(boundaries):
        for dose in doses:
            if dose.route == "sc" and abs(dose.day - start) < 1e-10:
                y[2] += dose.amount_mg
                y[5] += dose.amount_mg
        at_start = np.isclose(t, start, atol=1e-12, rtol=0)
        output[at_start] = y
        written[at_start] = True
        if index == len(boundaries) - 1:
            break
        end = boundaries[index + 1]
        rate = sum(
            d.amount_mg / d.duration_day
            for d in doses
            if d.route == "iv" and d.day <= start < d.day + d.duration_day
        )

        def rhs(_: float, state: np.ndarray, rate: float = rate) -> np.ndarray:
            central, peripheral, depot = state[:3]
            cp = central / p.central_volume
            cper = peripheral / p.peripheral_volume
            exchange = p.intercompartmental_clearance * (cp - cper)
            elimination = p.clearance * cp + p.vmax * cp / (p.km + cp)
            absorption = p.absorption * depot
            # One allocation per call; arithmetic is unchanged from the original
            # zeros-and-slice form, so results are bit-identical.
            if tissue is None:
                return np.array(
                    [
                        rate + p.bioavailability * absorption - elimination - exchange,
                        exchange,
                        -absorption,
                        elimination,
                        (1 - p.bioavailability) * absorption,
                        rate,
                        cp,
                        0.0,
                        0.0,
                        0.0,
                        0.0,
                        0.0,
                        0.0,
                        0.0,
                    ]
                )
            free, bound = state[7:9]
            influx = tissue.influx * cp
            binding = tissue.binding * free
            off = tissue.dissociation * bound
            exit_flux = tissue.exit * free
            internalisation = tissue.internalisation * bound
            return np.array(
                [
                    rate + p.bioavailability * absorption - elimination - exchange,
                    exchange,
                    -absorption,
                    elimination,
                    (1 - p.bioavailability) * absorption,
                    rate,
                    cp,
                    influx - binding + off - exit_flux,
                    binding - off - internalisation,
                    influx,
                    exit_flux,
                    internalisation,
                    free,
                    bound,
                ]
            )

        # The continuous interpolant is only built when a sample falls strictly
        # inside this segment; the step is then capped (see _step_cap).
        inside = (t > start) & (t < end)
        solution = solve_ivp(
            rhs,
            (start, end),
            y,
            method=method,
            rtol=rtol,
            atol=atol,
            dense_output=bool(inside.any()),
            max_step=_step_cap(t[inside], start, end),
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        if inside.any():
            output[inside] = solution.sol(t[inside]).T
            written[inside] = True
        y = solution.y[:, -1]
    _check_output(output, written)
    return _frame(output, t, p, tissue, balance_rtol)


def _step_cap(samples: np.ndarray, start: float, end: float) -> float:
    """Largest solver step (day) for a segment with interior samples.

    Interior values come from the continuous interpolant, whose error grows steeply
    with step size and is not controlled by rtol (about 1e-6 relative at the
    uncapped one-to-two-day steps these models allow). Capping the step at
    ``INTERPOLATION_STEP_CAP`` days, or the median sample spacing if smaller, keeps
    interpolated values within about 1e-10 relative of a tight-tolerance solve
    (tests/test_numerics.py). Segments without interior samples are not capped.
    """
    if not len(samples):
        return float(np.inf)
    spacing = float(np.median(np.diff(np.r_[start, samples, end])))
    return max(min(spacing, INTERPOLATION_STEP_CAP), (end - start) / 20000.0)


def _check_output(output: np.ndarray, written: np.ndarray) -> None:
    """Raise on incomplete, non-finite or negative integration output."""
    if not written.all() or not np.isfinite(output).all():
        raise RuntimeError("Incomplete or non-finite integration")
    if output.min() < -NEGATIVE_STATE_TOLERANCE:
        raise RuntimeError(
            f"Negative state {output.min():.3g} below -{NEGATIVE_STATE_TOLERANCE:g}; "
            "tighten tolerances or use a stiff method"
        )


STATE_COLUMNS = (
    "central_mg",
    "peripheral_mg",
    "depot_mg",
    "eliminated_mg",
    "sc_loss_mg",
    "administered_mg",
    "plasma_auc",
    "free",
    "bound",
    "local_input",
    "local_exit",
    "internalised",
    "free_auc",
    "bound_auc",
)


def _frame(
    output: np.ndarray,
    t: np.ndarray,
    p: PKParameters,
    tissue: TissueParameters | None,
    balance_rtol: float,
) -> pd.DataFrame:
    """Build the result table (derived columns and balance checks) from raw states."""
    frame = pd.DataFrame(output, columns=list(STATE_COLUMNS))
    frame.insert(0, "day", t)
    frame["plasma"] = frame.central_mg / p.central_volume
    frame["total"] = frame.free + frame.bound
    frame["systemic_balance_error_mg"] = (
        frame.central_mg
        + frame.peripheral_mg
        + frame.depot_mg
        + frame.eliminated_mg
        + frame.sc_loss_mg
        - frame.administered_mg
    )
    frame["local_balance_error"] = (
        frame.total + frame.local_exit + frame.internalised - frame.local_input
    )
    # Linear elimination is CL x integral(plasma); the remainder is the saturable pathway.
    frame["eliminated_linear_mg"] = p.clearance * frame.plasma_auc
    frame["eliminated_saturable_mg"] = frame.eliminated_mg - frame.eliminated_linear_mg
    scale = max(1.0, float(frame.administered_mg.max()))
    if frame.systemic_balance_error_mg.abs().max() > balance_rtol * scale:
        raise RuntimeError("Systemic mass balance violated beyond tolerance")
    if frame.local_balance_error.abs().max() > balance_rtol * max(
        1.0, float(frame.local_input.max())
    ):
        raise RuntimeError("Local tissue balance violated beyond tolerance")
    if tissue is not None:
        frame["biopsy"] = tissue.recovery * (
            tissue.blood_fraction * frame.plasma
            + (1 - tissue.blood_fraction) * (frame.free + tissue.bound_detection * frame.bound)
        )
    return frame


def simulate_pk_batch(
    p: PKParameters,
    doses: Iterable[Dose],
    times: Sequence[float] | np.ndarray,
    tissues: Sequence[TissueParameters],
    *,
    method: str = "DOP853",
    rtol: float = 1e-10,
    atol: float = 1e-10,
    balance_rtol: float = MASS_BALANCE_RTOL,
) -> list[pd.DataFrame]:
    """Solve one systemic PK system with many local tissue candidates in a single pass.

    Tissue is one-way coupled to plasma, so the systemic states are shared and the
    candidates' local states are stacked into one ODE system. Arguments, units,
    sampling convention and checks are those of ``simulate_pk``; the return value is
    one ``simulate_pk``-shaped table per element of ``tissues``.

    Step sizes are chosen for the stacked system, so each table agrees with the
    corresponding separate ``simulate_pk`` call to solver tolerance at the final
    time (tested to 1e-8 relative) and to interpolant accuracy at interior samples
    (tested to 1e-5 relative), not bit for bit.
    """
    tissues = list(tissues)
    if not tissues:
        raise ValueError("At least one tissue parameter set is required")
    for tissue in tissues:
        tissue.validate()
    t, doses, boundaries = _prepare(p, doses, times)
    count = len(tissues)
    k_in = np.array([x.influx for x in tissues])
    k_exit = np.array([x.exit for x in tissues])
    k_on = np.array([x.binding for x in tissues])
    k_off = np.array([x.dissociation for x in tissues])
    k_int = np.array([x.internalisation for x in tissues])
    size = 7 + 7 * count
    y = np.zeros(size)
    output = np.empty((len(t), size))
    written = np.zeros(len(t), dtype=bool)
    for index, start in enumerate(boundaries):
        for dose in doses:
            if dose.route == "sc" and abs(dose.day - start) < 1e-10:
                y[2] += dose.amount_mg
                y[5] += dose.amount_mg
        at_start = np.isclose(t, start, atol=1e-12, rtol=0)
        output[at_start] = y
        written[at_start] = True
        if index == len(boundaries) - 1:
            break
        end = boundaries[index + 1]
        rate = sum(
            d.amount_mg / d.duration_day
            for d in doses
            if d.route == "iv" and d.day <= start < d.day + d.duration_day
        )

        def rhs(_: float, state: np.ndarray, rate: float = rate) -> np.ndarray:
            central, peripheral, depot = state[:3]
            cp = central / p.central_volume
            cper = peripheral / p.peripheral_volume
            exchange = p.intercompartmental_clearance * (cp - cper)
            elimination = p.clearance * cp + p.vmax * cp / (p.km + cp)
            absorption = p.absorption * depot
            dy = np.empty(size)
            dy[:7] = (
                rate + p.bioavailability * absorption - elimination - exchange,
                exchange,
                -absorption,
                elimination,
                (1 - p.bioavailability) * absorption,
                rate,
                cp,
            )
            local = state[7:].reshape(7, count)
            free, bound = local[0], local[1]
            influx = k_in * cp
            binding = k_on * free
            off = k_off * bound
            exit_flux = k_exit * free
            internalisation = k_int * bound
            block = dy[7:].reshape(7, count)
            block[0] = influx - binding + off - exit_flux
            block[1] = binding - off - internalisation
            block[2] = influx
            block[3] = exit_flux
            block[4] = internalisation
            block[5] = free
            block[6] = bound
            return dy

        inside = (t > start) & (t < end)
        solution = solve_ivp(
            rhs,
            (start, end),
            y,
            method=method,
            rtol=rtol,
            atol=atol,
            dense_output=bool(inside.any()),
            max_step=_step_cap(t[inside], start, end),
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        if inside.any():
            output[inside] = solution.sol(t[inside]).T
            written[inside] = True
        y = solution.y[:, -1]
    _check_output(output, written)
    local_states = output[:, 7:].reshape(len(t), 7, count)
    return [
        _frame(np.hstack([output[:, :7], local_states[:, :, i]]), t, p, tissue, balance_rtol)
        for i, tissue in enumerate(tissues)
    ]
