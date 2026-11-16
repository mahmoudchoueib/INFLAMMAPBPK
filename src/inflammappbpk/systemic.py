"""Event-aware systemic PK and one-way local tissue research models.

Amounts are mg, volumes L, time days; mg/L equals ug/mL. Local tissue states
are concentration equivalents and do not feed back into systemic mass balance.
"""

import json
from dataclasses import asdict, dataclass

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from inflammappbpk.paths import project_root
from inflammappbpk.tissue_exposure import TissueParameters


@dataclass(frozen=True)
class PKParameters:
    clearance: float
    central_volume: float
    peripheral_volume: float
    intercompartmental_clearance: float
    absorption: float = 0.0
    bioavailability: float = 1.0
    vmax: float = 0.0
    km: float = 1.0
    sc_only_apparent: bool = False

    def validate(self):
        values = [v for k, v in asdict(self).items() if k != "sc_only_apparent"]
        if not np.isfinite(values).all() or min(values) < 0:
            raise ValueError("PK parameters must be finite and nonnegative")
        if min(self.central_volume, self.peripheral_volume, self.km) <= 0:
            raise ValueError("Volumes and Km must be positive")
        if not 0 < self.bioavailability <= 1:
            raise ValueError("Bioavailability must be in (0, 1]")


@dataclass(frozen=True)
class Dose:
    day: float
    amount_mg: float
    route: str = "iv"
    duration_day: float = 0.5 / 24

    def validate(self):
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


def registry():
    return json.loads((project_root() / "data/metadata/systemic_models.json").read_text("utf-8"))


def model_parameters(name):
    spec = registry()[name]
    return PKParameters(**spec["parameters"])


def default_schedule(name, horizon=168):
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


def simulate_pk(
    p: PKParameters,
    doses,
    times,
    tissue: TissueParameters | None = None,
    *,
    method="DOP853",
    rtol=1e-10,
    atol=1e-10,
):
    """Integrate every infusion boundary explicitly, including overlapping infusions.

    Requested points at SC events use the post-injection depot. Plasma is continuous
    for the supported routes, so trough samples at infusion starts remain predose.
    """
    p.validate()
    if tissue is not None:
        tissue.validate()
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

        def rhs(_, state):
            central, peripheral, depot = state[:3]
            cp = max(central, 0.0) / p.central_volume
            cper = max(peripheral, 0.0) / p.peripheral_volume
            exchange = p.intercompartmental_clearance * (cp - cper)
            elimination = p.clearance * cp + p.vmax * cp / (p.km + cp)
            absorption = p.absorption * max(depot, 0.0)
            dy = np.zeros(14)
            dy[:7] = [
                rate + p.bioavailability * absorption - elimination - exchange,
                exchange,
                -absorption,
                elimination,
                (1 - p.bioavailability) * absorption,
                rate,
                cp,
            ]
            if tissue is not None:
                free, bound = state[7:9]
                influx = tissue.influx * cp
                binding = tissue.binding * free
                off = tissue.dissociation * bound
                exit_flux = tissue.exit * free
                internalisation = tissue.internalisation * bound
                dy[7:] = [
                    influx - binding + off - exit_flux,
                    binding - off - internalisation,
                    influx,
                    exit_flux,
                    internalisation,
                    free,
                    bound,
                ]
            return dy

        solution = solve_ivp(
            rhs, (start, end), y, method=method, rtol=rtol, atol=atol, dense_output=True
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        inside = (t > start) & (t < end)
        if inside.any():
            output[inside] = solution.sol(t[inside]).T
            written[inside] = True
        y = solution.y[:, -1]
    if not written.all() or not np.isfinite(output).all() or output.min() < -1e-6:
        raise RuntimeError("Incomplete or nonphysical integration")
    frame = pd.DataFrame(
        output,
        columns=[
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
        ],
    )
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
    if tissue is not None:
        frame["biopsy"] = tissue.recovery * (
            tissue.blood_fraction * frame.plasma
            + (1 - tissue.blood_fraction) * (frame.free + tissue.bound_detection * frame.bound)
        )
    return frame
