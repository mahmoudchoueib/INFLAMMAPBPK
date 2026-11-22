"""Nested mechanistic "ground-truth" models for virtual ASUC patients (synthetic).

Hierarchy (each level switches one mechanism on; see docs/asuc/protocol.md):

* M0  linear two-compartment model;
* M1  + serum TNF binding (quasi-steady state);
* M2  + colon tissue compartment with target binding (quasi-steady state);
* M3  + faecal loss from serum (bleeding) and from free tissue drug (shedding);
* M4  + inflammation state I(t) scaling leak, tissue TNF production and
        proteolytic clearance, falling as tissue TNF is neutralised;
* M5  + FcRn-dependent proteolysis with endogenous IgG competing (Kim 2007) and
        enteric protein loss of whole serum into the lumen (protocol M5 addendum).

Internal units: drug amounts nmol, concentrations nmol/L, volumes L, clearances
L/day, rates 1/day, time day. Reported drug concentrations are ug/mL and doses mg.
A mechanism is off when its governing parameter is zero, so the models are nested
exactly. Every elimination pathway has its own cumulative state and the mass
balance is checked on every simulation; states are never clipped.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, fields, replace
from types import SimpleNamespace
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

from inflammappbpk.asuc.estimators import oracle_clearance
from inflammappbpk.asuc.parameters import value
from inflammappbpk.units import mg_to_nmol

MODEL_IDS = ("M0", "M1", "M2", "M3", "M4", "M5")
PATHWAYS = (
    "proteolysis",
    "serum_target",
    "tissue_target",
    "faecal_serum",
    "faecal_tissue",
    "enteric_protein_loss",
)
_STATES = (
    "central",
    "peripheral",
    "serum_target_total",
    "tissue",
    "tissue_target_total",
    "inflammation",
    *("eliminated_" + name for name in PATHWAYS[:-1]),
    "serum_auc",
    "dose_in",
    # Last, and integrated only when present: an always-zero extra state would change
    # the solver's error norm and so the M0-M4 results.
    "eliminated_" + PATHWAYS[-1],
)
_N = len(_STATES)
_IDX = {name: i for i, name in enumerate(_STATES)}
#: Relative mass-balance tolerance and most negative tolerated drug state (nmol).
MASS_BALANCE_RTOL = 1e-6
NEGATIVE_TOLERANCE = 1e-6


@dataclass(frozen=True)
class TruthParameters:
    """Per-patient parameters of the truth model; scalars or arrays of shape (P,).

    Linear disposition: ``cl`` proteolytic clearance (L/day) at baseline
    inflammation, ``v1`` central and ``v2`` peripheral volume (L), ``q``
    intercompartmental clearance (L/day).
    Serum target (M1): ``rc0`` baseline (nmol/L; 0 switches it off), ``kss_c``
    (nmol/L), ``kint_c`` complex elimination and ``kdeg_c`` target turnover (1/day).
    Colon tissue (M2): ``qt`` distributional clearance (L/day; 0 switches the
    tissue off), ``vt`` interstitial volume (L), ``kp`` steady-state free
    tissue:serum ratio, ``rt0`` (nmol/L), ``kss_t`` (nmol/L), ``kint_t`` and
    ``kdeg_t`` (1/day).
    Faecal loss (M3): ``cl_bleed`` serum cleared into the lumen (L/day) and
    ``k_shed`` shedding of free tissue drug (1/day), both at baseline inflammation.
    Inflammation (M4): ``k_infl`` response rate (1/day; 0 holds I = 1), ``f_tnf``
    TNF-driven fraction, ``theta_cl`` effect on proteolysis, ``phi_tnf`` feedback
    on tissue TNF production.
    FcRn and protein loss (M5): ``fcrn_pmax`` fraction of endocytosed drug rescued
    at zero FcRn load (0 switches FcRn off), ``fcrn_km`` in vivo FcRn Km (nmol/L),
    ``igg`` endogenous IgG and ``igg_ref`` the IgG at which the FcRn multiplier is
    1 (nmol/L), ``cl_ple`` enteric protein loss of whole serum (L/day) at baseline
    inflammation.
    """

    cl: np.ndarray | float
    v1: np.ndarray | float
    v2: np.ndarray | float
    q: np.ndarray | float
    rc0: np.ndarray | float = 0.0
    kss_c: np.ndarray | float = 13.6
    kint_c: np.ndarray | float = 0.984
    kdeg_c: np.ndarray | float = 5.12
    qt: np.ndarray | float = 0.0
    vt: np.ndarray | float = 0.4
    kp: np.ndarray | float = 0.3
    rt0: np.ndarray | float = 0.0
    kss_t: np.ndarray | float = 0.49
    kint_t: np.ndarray | float = 0.0079
    kdeg_t: np.ndarray | float = 1.0
    cl_bleed: np.ndarray | float = 0.0
    k_shed: np.ndarray | float = 0.0
    k_infl: np.ndarray | float = 0.0
    f_tnf: np.ndarray | float = 0.0
    theta_cl: np.ndarray | float = 0.0
    phi_tnf: np.ndarray | float = 0.0
    fcrn_pmax: np.ndarray | float = 0.0
    fcrn_km: np.ndarray | float = 140000.0
    igg: np.ndarray | float = 80700.0
    igg_ref: np.ndarray | float = 80700.0
    cl_ple: np.ndarray | float = 0.0

    def broadcast(self) -> tuple[dict[str, np.ndarray], int]:
        """Every field as a float array of common shape (P,), and the patient count P."""
        arrays = np.broadcast_arrays(
            *(np.atleast_1d(np.asarray(getattr(self, f.name), dtype=float)) for f in fields(self))
        )
        named = {f.name: a.copy() for f, a in zip(fields(self), arrays, strict=True)}
        return named, int(arrays[0].shape[0])

    def validate(self) -> None:
        """Raise ``ValueError`` on non-finite, negative or out-of-range parameters."""
        for f in fields(self):
            data = np.asarray(getattr(self, f.name), dtype=float)
            if not np.isfinite(data).all() or (data < 0).any():
                raise ValueError(f"{f.name} must be finite and nonnegative")
        for name in ("v1", "v2", "vt", "kp", "kss_c", "kss_t", "fcrn_km", "igg_ref"):
            if (np.asarray(getattr(self, name)) <= 0).any():
                raise ValueError(f"{name} must be positive")
        for name in ("f_tnf", "phi_tnf", "fcrn_pmax"):
            if (np.asarray(getattr(self, name)) > 1).any():
                raise ValueError(f"{name} must lie in [0, 1]")
        active = np.asarray(self.rc0) > 0
        if (active & (np.asarray(self.kdeg_c) <= 0)).any():
            raise ValueError("kdeg_c must be positive where the serum target is present")
        active = (np.asarray(self.rt0) > 0) & (np.asarray(self.qt) > 0)
        if (active & (np.asarray(self.kdeg_t) <= 0)).any():
            raise ValueError("kdeg_t must be positive where the tissue target is present")


def restrict_to_model(parameters: TruthParameters, model_id: str) -> TruthParameters:
    """Switch off every mechanism above ``model_id`` in the hierarchy."""
    if model_id not in MODEL_IDS:
        raise ValueError(f"Unknown model {model_id!r}; expected one of {MODEL_IDS}")
    level = MODEL_IDS.index(model_id)
    changes: dict[str, float] = {}
    if level < 1:
        changes["rc0"] = 0.0
    if level < 2:
        changes.update(qt=0.0, rt0=0.0)
    if level < 3:
        changes.update(cl_bleed=0.0, k_shed=0.0)
    if level < 4:
        changes.update(k_infl=0.0, f_tnf=0.0, theta_cl=0.0, phi_tnf=0.0)
    if level < 5:
        changes.update(fcrn_pmax=0.0, cl_ple=0.0)
    return replace(parameters, **changes)


@dataclass(frozen=True)
class TruthResult:
    """Simulation output at the requested times; arrays have shape (P, T).

    ``serum`` total central concentration and ``tissue_free`` free colon
    interstitial concentration (ug/mL); ``tissue_target_free_ratio`` free tissue
    target relative to baseline; ``inflammation`` I(t) (1 at baseline);
    ``eliminated`` cumulative amount per pathway (mg); ``serum_auc`` cumulative
    serum AUC (ug*day/mL); ``dose_in`` cumulative dose delivered (mg);
    ``amounts`` drug in central, peripheral and tissue compartments (mg).
    """

    times: np.ndarray
    serum: np.ndarray
    serum_free: np.ndarray
    tissue_free: np.ndarray
    tissue_target_free_ratio: np.ndarray
    inflammation: np.ndarray
    eliminated: dict[str, np.ndarray]
    serum_auc: np.ndarray
    dose_in: np.ndarray
    amounts: dict[str, np.ndarray]

    def index(self, time: float) -> int:
        """Column index of a requested time (day); an error if it was not requested."""
        position = int(np.argmin(np.abs(self.times - time)))
        if abs(self.times[position] - time) > 1e-9:
            raise KeyError(f"time {time} was not requested")
        return position

    def oracle_clearance(self, start: float, end: float) -> dict[str, np.ndarray]:
        """True time-averaged clearance (L/day) per pathway over [start, end] (days)."""
        a, b = self.index(start), self.index(end)
        return oracle_clearance(
            {name: data[:, a] for name, data in self.eliminated.items()},
            {name: data[:, b] for name, data in self.eliminated.items()},
            self.serum_auc[:, a],
            self.serum_auc[:, b],
        )

    def faecal_shed(self, time: float, window: float = 1.0) -> np.ndarray:
        """Intact drug entering the lumen over the ``window`` days before ``time`` (mg)."""
        a, b = self.index(time - window), self.index(time)
        total = (
            self.eliminated["faecal_serum"]
            + self.eliminated["faecal_tissue"]
            + self.eliminated["enteric_protein_loss"]
        )
        result: np.ndarray = total[:, b] - total[:, a]
        return result


def _free(total: np.ndarray, target: np.ndarray, kss: np.ndarray) -> np.ndarray:
    """Quasi-steady-state free drug concentration (same unit as the arguments)."""
    difference = total - target - kss
    result: np.ndarray = 0.5 * (difference + np.sqrt(difference * difference + 4.0 * kss * total))
    return result


def simulate(
    parameters: TruthParameters,
    dose_times: Sequence[float] | np.ndarray,
    dose_mg: np.ndarray,
    sample_times: Sequence[float] | np.ndarray,
    *,
    infusion_day: float | None = None,
    method: str = "DOP853",
    rtol: float = 1e-8,
    atol: float = 1e-11,
) -> TruthResult:
    """Simulate P virtual patients and report states exactly at ``sample_times``.

    ``dose_times`` (D,) infusion start times (day); ``dose_mg`` (D,) or (P, D)
    amounts in mg (zeros allowed, for patient-specific schedules);
    ``sample_times`` (T,) strictly increasing days >= 0; ``infusion_day`` infusion
    duration in days (default: the value recorded as ASUC_INFUSION).

    Integration stops at every dose boundary and every requested time, so reported
    values are solver step values, not interpolations. A sample at an infusion
    start is the pre-dose value. Raises ``RuntimeError`` if the solver fails, a
    drug state is negative beyond tolerance, or mass balance is violated.
    """
    parameters.validate()
    arrays, patients = parameters.broadcast()
    p: Any = SimpleNamespace(**arrays)
    duration = value("ASUC_INFUSION") if infusion_day is None else float(infusion_day)
    if duration <= 0:
        raise ValueError("Infusion duration (day) must be positive")
    starts = np.asarray(dose_times, dtype=float)
    times = np.asarray(sample_times, dtype=float)
    if times.ndim != 1 or not len(times) or times[0] < 0 or np.any(np.diff(times) <= 0):
        raise ValueError("Sample times must be nonnegative and strictly increasing")
    if np.any(starts < 0):
        raise ValueError("Dose times must be nonnegative")
    molar = mg_to_nmol(1.0, value("ASUC_MW_IFX"))
    doses = np.broadcast_to(np.asarray(dose_mg, dtype=float), (patients, starts.shape[0])) * molar
    if np.any(doses < 0):
        raise ValueError("Dose amounts must be nonnegative")

    ksyn_c = p.kdeg_c * p.rc0
    ksyn_t = p.kdeg_t * p.rt0
    has_target = p.rt0 > 0
    baseline_target = np.where(has_target, p.rt0, 1.0)
    # Loop-invariant factors, hoisted without changing the order of any operation.
    cl_scale = 1.0 + p.theta_cl
    kint_v1, kint_vt = p.kint_c * p.v1, p.kint_t * p.vt
    one_minus_phi, one_minus_f = 1.0 - p.phi_tnf, 1.0 - p.f_tnf
    fcrn_ref = 1.0 - p.fcrn_pmax / (1.0 + p.igg_ref / p.fcrn_km)
    enteric = bool((p.cl_ple > 0).any())
    n_states = _N if enteric else _N - 1

    def derived(y: np.ndarray) -> tuple[np.ndarray, ...]:
        c_total = y[_IDX["central"]] / p.v1
        c_free = _free(c_total, y[_IDX["serum_target_total"]], p.kss_c)
        t_total = y[_IDX["tissue"]] / p.vt
        t_free = _free(t_total, y[_IDX["tissue_target_total"]], p.kss_t)
        target_free = y[_IDX["tissue_target_total"]] - (t_total - t_free)
        return c_total, c_free, t_total, t_free, target_free

    def rhs(_: float, flat: np.ndarray, rate: np.ndarray) -> np.ndarray:
        y = flat.reshape(n_states, patients)
        c_total, c_free, t_total, t_free, target_free = derived(y)
        inflammation = y[_IDX["inflammation"]]
        d = np.zeros_like(y)
        to_peripheral = p.q * (c_free - y[_IDX["peripheral"]] / p.v2)
        to_tissue = p.qt * (c_free - t_free / p.kp)
        # Kim 2007 eq. 3 with infliximab competing like endogenous IgG; exactly 1 if pmax = 0.
        fcrn = (1.0 - p.fcrn_pmax / (1.0 + (p.igg + c_free) / p.fcrn_km)) / fcrn_ref
        proteolysis = p.cl * (1.0 + p.theta_cl * inflammation) / cl_scale * c_free * fcrn
        serum_complex = c_total - c_free
        tissue_complex = t_total - t_free
        serum_target = kint_v1 * serum_complex
        tissue_target = kint_vt * tissue_complex
        faecal_serum = p.cl_bleed * inflammation * c_total
        faecal_tissue = p.k_shed * inflammation * t_free * p.vt
        d[_IDX["central"]] = (
            rate - to_peripheral - to_tissue - proteolysis - serum_target - faecal_serum
        )
        d[_IDX["peripheral"]] = to_peripheral
        d[_IDX["tissue"]] = to_tissue - tissue_target - faecal_tissue
        serum_target_free = y[_IDX["serum_target_total"]] - serum_complex
        d[_IDX["serum_target_total"]] = (
            ksyn_c - p.kdeg_c * serum_target_free - p.kint_c * serum_complex
        )
        d[_IDX["tissue_target_total"]] = (
            ksyn_t * (one_minus_phi + p.phi_tnf * inflammation)
            - p.kdeg_t * target_free
            - p.kint_t * tissue_complex
        )
        goal = one_minus_f + p.f_tnf * np.where(has_target, target_free / baseline_target, 1.0)
        d[_IDX["inflammation"]] = p.k_infl * (goal - inflammation)
        d[_IDX["eliminated_proteolysis"]] = proteolysis
        d[_IDX["eliminated_serum_target"]] = serum_target
        d[_IDX["eliminated_tissue_target"]] = tissue_target
        d[_IDX["eliminated_faecal_serum"]] = faecal_serum
        d[_IDX["eliminated_faecal_tissue"]] = faecal_tissue
        d[_IDX["serum_auc"]] = c_total
        d[_IDX["dose_in"]] = rate
        if enteric:
            protein_loss = p.cl_ple * inflammation * c_total
            d[_IDX["central"]] -= protein_loss
            d[_IDX["eliminated_enteric_protein_loss"]] = protein_loss
        return d.ravel()

    y = np.zeros((n_states, patients))
    y[_IDX["serum_target_total"]] = p.rc0
    y[_IDX["tissue_target_total"]] = p.rt0
    y[_IDX["inflammation"]] = 1.0
    horizon = float(times[-1])
    ends = starts + duration
    boundaries = np.unique(
        np.r_[0.0, times, starts[starts <= horizon], ends[ends <= horizon], horizon]
    )
    output = np.empty((len(times), n_states, patients))
    flat = y.ravel()
    for index, start in enumerate(boundaries):
        at_start = np.isclose(times, start, atol=1e-12, rtol=0)
        if at_start.any():
            output[at_start] = flat.reshape(n_states, patients)
        if index == len(boundaries) - 1:
            break
        end = boundaries[index + 1]
        active = (starts <= start + 1e-12) & (start < ends - 1e-12)
        rate = (doses[:, active] / duration).sum(axis=1)
        solution = solve_ivp(
            rhs, (start, end), flat, method=method, rtol=rtol, atol=atol, args=(rate,)
        )
        if not solution.success:
            raise RuntimeError(solution.message)
        flat = solution.y[:, -1]

    states = np.moveaxis(output, 0, -1)  # (state, patient, time)
    if not enteric:
        states = np.concatenate([states, np.zeros((1, *states.shape[1:]))])
    if not np.isfinite(states).all():
        raise RuntimeError("Non-finite truth-model state")
    drug = states[[_IDX["central"], _IDX["peripheral"], _IDX["tissue"]]]
    if drug.min() < -NEGATIVE_TOLERANCE:
        raise RuntimeError(f"Negative drug amount {drug.min():.3g} nmol; tighten tolerances")
    eliminated = np.stack([states[_IDX["eliminated_" + name]] for name in PATHWAYS])
    balance = drug.sum(axis=0) + eliminated.sum(axis=0) - states[_IDX["dose_in"]]
    scale = np.maximum(states[_IDX["dose_in"]].max(), 1.0)
    if np.abs(balance).max() > MASS_BALANCE_RTOL * scale:
        raise RuntimeError("Truth-model mass balance violated beyond tolerance")

    c_total = states[_IDX["central"]] / p.v1[:, None]
    c_free = _free(c_total, states[_IDX["serum_target_total"]], p.kss_c[:, None])
    t_total = states[_IDX["tissue"]] / p.vt[:, None]
    t_free = _free(t_total, states[_IDX["tissue_target_total"]], p.kss_t[:, None])
    target_free = states[_IDX["tissue_target_total"]] - (t_total - t_free)
    ratio = np.where(p.rt0[:, None] > 0, target_free / baseline_target[:, None], 1.0)
    return TruthResult(
        times=times,
        serum=c_total / molar,
        serum_free=c_free / molar,
        tissue_free=t_free / molar,
        tissue_target_free_ratio=ratio,
        inflammation=states[_IDX["inflammation"]],
        eliminated={name: eliminated[i] / molar for i, name in enumerate(PATHWAYS)},
        serum_auc=states[_IDX["serum_auc"]] / molar,
        dose_in=states[_IDX["dose_in"]] / molar,
        amounts={
            "central": states[_IDX["central"]] / molar,
            "peripheral": states[_IDX["peripheral"]] / molar,
            "tissue": states[_IDX["tissue"]] / molar,
        },
    )
