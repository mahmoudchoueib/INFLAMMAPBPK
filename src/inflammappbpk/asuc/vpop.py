"""Virtual ASUC populations: covariates, per-patient parameters and virtual trials.

Synthetic throughout. Covariate distributions follow the aggregate cohort
description of PREDICT-UC (targets C01-C04); they are sampled independently
because no joint distribution is published (an assumption).
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass, replace

import numpy as np
from scipy.stats import norm, truncnorm

from inflammappbpk.asuc.estimators import (
    EstimatorConfig,
    estimate_windows,
    estimator_v1,
    predose_clearance,
)
from inflammappbpk.asuc.observations import faecal_supernatant, observe_serum
from inflammappbpk.asuc.parameters import bounds, value
from inflammappbpk.asuc.truth_models import (
    MODEL_IDS,
    TruthParameters,
    TruthResult,
    restrict_to_model,
    simulate,
)

#: Cohort description (Li Wai Suen 2026, Table 1 p.122).
WEIGHT_MEAN, WEIGHT_SD = 74.6, 17.8
MALE_FRACTION = 0.54
ALBUMIN_MEAN, ALBUMIN_SD = 27.1, 5.4
CRP_MEDIAN, CRP_Q1, CRP_Q3 = 20.6, 5.7, 44.0
#: Truncation limits (assumed) for sampled weight (kg) and albumin (g/L).
WEIGHT_LIMITS, ALBUMIN_LIMITS = (40.0, 150.0), (12.0, 45.0)
#: Initial non-responders given a salvage dose: 50/135; second dose 10 mg/kg in 34 of
#: 49 and 5 mg/kg in 15 of 49 (Li Wai Suen 2026, p.121 and p.126).
SALVAGE_FRACTION = 50 / 135
SALVAGE_HIGH_DOSE_FRACTION = 34 / 49
#: Assumed day of the salvage dose (reported only as "between days 3-5").
SALVAGE_DAY = 4.0
#: Nominal sampling days after the first infusion start, taken as exact (assumed).
SAMPLE_DAYS = (1.0, 3.0, 5.0, 7.0)

#: Population-level parameters: name -> (parameter id, sampling scale, first model using it).
HYPERPARAMETERS: dict[str, tuple[str, str, str]] = {
    "cl_median": ("ASUC_TRUE_CL", "log", "M0"),
    "v1_scale": ("ASUC_TRUE_V1_SCALE", "linear", "M0"),
    "v2": ("ASUC_TRUE_V2", "linear", "M0"),
    "q": ("ASUC_TRUE_Q", "log", "M0"),
    "qt": ("ASUC_QT", "log", "M2"),
    "kp": ("ASUC_KP", "linear", "M2"),
    "rt0": ("ASUC_RT0", "log", "M2"),
    "kss_t": ("ASUC_KSS_T", "log", "M2"),
    "kint_t": ("ASUC_KINT_T", "log", "M2"),
    "kdeg_t": ("ASUC_KDEG_T", "log", "M2"),
    "cl_bleed": ("ASUC_CL_BLEED", "log", "M3"),
    "k_shed": ("ASUC_K_SHED", "log", "M3"),
    "leak_iiv": ("ASUC_LEAK_IIV", "linear", "M3"),
    "stool_water": ("ASUC_STOOL_WATER", "linear", "M3"),
    "recovery": ("ASUC_FAECAL_RECOVERY", "log", "M3"),
    "k_infl": ("ASUC_K_INFL", "log", "M4"),
    "f_tnf": ("ASUC_F_TNF", "linear", "M4"),
    "theta_cl": ("ASUC_THETA_CL", "linear", "M4"),
    "phi_tnf": ("ASUC_PHI_TNF", "linear", "M4"),
    "fcrn_km": ("ASUC_FCRN_KM", "log", "M5"),
    "fcrn_pmax": ("ASUC_FCRN_PMAX", "linear", "M5"),
    "alb_synth": ("ASUC_ALB_SYNTH", "linear", "M5"),
}


def hyperparameter_names(model_id: str) -> list[str]:
    """Population-level parameters that are free in ``model_id``."""
    level = MODEL_IDS.index(model_id)
    return [n for n, (_, _, first) in HYPERPARAMETERS.items() if MODEL_IDS.index(first) <= level]


def default_hyperparameters() -> dict[str, float]:
    """Central values of every population-level parameter (data/asuc/parameters.csv)."""
    return {name: value(pid) for name, (pid, _, _) in HYPERPARAMETERS.items()}


def sample_prior(model_id: str, draws: int, rng: np.random.Generator) -> dict[str, np.ndarray]:
    """Independent uniform or log-uniform draws over each parameter's recorded range.

    Parameters not free in ``model_id`` are returned at their central value so
    that the result always holds every hyperparameter, each of shape (draws,).
    """
    free = set(hyperparameter_names(model_id))
    sample: dict[str, np.ndarray] = {}
    for name, (pid, scale, _) in HYPERPARAMETERS.items():
        if name not in free:
            sample[name] = np.full(draws, value(pid))
            continue
        low, high = bounds(pid)
        u = rng.uniform(size=draws)
        sample[name] = (
            np.exp(np.log(low) + u * (np.log(high) - np.log(low)))
            if scale == "log"
            else low + u * (high - low)
        )
    return sample


def protein_loss_state(
    albumin: np.ndarray,
    weight: np.ndarray,
    fcrn_km: np.ndarray | float,
    fcrn_pmax: np.ndarray | float,
    alb_synth: np.ndarray | float,
) -> tuple[np.ndarray, np.ndarray]:
    """Enteric protein clearance (L/day) and endogenous IgG (umol/L) implied by albumin (M5).

    Albumin (g/L) is taken at steady state between synthesis (``alb_synth`` x the
    healthy rate) and FcRn-dependent catabolism plus enteric loss (Kim 2007 eq. 1-3,
    Table 1); the loss clearance that closes the balance is floored at 0. IgG is the
    steady state of healthy IgG synthesis against FcRn-dependent catabolism (Km
    ``fcrn_km`` umol/L, rescued fraction ``fcrn_pmax``) plus the same loss.
    """
    alb = np.asarray(albumin, dtype=float) / value("ASUC_ALB_MW") * 1000.0  # g/L -> umol/L
    kint_a, v1_a = value("ASUC_KIM_ALB_KINT"), value("ASUC_KIM_ALB_V1")
    jmax_a, km_a, alb_h = (
        value("ASUC_KIM_ALB_JMAX"),
        value("ASUC_KIM_ALB_KM"),
        value("ASUC_KIM_ALB_REF"),
    )

    def albumin_catabolism(c: np.ndarray | float) -> np.ndarray:  # L/day/kg
        result: np.ndarray = np.asarray(kint_a * v1_a - jmax_a / (km_a + c))
        return result

    synthesis = alb_synth * albumin_catabolism(alb_h) * alb_h  # umol/day/kg
    loss = np.maximum(synthesis / alb - albumin_catabolism(alb), 0.0)  # L/day/kg
    uptake = value("ASUC_KIM_IGG_KINT") * value("ASUC_KIM_IGG_V1")
    jmax = np.asarray(fcrn_pmax) * uptake * fcrn_km
    igg_h = value("ASUC_KIM_IGG_REF")
    production = (uptake - jmax / (fcrn_km + igg_h)) * igg_h
    # (uptake + loss) G (Km + G) - Jmax G - production (Km + G) = 0, positive root.
    a = uptake + loss
    b = a * fcrn_km - jmax - production
    igg = (-b + np.sqrt(b * b + 4.0 * a * production * fcrn_km)) / (2.0 * a)
    return loss * np.asarray(weight, dtype=float), igg


@dataclass(frozen=True)
class Covariates:
    """Per-patient covariates: weight (kg), female (bool), albumin (g/L), CRP (mg/L)."""

    weight: np.ndarray
    female: np.ndarray
    albumin: np.ndarray
    crp: np.ndarray

    def __len__(self) -> int:
        return int(self.weight.shape[0])


def typical_covariates(n: int) -> Covariates:
    """``n`` identical typical patients: mean weight and albumin, median CRP, male."""
    return Covariates(
        weight=np.full(n, WEIGHT_MEAN),
        female=np.zeros(n, dtype=bool),
        albumin=np.full(n, ALBUMIN_MEAN),
        crp=np.full(n, CRP_MEDIAN),
    )


def sample_covariates(n: int, rng: np.random.Generator) -> Covariates:
    """Draw ``n`` virtual patients' covariates from the published cohort summaries."""

    def truncated(mean: float, sd: float, limits: tuple[float, float]) -> np.ndarray:
        a, b = (limits[0] - mean) / sd, (limits[1] - mean) / sd
        result: np.ndarray = truncnorm.rvs(a, b, loc=mean, scale=sd, size=n, random_state=rng)
        return result

    log_sd = (np.log(CRP_Q3) - np.log(CRP_Q1)) / (2.0 * norm.ppf(0.75))
    return Covariates(
        weight=truncated(WEIGHT_MEAN, WEIGHT_SD, WEIGHT_LIMITS),
        female=rng.uniform(size=n) >= MALE_FRACTION,
        albumin=truncated(ALBUMIN_MEAN, ALBUMIN_SD, ALBUMIN_LIMITS),
        crp=np.exp(rng.normal(np.log(CRP_MEDIAN), log_sd, n)),
    )


def draw_patients(
    model_id: str,
    hyper: Mapping[str, np.ndarray | float],
    covariates: Covariates,
    rng: np.random.Generator,
    *,
    albumin_exponent: float = 0.0,
    female_cl_factor: float = 1.0,
    variability: bool = True,
) -> TruthParameters:
    """Per-patient truth parameters for a population described by ``hyper``.

    ``hyper`` values are scalars or arrays of shape (P,) aligned with the patients
    (so that several populations can be stacked in one simulation). True clearance
    is ``cl_median x (albumin/27.1)^-albumin_exponent x female_cl_factor^female``
    with log-normal variability (Fasanmade CV); true V1 is the estimator's
    weight-and-sex formula x ``v1_scale`` with log-normal variability (assumed to
    share the estimator's covariate form); leak parameters share one log-normal
    patient factor. ``variability=False`` returns typical patients.
    """
    n = len(covariates)

    def eta(sd: np.ndarray | float) -> np.ndarray:
        result: np.ndarray = rng.normal(0.0, 1.0, n) * sd if variability else np.zeros(n)
        return result

    h = {k: np.broadcast_to(np.asarray(v, dtype=float), (n,)) for k, v in hyper.items()}
    cl = (
        h["cl_median"]
        * (covariates.albumin / ALBUMIN_MEAN) ** (-albumin_exponent)
        * female_cl_factor ** covariates.female.astype(float)
        * np.exp(eta(value("ASUC_FAS_IIV_CL")))
    )
    v1 = (
        h["v1_scale"]
        * estimator_v1(covariates.weight, covariates.female)
        * np.exp(eta(value("ASUC_FAS_IIV_V1")))
    )
    v2 = h["v2"] * np.exp(eta(value("ASUC_IIV_V2")))
    leak = np.exp(eta(h["leak_iiv"]))
    f_tnf = np.clip(h["f_tnf"] + (rng.uniform(-0.3, 0.3, n) if variability else 0.0), 0.0, 1.0)
    parameters = TruthParameters(
        cl=cl,
        v1=v1,
        v2=v2,
        q=h["q"],
        rc0=value("ASUC_BER_BMAX"),
        kss_c=value("ASUC_BER_KSS"),
        kint_c=value("ASUC_BER_KINT"),
        kdeg_c=value("ASUC_BER_KDEG"),
        qt=h["qt"],
        vt=value("ASUC_VT"),
        kp=h["kp"],
        rt0=h["rt0"],
        kss_t=h["kss_t"],
        kint_t=h["kint_t"],
        kdeg_t=h["kdeg_t"],
        cl_bleed=h["cl_bleed"] * leak,
        k_shed=h["k_shed"] * leak,
        k_infl=h["k_infl"],
        f_tnf=f_tnf,
        theta_cl=h["theta_cl"],
        phi_tnf=h["phi_tnf"],
    )
    if MODEL_IDS.index(model_id) >= MODEL_IDS.index("M5"):
        cl_ple, igg = protein_loss_state(
            covariates.albumin, covariates.weight, h["fcrn_km"], h["fcrn_pmax"], h["alb_synth"]
        )
        parameters = replace(
            parameters,
            fcrn_pmax=h["fcrn_pmax"],
            fcrn_km=h["fcrn_km"] * 1000.0,  # umol/L -> nmol/L
            igg=igg * 1000.0,
            igg_ref=value("ASUC_KIM_IGG_REF") * 1000.0,
            cl_ple=cl_ple,
        )
    return restrict_to_model(parameters, model_id)


@dataclass(frozen=True)
class Trial:
    """A simulated virtual trial (synthetic). Arrays are per patient unless noted.

    ``dose_mg_kg`` first-dose arm; ``salvage_mg_kg`` salvage dose given on
    ``SALVAGE_DAY`` (0 if none); ``serum`` observed levels (ug/mL) at
    ``sample_days`` (P, T); ``faecal`` observed supernatant levels (ug/mL) keyed by
    day; ``truth`` the underlying simulation; ``dose_times``/``dose_mg`` the true
    dosing record (P, D).
    """

    covariates: Covariates
    parameters: TruthParameters
    dose_mg_kg: np.ndarray
    salvage_mg_kg: np.ndarray
    sample_days: np.ndarray
    serum: np.ndarray
    faecal: dict[float, np.ndarray]
    truth: TruthResult
    dose_times: np.ndarray
    dose_mg: np.ndarray

    def estimates(
        self, config: EstimatorConfig | None = None, *, omit_salvage: bool = False
    ) -> dict[str, np.ndarray]:
        """PREDICT-UC clearance estimates (L/day) per window.

        ``omit_salvage=True`` leaves the salvage dose out of the estimator's dosing
        record (a plausible data-entry error), while the levels still reflect it.
        """
        doses = self.dose_mg.copy()
        if omit_salvage:
            doses[:, 1:] = 0.0
        return estimate_windows(
            self.sample_days,
            self.serum,
            self.dose_times,
            doses,
            self.covariates.weight,
            self.covariates.female,
            config,
        )

    def predose(self) -> np.ndarray:
        """Battat/Fasanmade pre-dose formula clearance (L/day), antibodies absent."""
        return predose_clearance(self.covariates.albumin, self.covariates.female)


def simulate_trial(
    model_id: str,
    hyper: Mapping[str, np.ndarray | float],
    covariates: Covariates,
    dose_mg_kg: np.ndarray,
    rng: np.random.Generator,
    *,
    salvage_mg_kg: np.ndarray | None = None,
    serum_cv: float | None = None,
    variability: bool = True,
    albumin_exponent: float = 0.0,
    female_cl_factor: float = 1.0,
    parameters: TruthParameters | None = None,
) -> Trial:
    """Simulate first dose (day 0), optional salvage dose and sampling to day 7.

    ``dose_mg_kg`` (P,) is the first dose; ``salvage_mg_kg`` (P,) the dose given on
    ``SALVAGE_DAY`` (default: none). Serum is sampled on days 1, 3, 5 and 7 and
    faecal supernatant on days 1 and 3 (24-hour collection window). ``hyper`` may
    hold per-patient arrays so that many populations run in one call. Passing
    ``parameters`` reuses given patients (for example the same patients at
    another dose).
    """
    n = len(covariates)
    first = np.broadcast_to(np.asarray(dose_mg_kg, dtype=float), (n,))
    second = (
        np.zeros(n)
        if salvage_mg_kg is None
        else np.broadcast_to(np.asarray(salvage_mg_kg, dtype=float), (n,))
    )
    patients = parameters or draw_patients(
        model_id,
        hyper,
        covariates,
        rng,
        albumin_exponent=albumin_exponent,
        female_cl_factor=female_cl_factor,
        variability=variability,
    )
    dose_times = np.array([0.0, SALVAGE_DAY])
    dose_mg = np.column_stack([first * covariates.weight, second * covariates.weight])
    grid = np.array([0.0, 1.0, 2.0, 3.0, 5.0, 7.0])
    truth = simulate(patients, dose_times, dose_mg, grid)
    columns = [truth.index(day) for day in SAMPLE_DAYS]
    serum = observe_serum(truth.serum[:, columns], rng if variability else None, cv=serum_cv)
    h = {k: np.broadcast_to(np.asarray(v, dtype=float), (n,)) for k, v in hyper.items()}
    faecal = {
        day: faecal_supernatant(truth.faecal_shed(day), 1.0, h["recovery"], h["stool_water"])
        for day in (1.0, 3.0)
    }
    return Trial(
        covariates=covariates,
        parameters=patients,
        dose_mg_kg=first.copy(),
        salvage_mg_kg=second.copy(),
        sample_days=np.array(SAMPLE_DAYS),
        serum=serum,
        faecal=faecal,
        truth=truth,
        dose_times=dose_times,
        dose_mg=dose_mg,
    )


def assign_salvage(n: int, rng: np.random.Generator) -> np.ndarray:
    """Random salvage dose (mg/kg) per patient at the published frequencies.

    Returns 0 for no salvage dose. Assignment is independent of the patient's
    pharmacokinetics (a simplification: in the trial it followed non-response).
    """
    given = rng.uniform(size=n) < SALVAGE_FRACTION
    high = rng.uniform(size=n) < SALVAGE_HIGH_DOSE_FRACTION
    result: np.ndarray = np.where(given, np.where(high, 10.0, 5.0), 0.0)
    return result
