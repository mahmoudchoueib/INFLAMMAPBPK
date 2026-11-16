"""Fit development cohort only, freeze parameters, then evaluate reserved studies."""

import csv
import hashlib
import json
from dataclasses import asdict, replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from inflammappbpk.provenance import write_metadata
from inflammappbpk.systemic import Dose, default_schedule, model_parameters, registry, simulate_pk
from inflammappbpk.tissue_exposure import TissueParameters

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results/platform"


def summary_predictions(parameters, dose):
    durations = 0.5 / 24
    times = sorted({0.0, durations, 14.0, 42.0, 42 + durations, 56.0, 70.0, 98.0})
    frame = simulate_pk(parameters, [Dose(day, dose) for day in [0, 14, 42]], times)
    frame = frame.set_index("day")
    return {
        "Cmax_day1": frame.loc[durations, "plasma"],
        "Cmax_day43": frame.loc[42 + durations, "plasma"],
        "AUC_day0_14": frame.loc[14, "plasma_auc"],
        "AUC_day43_57": frame.loc[56, "plasma_auc"] - frame.loc[42, "plasma_auc"],
        "AUC_day43_71": frame.loc[70, "plasma_auc"] - frame.loc[42, "plasma_auc"],
        "AUC_day43_99": frame.loc[98, "plasma_auc"] - frame.loc[42, "plasma_auc"],
    }


def development_split(observed, profile):
    """Rows the fit may see, and the reserved external rows it must never see.

    Matches ``data_split`` in configs/platform_acceptance.json: development is the
    Kobayashi 150 mg cohort (table S1 aggregates plus the digitised S1 profile);
    external evaluation is table S2 (NCT02039505 UC, NCT02038920 CD). Near-infusion
    profile points with unresolved timing are excluded from the objective; the
    first and third peaks have tabulated anchors.
    """
    dev = observed[(observed.table == "S1") & (observed.dose_mg == 150)]
    dev_profile = profile[(profile.split == "development") & (profile.phase == "ordinary")]
    external = observed[observed.table == "S2"]
    return dev, dev_profile, external


def update_registry(fitted):
    """Keep the "fitted here" registry rows equal to the frozen fit (values only)."""
    path = ROOT / "data/metadata/parameter_registry.csv"
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        fields, rows = reader.fieldnames, list(reader)
    values = {
        "SP_vedolizumab_clearance_fit": fitted.clearance,
        "SP_vedolizumab_central_volume_fit": fitted.central_volume,
    }
    for row in rows:
        if row["parameter_id"] in values:
            row["value"] = repr(float(values[row["parameter_id"]]))
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    plan_path = ROOT / "configs/platform_acceptance.json"
    plan = json.loads(plan_path.read_text())
    observed = pd.read_csv(ROOT / "data/benchmarks/vedolizumab_japanese_aggregate_pk.csv")
    profile = pd.read_csv(ROOT / "data/benchmarks/vedolizumab_digitised_profiles.csv")
    dev, dev_profile, _ = development_split(observed, profile)
    reference = model_parameters("vedolizumab")

    def unpack(theta):
        return replace(
            reference, clearance=float(np.exp(theta[0])), central_volume=float(np.exp(theta[1]))
        )

    def residual(theta):
        p = unpack(theta)
        summary = summary_predictions(p, 150)
        aggregate_residuals = [
            np.log(summary[row.endpoint] / row.observed_mean) for row in dev.itertuples()
        ]
        points = simulate_pk(
            p, [Dose(day, 150) for day in [0, 14, 42]], np.sort(dev_profile.time_day.unique())
        )
        predicted = np.interp(dev_profile.time_day, points.day, points.plasma)
        curve_residuals = np.log(np.maximum(predicted, 1e-12) / dev_profile.value_ug_mL)
        return np.r_[
            np.array(aggregate_residuals) / np.sqrt(len(dev)),
            curve_residuals / np.sqrt(len(dev_profile)),
        ]

    bounds = plan["fit"]["bounds"]
    fit = least_squares(
        residual,
        np.log([reference.clearance, reference.central_volume]),
        bounds=(
            np.log([bounds["clearance_L_day"][0], bounds["central_volume_L"][0]]),
            np.log([bounds["clearance_L_day"][1], bounds["central_volume_L"][1]]),
        ),
        xtol=1e-9,
        ftol=1e-9,
        gtol=1e-9,
    )
    if not fit.success:
        raise RuntimeError(fit.message)
    fitted = unpack(fit.x)
    frozen = {
        "parameters": asdict(fitted),
        "reference_parameters": asdict(reference),
        "plan_sha256": hashlib.sha256(plan_path.read_bytes()).hexdigest(),
        "development_study": "Kobayashi2019 150 mg; n=3 aggregate means",
        "profile_fit_points": len(dev_profile),
        "aggregate_fit_points": len(dev),
        "optimizer_success": bool(fit.success),
        "cost": float(fit.cost),
        "limitations": "Descriptive two-parameter aggregate fit; no patient-level uncertainty",
        "input_hashes": {
            str(path.relative_to(ROOT)): hashlib.sha256(path.read_bytes()).hexdigest()
            for path in [
                ROOT / "data/benchmarks/vedolizumab_digitised_profiles.csv",
                ROOT / "data/benchmarks/vedolizumab_japanese_aggregate_pk.csv",
            ]
        },
    }
    # Freeze before accessing reserved outcomes for evaluation.
    (OUT / "vedolizumab_frozen_fit.json").write_text(json.dumps(frozen, indent=2))
    update_registry(fitted)
    evaluation = []
    for model_name, p in [("published_reference", reference), ("development_fit", fitted)]:
        for dose in [150, 300]:
            pred = summary_predictions(p, dose)
            for row in observed[(observed.table == "S1") & (observed.dose_mg == dose)].itertuples():
                evaluation.append(
                    {
                        "model": model_name,
                        "study": "Kobayashi2019",
                        "split": "development" if dose == 150 else "within_study_check",
                        "dose_mg": dose,
                        "population": row.population,
                        "endpoint": row.endpoint,
                        "observed": row.observed_mean,
                        "predicted": pred[row.endpoint],
                        "unit": row.unit,
                    }
                )
        for population in ["UC", "CD"]:
            subset = observed[
                (observed.table == "S2") & observed.population.str.endswith(population)
            ]
            times = np.array([float(e.split("day")[1]) for e in subset.endpoint])
            frame = simulate_pk(p, default_schedule("vedolizumab", 420), np.sort(times))
            for row, value in zip(subset.itertuples(), frame.plasma, strict=True):
                evaluation.append(
                    {
                        "model": model_name,
                        "study": row.original_source,
                        "split": "external_evaluation",
                        "dose_mg": 300,
                        "population": row.population,
                        "endpoint": row.endpoint,
                        "observed": row.observed_mean,
                        "predicted": float(value),
                        "unit": row.unit,
                    }
                )
    table = pd.DataFrame(evaluation)
    table["predicted_over_observed"] = table.predicted / table.observed
    lo, hi = plan["evaluation"]["external_endpoint_ratio_range"]
    table["within_exploratory_limits"] = table.predicted_over_observed.between(lo, hi)
    table.to_csv(OUT / "vedolizumab_evaluation.csv", index=False)
    all_profiles = []
    for dose in [150, 300]:
        points = profile[profile.dose_mg == dose].copy()
        times = np.sort(points.time_day.unique())
        frame = simulate_pk(fitted, [Dose(day, dose) for day in [0, 14, 42]], times)
        points["predicted"] = np.interp(points.time_day, frame.day, frame.plasma)
        points["included_in_fit"] = (dose == 150) & (points.phase == "ordinary")
        all_profiles.append(points)
    pd.concat(all_profiles).to_csv(OUT / "profile_evaluation.csv", index=False)
    # Label comparisons for other molecules are consistency checks, not independent validation.
    checks = []
    targets = {
        "adalimumab": (7.0, 14, 40),
        "ustekinumab": (3.3, 56, 90),
        "risankizumab": (9.29, 56, 360),
    }
    target_sources = {
        "adalimumab": "https://www.ema.europa.eu/en/documents/product-information/humira-epar-product-information_en.pdf",
        "ustekinumab": "https://www.janssenlabels.com/package-insert/product-monograph/prescribing-information/STELARA-pi.pdf",
        "risankizumab": "https://www.medicines.org.uk/emc/product/15011/smpc",
    }
    for name, (target, interval, amount) in targets.items():
        doses = [Dose(float(day), amount, "sc", 0) for day in np.arange(0, 12 * interval, interval)]
        value = simulate_pk(model_parameters(name), doses, [12.0 * interval]).plasma.iloc[0]
        checks.append(
            {
                "biologic": name,
                "endpoint": "steady_state_SC_trough",
                "observed_or_published_reference": target,
                "prediction": value,
                "ratio": value / target,
                "evaluation_kind": "Label consistency only; cohort overlap unknown",
                "population": registry()[name]["population"],
                "source_url": target_sources[name],
                "statistic": "Model-predicted median"
                if name == "risankizumab"
                else "Reported mean",
                "unit": "ug/mL",
            }
        )
    pd.DataFrame(checks).to_csv(OUT / "cross_biologic_checks.csv", index=False)
    numerical = []
    for name in registry():
        p = fitted if name == "vedolizumab" else model_parameters(name)
        run = simulate_pk(p, default_schedule(name), np.linspace(0, 168, 337), TissueParameters())
        run.to_csv(OUT / f"{name}_reference_trajectory.csv", index=False)
        numerical.append(
            {
                "biologic": name,
                "max_systemic_mass_error_mg": run.systemic_balance_error_mg.abs().max(),
                "max_local_balance_error": run.local_balance_error.abs().max(),
                "tissue_status": registry()[name]["tissue_status"],
            }
        )
    pd.DataFrame(numerical).to_csv(OUT / "numerical_audit.csv", index=False)
    selected = table[(table.model == "development_fit") & (table.split == "external_evaluation")]
    fraction = float(selected.within_exploratory_limits.mean())
    report = {
        "external_fraction_within_limits": fraction,
        "external_screen_passed": fraction >= plan["evaluation"]["external_fraction_required"],
        "criterion": plan["evaluation"],
        "fitted_parameters": asdict(fitted),
        "external_studies": selected.study.unique().tolist(),
        "clinical_validation": False,
        "tissue_validation": False,
        "note": "All failures retained. No model selection or fitting on reserved studies.",
    }
    (OUT / "systemic_evaluation.json").write_text(json.dumps(report, indent=2))
    # Deterministic fit (no random numbers); synthetic=False because published
    # aggregate observations are compared, under an exploratory screening criterion.
    write_metadata(OUT / "systemic_evaluation.json", config=plan_path, seed=None, synthetic=False)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
