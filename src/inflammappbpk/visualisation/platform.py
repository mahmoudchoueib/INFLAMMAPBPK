"""Four-biologic systemic-to-tissue workflow and research measurement selector."""

import json
from dataclasses import asdict, replace
from io import StringIO

import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

from inflammappbpk.measurement_design import ensemble, filter_candidates, rank_measurements
from inflammappbpk.paths import project_root
from inflammappbpk.surrogate import FEATURES, OUTPUTS, load_surrogate, predict, simulator_endpoints
from inflammappbpk.systemic import (
    PKParameters,
    default_schedule,
    model_parameters,
    registry,
    simulate_pk,
)
from inflammappbpk.tissue_exposure import TissueParameters


def selected_parameters(name):
    path = project_root() / "results/platform/vedolizumab_frozen_fit.json"
    if name == "vedolizumab" and path.exists():
        return PKParameters(**json.loads(path.read_text())["parameters"])
    return model_parameters(name)


@st.cache_data(max_entries=24)
def cached_run(name, horizon, dose_scale, parameters_json):
    p = PKParameters(**json.loads(parameters_json))
    doses = [
        replace(d, amount_mg=d.amount_mg * dose_scale) for d in default_schedule(name, horizon)
    ]
    times = np.unique(
        np.r_[
            np.linspace(0, horizon, 337),
            [d.day for d in doses],
            [d.day + d.duration_day for d in doses if d.day + d.duration_day <= horizon],
        ]
    )
    return simulate_pk(p, doses, times, TissueParameters()), pd.DataFrame(
        [asdict(d) for d in doses]
    )


@st.cache_data(max_entries=12)
def cached_ensemble(name, horizon, dose_scale, parameters_json, plasma_csv=None):
    p = PKParameters(**json.loads(parameters_json))
    doses = [
        replace(d, amount_mg=d.amount_mg * dose_scale) for d in default_schedule(name, horizon)
    ]
    plasma = pd.read_csv(StringIO(plasma_csv)) if plasma_csv else None
    if plasma is not None:
        horizon = float(plasma.day.max())
    times = np.linspace(0, horizon, 673)
    return ensemble(p, doses, times, plasma)


@st.fragment
def render_platform(show_chart):
    st.subheader("Systemic-to-tissue platform", anchor=False)
    with st.expander("How the platform works together"):
        st.iframe(
            project_root() / "dashboard/assets/platform_map.svg",
            height=280,
            alt="Systemic-to-tissue research workflow",
        )
    st.caption(
        "Four sourced systemic models · hypothetical tissue mechanisms · explicit assay model. "
        "This workspace uses its own controls; the sidebar whole-body scenario is separate."
    )
    specs = registry()
    name = st.selectbox("Platform biologic", list(specs), key="platform_biologic")
    spec = specs[name]
    st.write(f"**{spec['target']}** · {spec['population']}")
    st.caption(spec["structure"] + ". " + spec["mechanism_limit"])
    section = st.segmented_control(
        "Platform workspace",
        ["Simulation", "Measurement design", "Evidence", "ML surrogate"],
        default="Simulation",
        key="platform_section",
        width="stretch",
    )
    if section == "Evidence":
        render_evaluation(show_chart, name)
        return
    if section == "ML surrogate":
        render_surrogate()
        return
    a, b = st.columns(2)
    horizon = a.select_slider(
        "Simulation horizon (days)", [56, 112, 168, 336, 420], value=168, key="platform_horizon"
    )
    dose_scale = b.slider("Research dose multiplier", 0.5, 2.0, 1.0, 0.1, key="platform_dose_scale")
    parameters = selected_parameters(name)
    signature = json.dumps(asdict(parameters), sort_keys=True)
    if section == "Simulation":
        run, doses = cached_run(name, horizon, dose_scale, signature)
        a, b, c = st.columns(3)
        a.metric("Plasma AUC (µg·day/mL)", f"{run.plasma_auc.iloc[-1]:.1f}")
        b.metric("Final plasma (µg/mL)", f"{run.plasma.iloc[-1]:.2f}")
        c.metric("Systemic mass error (mg)", f"{run.systemic_balance_error_mg.abs().max():.2g}")
        show_chart(
            px.line(
                run,
                x="day",
                y="plasma",
                title="Systemic PK with explicit dosing",
                labels={"day": "Days", "plasma": "Plasma (µg/mL)"},
            )
        )
        show_chart(
            px.line(
                run,
                x="day",
                y=["free", "bound"],
                title="Local tissue hypotheses driven by systemic plasma",
                labels={"day": "Days", "value": "Hypothetical tissue-equivalent µg/mL"},
            )
        )
        st.info(
            "The tissue module is a one-way local research model. It does not feed back into "
            "systemic PK and is not a calibrated TNF, integrin, p40 or p19 engagement model. "
            "Free and bound drug are not interchangeable with efficacy."
        )
        with st.expander("Schedule, parameter provenance and numerical audit"):
            st.dataframe(doses, hide_index=True, alt="Research administration schedule")
            st.json(asdict(parameters))
            st.link_button("Systemic parameter source", spec["parameter_source"])
            st.caption(spec["locator"])
            st.write("Local balance error:", float(run.local_balance_error.abs().max()))
            st.caption(
                "Example schedules are research fixtures, not individual dosing recommendations."
            )
        st.download_button(
            "Download coupled simulation",
            run.to_csv(index=False),
            f"{name}_coupled_simulation.csv",
            "text/csv",
        )
        return
    render_design(show_chart, name, horizon, dose_scale, signature)


def render_design(show_chart, name, horizon, dose_scale, signature):
    st.write(
        "Retain mechanisms compatible with the available measurements, then choose a new assay."
    )
    input_type = st.radio(
        "Plasma driver",
        ["Simulated systemic PK", "Measured plasma CSV"],
        key="design_driver",
        horizontal=True,
    )
    plasma_csv = None
    if input_type == "Measured plasma CSV":
        st.caption(
            "Required columns: day, plasma (µg/mL). Start at day zero; no extrapolation. "
            "The local initial free and bound concentrations are assumed zero."
        )
        upload = st.file_uploader("Measured plasma", type="csv", key="design_plasma_file")
        if upload is None:
            st.info("Supply a measured plasma CSV to use this driver.")
            return
        try:
            plasma_csv = upload.getvalue().decode("utf-8-sig")
        except UnicodeDecodeError:
            st.error("Use a UTF-8 encoded CSV file.")
            return
    try:
        curves, metadata = cached_ensemble(name, horizon, dose_scale, signature, plasma_csv)
    except (ValueError, KeyError, TypeError, UnicodeDecodeError) as exc:
        st.error(str(exc))
        return
    horizon = float(curves.day.max())
    reference = curves[curves.candidate == "reference"]
    observation_source = st.radio(
        "Available observations",
        ["Synthetic demonstration", "Observed assay CSV"],
        key="design_observations",
        horizontal=True,
    )
    if observation_source == "Observed assay CSV":
        st.caption(
            "Required columns: day, channel, value, sd. Channels: plasma, biopsy, free, bound. "
            "All concentrations must share the defined µg/mL basis; "
            "no automatic tissue-unit conversion."
        )
        upload = st.file_uploader("Assay observations", type="csv", key="design_assay_file")
        if upload is None:
            st.info("Supply assay observations to filter candidate mechanisms.")
            return
        try:
            observations = pd.read_csv(upload)
        except (ValueError, UnicodeDecodeError) as exc:
            st.error(str(exc))
            return
    else:
        times = np.array([0.15, 0.4, 0.8]) * horizon
        values = np.interp(times, reference.day, reference.biopsy)
        observations = pd.DataFrame(
            {
                "day": times,
                "channel": "biopsy",
                "value": values,
                "sd": np.sqrt((0.15 * values) ** 2 + 0.1**2),
            }
        )
        st.caption("Demonstration observations come from the reference simulator, not patients.")
    tolerance = st.slider(
        "Compatibility tolerance (multiples of supplied SD)",
        0.5,
        4.0,
        2.0,
        0.5,
        key="design_tolerance",
    )
    try:
        audit = filter_candidates(curves, observations, tolerance)
    except (ValueError, TypeError, KeyError) as exc:
        st.error(str(exc))
        return
    accepted = audit.loc[audit.accepted, "candidate"].tolist()
    st.metric("Compatible candidate models", f"{len(accepted)} / {len(audit)}")
    if not accepted:
        st.warning(
            "No candidate matches these observations. Inspect the model and assay assumptions; "
            "the tool has not silently relaxed the tolerance."
        )
        st.dataframe(audit, hide_index=True, alt="Rejected model residuals")
        return
    accepted_curves = curves[curves.candidate.isin(accepted)]
    auc = accepted_curves.groupby("candidate").free_auc.last()
    low, high = float(auc.min()), float(auc.max())
    a, b = st.columns(2)
    a.metric("Compatible free-AUC range (µg·day/mL)", f"{low:.1f}–{high:.1f}")
    b.metric("Free-AUC range ratio", f"{high / low:.2f}×" if low > 0 else "Undefined at zero")
    envelope = accepted_curves.groupby("day").free.agg(["min", "max"]).reset_index()
    show_chart(
        px.line(
            envelope,
            x="day",
            y=["min", "max"],
            title="Compatible free-exposure envelope",
            labels={"value": "Hypothetical µg/mL", "day": "Days"},
        )
    )
    st.caption(
        "Finite candidate-set bounds, not a confidence interval. "
        "Unknown mechanisms may lie outside it."
    )
    channels = st.multiselect(
        "Available assays",
        ["biopsy", "free", "bound", "plasma"],
        default=["biopsy", "free"],
        key="design_assays",
    )
    window = st.slider(
        "Allowed sampling window (days)",
        0.0,
        horizon,
        (min(7.0, horizon / 2), horizon),
        key="design_window",
    )
    count = st.number_input("Candidate sampling times", 2, 40, 12, key="design_count")
    budget = st.number_input("Assay budget (cost units)", 1.0, 30.0, 4.0, key="design_budget")
    spacing = st.number_input(
        "Minimum gap between sampling days", 0.0, horizon, 7.0, key="design_gap"
    )
    costs = {}
    for channel in channels:
        costs[channel] = st.number_input(
            f"{channel.capitalize()} assay cost",
            0.5,
            20.0,
            2.0 if channel in {"free", "bound"} else 1.0,
            0.5,
            key="design_cost_" + channel,
        )
    cv = st.slider("Assumed proportional assay noise", 0.05, 0.5, 0.15, 0.05, key="design_cv")
    floor = st.number_input("Assumed noise floor (µg/mL)", 0.01, 10.0, 0.1, key="design_floor")
    contrast = st.slider(
        "Free-AUC fold difference worth distinguishing", 1.1, 3.0, 1.5, 0.1, key="design_contrast"
    )
    if not channels:
        st.info("Choose an available assay to rank measurements.")
        return
    try:
        chosen, summary = rank_measurements(
            curves,
            accepted,
            np.linspace(*window, int(count)),
            channels,
            budget,
            costs,
            cv,
            floor,
            spacing,
            contrast,
        )
    except (ValueError, OSError, KeyError) as exc:
        st.error(str(exc))
        return
    st.write(summary["status"])
    if not chosen.empty:
        st.dataframe(
            chosen, hide_index=True, alt="Selected assays and times under budget constraints"
        )
        st.download_button(
            "Download measurement design",
            chosen.to_csv(index=False),
            "measurement_design.csv",
            "text/csv",
        )
    st.caption(
        "Greedy worst-pair separation with independent errors; "
        "not a power calculation or clinical protocol."
    )
    with st.expander("Candidate mechanisms, observations and assumptions"):
        st.dataframe(observations, hide_index=True, alt="Observations used to retain hypotheses")
        st.dataframe(
            metadata.merge(audit, on="candidate"),
            hide_index=True,
            alt="Transport, binding, loss and assay candidate parameters",
        )
        st.json(summary)
    st.download_button(
        "Download compatible trajectories",
        accepted_curves.to_csv(index=False),
        "compatible_tissue_models.csv",
        "text/csv",
    )


def render_evaluation(show_chart, name):
    root = project_root() / "results/platform"
    spec = registry()[name]
    st.link_button("Model parameter source", spec["parameter_source"])
    st.caption(spec["locator"])
    if not (root / "systemic_evaluation.json").exists():
        st.info("Generate the evaluation with scripts/evaluate_systemic_platform.py.")
        return
    if name == "vedolizumab":
        report = json.loads((root / "systemic_evaluation.json").read_text())
        table = pd.read_csv(root / "vedolizumab_evaluation.csv")
        model = st.selectbox(
            "Evaluation model", table.model.unique(), index=1, key="platform_eval_model"
        )
        shown = table[table.model == model]
        st.metric(
            "Fitted-model external endpoints inside exploratory limits",
            f"{report['external_fraction_within_limits']:.0%}",
        )
        st.caption(
            "Predeclared limits: 0.5–2× observed for at least 80% of reserved endpoints. "
            "Two studies; ten aggregate endpoints, not ten independent patients. "
            "The fit uses a three-patient development cohort. This is not clinical qualification."
        )
        show_chart(
            px.scatter(
                shown,
                x="endpoint",
                y="predicted_over_observed",
                color="split",
                hover_data=["study", "endpoint", "unit"],
                title="Systemic endpoint evaluation · prediction / observation",
            )
        )
        st.caption(
            "The fitted model underpredicts several reserved UC means by about 25–35%. "
            "Passing a broad screening interval does not remove this systematic discrepancy. "
            "The reported day-420 endpoint is evaluated at day 420; it is not a nominal "
            "56-day trough under the reconstructed schedule."
        )
        st.dataframe(
            shown, hide_index=True, alt="Development and reserved systemic endpoint predictions"
        )
        profiles = pd.read_csv(root / "profile_evaluation.csv")
        st.caption(
            "25 digitised observed points retain pixel coordinates and timing uncertainty. "
            "Near-infusion points were excluded from fitting. Two supplement AUC windows "
            "were corrected against the original Kobayashi Table 2 before fitting."
        )
        st.dataframe(
            profiles, hide_index=True, alt="Observed and predicted digitised concentration profiles"
        )
        with st.expander("Frozen split and fit details"):
            st.json(json.loads((root / "vedolizumab_frozen_fit.json").read_text()))
            st.json(json.loads((project_root() / "configs/platform_acceptance.json").read_text()))
        st.download_button(
            "Download systemic evaluation",
            shown.to_csv(index=False),
            "systemic_evaluation.csv",
            "text/csv",
        )
        experiment_path = root / "measurement_experiment.json"
        if experiment_path.exists():
            experiment = json.loads(experiment_path.read_text())
            with st.expander("Reproducible synthetic measurement experiment"):
                st.write(
                    f"Selected free-drug assays narrow the compatible free-AUC range from "
                    f"{experiment['fold_before']:.2f}× to {experiment['fold_after']:.2f}×."
                )
                st.caption(experiment["kind"] + ". " + experiment["limits"])
                st.dataframe(
                    pd.DataFrame(experiment["selected"]),
                    hide_index=True,
                    alt="Assays selected in the saved synthetic experiment",
                )
                st.json(experiment)
    else:
        table = pd.read_csv(root / "cross_biologic_checks.csv")
        st.dataframe(
            table[table.biologic == name],
            hide_index=True,
            alt="Systemic label consistency check, not independent validation",
        )
        st.warning(
            "This is a sourced model reconstruction with a label consistency check. "
            "Independent study-level validation has not been established for this module."
        )
    st.info(spec["tissue_status"])


def render_surrogate():
    root = project_root() / "results/platform"
    if not (root / "surrogate_audit.json").exists():
        st.info(
            "The synthetic surrogate is being generated by scripts/train_platform_surrogate.py."
        )
        return
    audit = json.loads((root / "surrogate_audit.json").read_text())
    st.write("Fast surrogate for the fixed vedolizumab 168-day research schedule")
    st.caption(
        "Separate from the selected biologic and dose controls. Trained on synthetic solver "
        "endpoints; no patient outcomes. Inputs outside the training box are rejected."
    )
    a, b = st.columns(2)
    a.metric(
        "Held-out test 95th-percentile error", f"{100 * audit['test']['p95_relative_error']:.2f}%"
    )
    b.metric("Measured batch speedup", f"{audit['batch_speedup']:.0f}×")
    st.caption(
        f"Worst held-out error: {100 * audit['test']['max_relative_error']:.2f}%. "
        "Parameter-corner stress maximum: "
        f"{100 * audit['corner_stress']['max_relative_error']:.2f}%. "
        "Timing is for local batches of 32 endpoints; it is not an end-to-end dashboard speedup."
    )
    if not audit["passed"]:
        st.error("The surrogate failed its acceptance gate. Use the exact model.")
        return
    factors = [
        st.slider(
            name.replace("_", " ").capitalize() + " multiplier",
            0.5,
            2.0,
            1.0,
            0.1,
            key="ml_" + name,
        )
        for name in FEATURES
    ]
    try:
        exponents, coefficients = load_surrogate()
        estimate = predict(np.log2(factors), exponents, coefficients)[0]
    except (ValueError, OSError, KeyError) as exc:
        st.error(str(exc))
        return
    result = pd.DataFrame(
        {
            "endpoint": OUTPUTS,
            "surrogate": estimate,
            "unit": ["ug*day/mL", "ug*day/mL", "ug*day/mL", "ug/mL"],
        }
    )
    if st.button("Compare with exact solver", key="ml_compare"):
        exact = simulator_endpoints(np.log2(factors))
        result["exact"] = exact
        result["relative_error_pct"] = 100 * abs(estimate / exact - 1)
    st.dataframe(result, hide_index=True, alt="Synthetic endpoint surrogate predictions")
    with st.expander("Training, validation, test and corner-stress audit"):
        st.json(audit)
