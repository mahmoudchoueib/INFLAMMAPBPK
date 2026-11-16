"""Evidence-aware Streamlit research application. Launch from the repository root."""

import hashlib
import json
from dataclasses import replace
from html import escape
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

from inflammappbpk.research_platform import (
    PARAMETERS,
    Scenario,
    parameter_table,
    physiology_table,
    run_scenario,
)
from inflammappbpk.validation.readiness import (
    artifact_inventory,
    optional_inventory,
    source_inventory,
)
from inflammappbpk.visualisation.asuc_lab import render_asuc_lab
from inflammappbpk.visualisation.biologics import render_biologics
from inflammappbpk.visualisation.platform import render_platform
from inflammappbpk.visualisation.static import chart_png
from inflammappbpk.visualisation.tissue_lab import render_tissue_lab
from inflammappbpk.visualisation.workspace import render_evidence, render_journey

ROOT = Path(__file__).resolve().parents[1]
PAGES = [
    "ADME journey",
    "Systemic-to-tissue platform",
    "Data sources and priorities",
    "Project overview",
    "Whole-body physiology",
    "Biologic selection",
    "Plasma pharmacokinetics",
    "Tissue distribution",
    "Intestinal inflammation model",
    "FcRn recycling",
    "Target-mediated disposition",
    "Dose and schedule simulator",
    "Population variability",
    "Parameter sensitivity",
    "Bayesian uncertainty",
    "Model comparison",
    "Experimental validation",
    "ASUC clearance lab",
    "Literature and parameter provenance",
    "Data and system status",
    "User guide",
]
st.set_page_config(
    page_title="InflammaPBPK | Research workspace",
    page_icon=str(ROOT / "dashboard/assets/icon.svg"),
    layout="wide",
    initial_sidebar_state="auto",
)
st.html(ROOT / "dashboard/assets/style.css")
st.logo(
    str(ROOT / "dashboard/assets/logo.svg"),
    size="large",
    icon_image=str(ROOT / "dashboard/assets/icon.svg"),
)


def navigate(destination):
    st.session_state["page"] = destination


navigation_panel, scenario_panel = st.sidebar.tabs(["Workspace", "Scenario"])
with navigation_panel:
    st.caption("RESEARCH WORKSPACE")
    with st.container(key="workspace_navigation"):
        page = st.radio(
            "Research page", PAGES, key="page", bind="query-params", label_visibility="collapsed"
        )
    st.button(
        "How to use this dashboard",
        on_click=navigate,
        args=("User guide",),
        icon=":material/help_outline:",
        width="stretch",
    )
    st.html(
        '<div class="sidebar-foot">EXPLORATORY RESEARCH<br>Mechanistic hypotheses. '
        "No clinical treatment recommendations.</div>"
    )
with scenario_panel:
    st.caption("Configure inputs, then run to apply.")
    chart_display = st.radio(
        "Chart display",
        ["Static images", "Interactive"],
        index=1,
        key="chart_display",
        help="Interactive charts support hover and zoom. Static images provide PNG exports.",
    )

DESCRIPTIONS = {
    "Systemic-to-tissue platform": (
        "From systemic PK to testable tissue hypotheses",
        "Simulate four biologics, inspect reserved systemic evidence, compare compatible tissue "
        "exposures and select measurements that distinguish unresolved mechanisms.",
    ),
    "Experimental validation": (
        "Tissue exposure: what can we identify?",
        "Test competing tissue mechanisms, explore which assays distinguish them, and "
        "inspect the evidence needed for independent validation.",
    ),
    "ASUC clearance lab": (
        "Is early infliximab clearance a property of the patient or of the method?",
        "Synthetic virtual patient: compare the true clearance with what the published "
        "on-treatment estimator and the pre-dose formula return. Not a dosing tool.",
    ),
    "Biologic selection": (
        "Compare UC and Crohn's biologics",
        "Explore nine therapies, their targets, sourced pharmacokinetics and tissue evidence.",
    ),
    "ADME journey": (
        "From injection to intestinal exposure",
        "Follow a therapeutic antibody through absorption, distribution, FcRn salvage and "
        "elimination. Explore whether regional inflammation could change intestinal exposure "
        "beyond what plasma concentrations reveal.",
    ),
    "Data sources and priorities": (
        "The evidence behind the model",
        "Inspect what we have, what each source can support, and the next measurements needed "
        "to test inflammation-informed intestinal PBPK.",
    ),
}
hero_title, hero_description = DESCRIPTIONS.get(
    page,
    (
        page,
        "Explore the mechanisms, simulation outputs and evidence for anti-TNF disposition. "
        "Use Scenario in the sidebar to configure your research experiment.",
    ),
)
kicker = (
    "MULTI-BIOLOGIC · SYSTEMIC-TO-TISSUE"
    if page == "Systemic-to-tissue platform"
    else "ANTI-TNF · WHOLE-BODY PBPK"
)
st.html(
    '<div class="brand-top">InflammaPBPK / Research workspace / ' + escape(page) + "</div>"
    '<div class="research-hero"><div class="kicker">' + kicker + "</div>"
    "<h1>" + escape(hero_title) + "</h1><p>" + escape(hero_description) + "</p></div>"
)
st.html(
    '<div class="status-strip"><span class="status-pill">Mechanistic simulation</span>'
    '<span class="status-pill amber">Exploratory · human tissue exposure unvalidated</span>'
    "</div>"
)


def number(key):
    spec = PARAMETERS[key]
    help_text = (
        f"Units: {spec.unit}. Default: {spec.default}; exploration bounds: "
        f"{spec.minimum}–{spec.maximum}. Source: {spec.source}. Evidence: {spec.evidence}."
    )
    if key == "dose_count":
        return st.number_input(
            f"{spec.label} ({spec.unit})",
            min_value=int(spec.minimum),
            max_value=int(spec.maximum),
            value=int(spec.default),
            step=1,
            key="p_" + key,
            help=help_text,
        )
    return st.number_input(
        f"{spec.label} ({spec.unit})",
        min_value=float(spec.minimum),
        max_value=float(spec.maximum),
        value=float(spec.default),
        format="%.4f" if spec.default < 1 else "%.1f",
        key="p_" + key,
        help=help_text,
    )


@st.cache_data(max_entries=12, show_spinner=False)
def cached_simulation(payload):
    return run_scenario(Scenario(**payload))


biologic = scenario_panel.selectbox(
    "Whole-body scaffold biologic",
    ["adalimumab", "infliximab"],
    key="biologic",
    help="Adalimumab: uncalibrated whole-body fixture. Infliximab: generic IV scaffold only.",
)

with scenario_panel.form("simulation_form"):
    st.subheader("Exploratory configuration")
    submitted = st.form_submit_button(
        "Run exploratory simulation", key="run_simulation", type="primary", width="stretch"
    )
    route = st.selectbox(
        "Route",
        ["iv"] if biologic == "infliximab" else ["sc", "iv"],
        key="route",
        help="Piecewise IV bolus or SC depot; infusions are not implemented.",
    )
    ack = st.checkbox("I acknowledge that infliximab kinetics are hypothetical", key="ifx_ack")
    disease = st.selectbox(
        "Disease scenario",
        ["reference", "regional_hypothesis"],
        key="disease",
        help="No clinical score is mapped to transport. Regional changes are explicit hypotheses.",
    )
    region = st.selectbox(
        "Intestinal region",
        ["colon", "small_intestine"],
        key="region",
        help="Regional aggregate; small intestine does not mean a separately parameterised ileum.",
    )
    unit = st.selectbox(
        "Dose unit",
        ["mg", "mg/kg"],
        key="dose_unit",
        help="Weight-normalised dose uses the entered body weight. This is not dose advice.",
    )
    fields = {}
    with st.expander("Dose, weight and horizon"):
        for name in [
            "weight_kg",
            "dose_mg",
            "dose_mg_kg",
            "interval_days",
            "dose_count",
            "horizon_days",
            "molecular_mass",
        ]:
            fields[name] = number(name)
    with st.expander("SC absorption"):
        for name in ["ka", "bioavailability"]:
            fields[name] = number(name)
        st.caption(
            (
                "Absorption parameters are inactive for IV dosing. "
                "F=.64 is an adalimumab single-dose average."
            )
        )
    with st.expander("Regional transport hypotheses"):
        for name in ["permeability", "flow", "lymph"]:
            fields[name] = number(name)
        st.caption("Reference scenario requires all three modifiers to equal 1.")
    with st.expander("FcRn and target hypotheses"):
        for name in [
            "uptake",
            "recycling",
            "degradation",
            "receptor",
            "endogenous_igg",
            "soluble_target",
            "membrane_target",
        ]:
            fields[name] = number(name)
if submitted:
    try:
        config = Scenario(
            biologic=biologic,
            route=route,
            dose_unit=unit,
            region=region,
            disease=disease,
            acknowledge_infliximab=ack,
            **fields,
        )
        with st.spinner("Solving conservative ODEs…"):
            st.session_state["simulation"] = cached_simulation(config.payload())
        st.session_state["reference_preview"] = False
        st.session_state["simulation_error"] = None
    except (ValueError, RuntimeError) as exc:
        st.session_state["simulation_error"] = str(exc)
if "simulation" not in st.session_state:
    with st.spinner("Loading the exploratory reference simulation…"):
        st.session_state["simulation"] = cached_simulation(Scenario().payload())
    st.session_state["reference_preview"] = True
if st.session_state.get("simulation_error"):
    st.error(st.session_state["simulation_error"])
result = st.session_state["simulation"]
if result is not None and page != "Systemic-to-tissue platform":
    displayed = Scenario(**result["configuration"])
    st.html(
        '<div class="run-context"><b>'
        + (
            "Reference preview"
            if st.session_state.get("reference_preview")
            else "Last successful run"
        )
        + "</b> · "
        + escape(displayed.biologic.capitalize())
        + f" · {displayed.dose_amount_mg():g} mg {displayed.route.upper()}"
        + f" · {displayed.weight_kg:g} kg · {displayed.horizon_days:g} days"
        + " · "
        + escape(displayed.disease.replace("_", " "))
        + "</div>"
    )
    st.caption(
        "Apply edited inputs with Run exploratory simulation in the sidebar’s Scenario tab. "
        "Infliximab uses a hypothetical IV scaffold; transfer is unvalidated."
    )
    st.caption("Configuration fingerprint: " + result["summary"]["configuration_sha256"][:16])


def csv(path):
    target = ROOT / path
    if target.exists():
        return pd.read_csv(target)
    st.info("Stored analysis unavailable. Open Data and system status for setup instructions.")
    return None


def json_artifact(path):
    target = ROOT / path
    if target.exists():
        return json.loads(target.read_text(encoding="utf-8"))
    st.info("Stored analysis unavailable. Open Data and system status for setup instructions.")
    return None


def show_chart(figure, **_options):
    title = figure.layout.title.text or "Exploratory chart"
    figure.update_layout(
        template="plotly_white",
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font={"family": "Arial, sans-serif", "color": "#365a6d", "size": 12},
        colorway=["#167d9a", "#0e9488", "#8b72ce", "#e4a83e", "#e57766", "#38bdf8"],
        hovermode="x unified",
    )
    figure.update_xaxes(gridcolor="#e4edf2", zeroline=False)
    figure.update_yaxes(gridcolor="#e4edf2", zeroline=False)
    if chart_display == "Interactive":
        st.plotly_chart(figure, width="stretch", alt=title)
    else:
        payload = chart_png(figure)
        st.image(payload, width="stretch", alt=title)
        key = "chart_png_" + hashlib.sha256(title.encode()).hexdigest()[:16]
        st.download_button("Download chart PNG", payload, key + ".png", "image/png", key=key)


def plot(frame, columns, title, ylabel="Concentration (nmol/L)"):
    fig = px.line(
        frame,
        x="time_day",
        y=columns,
        title=title,
        labels={"time_day": "Time (days)", "value": ylabel, "variable": "Quantity"},
    )
    show_chart(fig)


def live_required():
    if result is None:
        st.info("Configure a scenario in the sidebar and run the exploratory simulation.")
        return False
    return True


if page == "ADME journey":
    st.button(
        "Open systemic-to-tissue platform",
        on_click=navigate,
        args=("Systemic-to-tissue platform",),
        icon=":material/science:",
    )
    st.button(
        "Compare UC and Crohn's biologics",
        on_click=navigate,
        args=("Biologic selection",),
        icon=":material/compare_arrows:",
    )
    st.button(
        "Open tissue-exposure research lab",
        on_click=navigate,
        args=("Experimental validation",),
        icon=":material/science:",
    )
    render_journey(result, show_chart)
elif page == "Systemic-to-tissue platform":
    render_platform(show_chart)
elif page == "Data sources and priorities":
    render_evidence(ROOT)
elif page == "Project overview":
    st.write(
        (
            "Explore implemented mechanisms, inspect their "
            "provenance, and review actual calibration and "
            "validation evidence."
        )
    )
    st.info(
        "Start here: a reference simulation is already loaded. Choose a research page in the "
        "sidebar. To change the scenario, open Scenario, edit its controls and select "
        "Run exploratory simulation. Interactive charts support hover and zoom; choose "
        "Chart display → Static images in Scenario for PNG exports."
    )
    plot(result["curves"], ["plasma_nmol_L"], "Reference or last-run free venous plasma")
    gates = json_artifact("results/validation/evidence_gates.json")
    if gates:
        a, b, c = st.columns(3)
        a.metric("Independent tissue observations", gates["independent_tissue_observations"])
        b.metric("Held-out healthy trial", gates["human_aggregate_validation_trials"])
        c.metric("Central hypothesis", gates["central_hypothesis_status"])
    st.markdown(
        "**Evidence levels:** implemented ODEs; tested numerical balances; "
        "limited aggregate plasma calibration; one held-out summary comparison; "
        "hypothesis-generating intestinal simulations."
    )
    st.info(
        (
            "No clinical treatment recommendations. Extra "
            "mechanisms and visually plausible curves do not "
            "establish superiority."
        )
    )
elif page == "Whole-body physiology":
    config = Scenario(**result["configuration"]) if result else Scenario()
    table = physiology_table(config)
    st.dataframe(table, width="stretch", hide_index=True)
    show_chart(
        px.bar(
            table,
            x="organ",
            y="arterial_or_pulmonary_inflow_L_h",
            labels={"arterial_or_pulmonary_inflow_L_h": "Plasma inflow (L/h)"},
            title="Illustrative plasma flows; lung is in series",
        ),
        width="stretch",
    )
    st.caption(
        (
            "Portal inflow is separate from hepatic arterial flow. "
            "Volumes/sites scale with weight; flows/PS with "
            "weight^0.75. These laws are assumptions."
        )
    )
elif page == "Biologic selection":
    st.button(
        "Open systemic-to-tissue platform", on_click=navigate, args=("Systemic-to-tissue platform",)
    )
    render_biologics(show_chart)
elif page == "Plasma pharmacokinetics":
    if live_required():
        plot(result["curves"], ["plasma_nmol_L"], "Exploratory free venous plasma")
        st.dataframe(pd.DataFrame([result["summary"]]), hide_index=True)
        st.caption(
            (
                "AUC is finite-window, Cmax/Tmax are sampled. No "
                "nonlinear clinical clearance or half-life is inferred."
            )
        )
elif page == "Tissue distribution":
    if live_required():
        columns = [c for c in result["curves"] if c.endswith("_free_interstitial_nmol_L")]
        chosen = st.multiselect(
            "Free interstitial regions",
            columns,
            default=[c for c in columns if c.startswith(("colon_", "small_intestine_"))],
        )
        if chosen:
            plot(
                result["curves"], chosen, "Free interstitial exposure; not homogenate concentration"
            )
        st.info(
            (
                "Biopsy comparison requires residual vascular content, "
                "tissue mass, recovery and homogenisation metadata."
            )
        )
elif page == "Intestinal inflammation model":
    st.write(
        (
            "Regional PS, blood-flow and lymph multipliers are "
            "explicit hypotheses. Disease labels or severity scores "
            "do not set them."
        )
    )
    if live_required():
        config = Scenario(**result["configuration"])
        ref = replace(config, disease="reference", permeability=1.0, flow=1.0, lymph=1.0)
        other = cached_simulation(ref.payload())
        column = config.region + "_free_interstitial_nmol_L"
        paired = result["curves"][["time_day", column]].rename(
            columns={column: "configured transport"}
        )
        paired["reference transport"] = other["curves"][column].to_numpy()
        plot(
            paired,
            ["configured transport", "reference transport"],
            "Paired hypothetical transport scenarios",
        )
        st.caption(
            (
                "Target, dose, weight and FcRn settings are held fixed. "
                "Curves are not inflamed/non-inflamed patient "
                "observations."
            )
        )
elif page == "FcRn recycling":
    if live_required():
        plot(
            result["curves"],
            ["endosomal_unbound_nmol", "fcrn_bound_nmol"],
            "Whole-body endosomal drug inventory",
            "Amount (nmol)",
        )
        plot(
            result["curves"],
            ["recycled_flux_integral_nmol", "eliminated_nmol"],
            "Cumulative flux diagnostics",
            "Integrated amount (nmol)",
        )
        st.info(
            (
                "Recycled drug can be counted repeatedly in the flux "
                "integral. It is excluded from remaining-drug mass."
            )
        )
        st.caption(
            (
                "Acidic binding rates and neutral instantaneous release "
                "are hypothetical reduced mechanisms."
            )
        )
elif page == "Target-mediated disposition":
    if live_required():
        cols = ["soluble_target_occupancy", "membrane_target_occupancy"]
        if result["curves"][cols].notna().any().any():
            plot(
                result["curves"],
                cols,
                "Regional effective binding-site occupancy",
                "Occupied fraction",
            )
        else:
            st.info(
                (
                    "No target sites enabled; occupancy is undefined rather "
                    "than zero evidence of engagement. Enable soluble or membrane target "
                    "sites in FcRn and target hypotheses, then run the simulation."
                )
            )
        st.caption(
            (
                "Effective 1:1 binding sites; soluble complex clearance "
                "and membrane internalisation remain separate "
                "assumptions."
            )
        )
elif page == "Dose and schedule simulator":
    if live_required():
        config = Scenario(**result["configuration"])
        st.dataframe(
            pd.DataFrame(
                [
                    {
                        "time_day": i * config.interval_days,
                        "route": config.route,
                        "dose_mg": config.dose_amount_mg(),
                    }
                    for i in range(config.dose_count)
                ]
            ),
            hide_index=True,
        )
        plot(
            result["curves"],
            ["administered_nmol", "drug_remaining_nmol", "eliminated_nmol"],
            "Administered = remaining + eliminated",
            "Amount (nmol)",
        )
        st.metric(
            "Maximum balance residual (nmol)", f"{result['summary']['max_mass_error_nmol']:.3g}"
        )
        st.caption(
            (
                "IV is an instantaneous venous bolus. Infusion and "
                "individual dose histories require further "
                "implementation."
            )
        )
elif page == "Population variability":
    st.write(
        (
            "A three-weight sensitivity grid, not a fitted "
            "population distribution or predictive interval."
        )
    )
    spread = number("population_spread_kg")
    if live_required():
        config = Scenario(**result["configuration"])
        weights = [config.weight_kg - spread, config.weight_kg, config.weight_kg + spread]
        if min(weights) < 40 or max(weights) > 150:
            st.error("Weight grid must stay within 40–150 kg exploration bounds.")
        else:
            comparison = result["curves"][["time_day"]].copy()
            for weight in sorted(set(weights)):
                run = cached_simulation(replace(config, weight_kg=weight).payload())
                comparison[f"{weight:g} kg"] = run["curves"].plasma_nmol_L.to_numpy()
            plot(
                comparison,
                [c for c in comparison if c != "time_day"],
                "Hypothetical weight scaling",
            )
            st.caption(
                (
                    "Absolute mg dosing is unchanged; mg/kg dosing changes "
                    "total dose with weight. No empirical covariate law is "
                    "estimated."
                )
            )
elif page == "Parameter sensitivity":
    st.info(
        (
            "Stored reference analysis over hypothetical ranges; "
            "these results are not recalculated by live controls."
        )
    )
    table = csv("results/sensitivity/sobol_rankings.csv")
    if table is not None:
        metric = st.selectbox("Sensitivity endpoint", table.metric.unique())
        selected = table[table.metric == metric]
        show_chart(
            px.bar(
                selected,
                x="parameter",
                y="ST",
                error_y="ST_conf",
                title="Sobol total effects, N=128; conditional screening",
            ),
            width="stretch",
        )
        st.dataframe(selected, hide_index=True)
    st.caption(
        (
            "Sensitivity is not identifiability. Ranges are "
            "uncalibrated; confidence widths and N64/N128 "
            "differences are retained."
        )
    )
elif page == "Bayesian uncertainty":
    st.info("Stored reduced mouse 7E3 terminal-phase inference; not a human whole-body posterior.")
    summary = json_artifact("results/bayesian/summary.json")
    if summary:
        st.json(summary["primary"])
        if summary["primary"]["diagnostics_thresholds_met"]:
            path = ROOT / "results/bayesian/primary_draws.npz"
            if path.exists():
                with np.load(path) as draws:
                    half = np.log(2) / np.exp(draws["log_rate"])
                show_chart(
                    px.histogram(
                        x=half,
                        labels={"x": "Mouse working terminal half-life (h)"},
                        title="Conditional posterior draws",
                    ),
                    width="stretch",
                )
            ppc = csv("results/bayesian/posterior_predictive.csv")
            if ppc is not None:
                show_chart(
                    px.scatter(
                        ppc,
                        x="time_h",
                        y="observed",
                        title="Five aggregate mouse observations; PPC is in-sample",
                    ),
                    width="stretch",
                )
        else:
            st.error(
                (
                    "Posterior diagnostics failed; uncertainty summaries "
                    "are not eligible for interpretation."
                )
            )
elif page == "Model comparison":
    st.info(
        (
            "A–E comparison is synthetic. A/B have no regional "
            "tissue operator. Transcriptomic model F is excluded."
        )
    )
    table = csv("results/experiments/synthetic_A_to_E_comparison.csv")
    if table is not None:
        truth = st.selectbox("Synthetic generating model", table.truth.unique())
        st.dataframe(table[table.truth == truth], hide_index=True, width="stretch")
        show_chart(
            px.bar(
                table[table.truth == truth],
                x="model",
                y="heldout_plasma_mae_log",
                title="All candidates, identical one-gain calibration budget",
            ),
            width="stretch",
        )
elif page == "Experimental validation":
    st.button(
        "Open coupled systemic-to-tissue workflow",
        on_click=navigate,
        args=("Systemic-to-tissue platform",),
    )
    st.caption(
        "The lab below explains the mathematical counterexample. Use the coupled "
        "workflow above for simulated or measured plasma and constrained assay selection."
    )
    render_tissue_lab(show_chart)
    st.divider()
    st.warning(
        "Usable independent human tissue observations: 0. Infliximab transfer is not validated."
    )
    table = csv("results/validation/human_summary_validation.csv")
    if table is not None:
        st.dataframe(table, hide_index=True, width="stretch")
        show_chart(
            px.bar(
                table,
                x="endpoint",
                y="predicted_over_observed",
                title="One held-out healthy Humira trial; aggregate summaries",
            ),
            width="stretch",
        )
    st.caption(
        (
            "Different endpoint denominators overlap. Three "
            "summaries are not three independent studies or "
            "individual concentration records."
        )
    )
    st.json(json_artifact("results/validation/cross_biologic_status.json") or {})
elif page == "ASUC clearance lab":
    render_asuc_lab(show_chart)
elif page == "Literature and parameter provenance":
    tabs = st.tabs(["Controls", "Model parameters", "Datasets", "Literature"])
    with tabs[0]:
        st.dataframe(parameter_table(), hide_index=True, width="stretch")
    for tab, table_path in zip(
        tabs[1:],
        [
            "data/metadata/parameter_registry.csv",
            "data/metadata/dataset_registry.csv",
            "research/literature_registry.csv",
        ],
    ):
        with tab:
            table = csv(table_path)
            if table is not None:
                if table_path == "data/metadata/dataset_registry.csv":
                    table.insert(
                        1,
                        "local_status",
                        table.local_path.map(
                            lambda name: "Present" if (ROOT / name).is_file() else "Not downloaded"
                        ),
                    )
                st.dataframe(table, hide_index=True, width="stretch")
elif page == "Data and system status":
    sources = source_inventory(ROOT)
    artifacts = artifact_inventory(ROOT)
    required_ok = sources.status.eq("Verified").all()
    artifacts_ok = artifacts.status.eq("Ready").all()
    if required_ok and artifacts_ok:
        st.success("All required benchmark sources and stored dashboard analyses are ready.")
    else:
        st.warning("Some sources or stored analyses need attention; live simulations still work.")
    st.subheader("Required benchmark sources")
    st.dataframe(sources, hide_index=True, width="stretch")
    st.caption(
        "Mouse 7E3 benchmark: 174 aggregate observations across 24 profiles. "
        "Human benchmark: five published aggregate endpoints across two trials. "
        "These files contain no patient-level records or independent human tissue observations."
    )
    st.subheader("Stored chart data")
    st.dataframe(artifacts, hide_index=True, width="stretch")
    st.subheader("Optional sources and historical retrieval records")
    st.dataframe(optional_inventory(ROOT), hide_index=True, width="stretch")
    st.caption(
        "Local status is checked now. A historical retrieval flag does not mean a file is in "
        "this checkout. Missing optional papers, atlases and candidate datasets do not block "
        "the supported benchmark. TAURUS matrices and human tissue data remain unavailable."
    )
    with st.expander("Restore missing reference analyses"):
        st.markdown(
            "In WSL2 Ubuntu, from the repository directory, run the commands below. "
            "They retrieve the pinned public benchmark and regenerate the stored analysis."
        )
        st.code("bash scripts/install.sh\nmake reproduce", language="bash")
elif page == "User guide":
    st.markdown((ROOT / "docs/dashboard_guide.md").read_text(encoding="utf-8"))
    st.download_button(
        "Download the user guide",
        (ROOT / "docs/dashboard_guide.md").read_bytes(),
        "InflammaPBPK-user-guide.md",
        "text/markdown",
    )

with st.expander("Whole-body scaffold configuration and numerical audit"):
    st.json(result["configuration"])
    st.json(result["summary"])
    st.download_button(
        "Download displayed configuration",
        json.dumps(result["configuration"], indent=2),
        "inflammappbpk_configuration.json",
        "application/json",
    )
    st.download_button(
        "Download simulated concentrations and mass audit",
        result["curves"].to_csv(index=False),
        "inflammappbpk_exploratory.csv",
        "text/csv",
    )
    st.download_button(
        "Download compartment inventories",
        result["states"].to_csv(index=False),
        "inflammappbpk_compartments.csv",
        "text/csv",
    )

with st.expander("Whole-body scaffold control provenance and bounds"):
    st.dataframe(parameter_table(), hide_index=True, width="stretch")
    st.caption(
        (
            "Exploration bounds are computational guardrails. "
            "Unestablished kinetics, geometry and disease modifiers "
            "require independent evidence before predictive use."
        )
    )
