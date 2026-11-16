"""Interactive counterexample and sampling design, separated from clinical validation."""

import json
from dataclasses import asdict, replace

import numpy as np
import pandas as pd
import plotly.express as px
import streamlit as st

from inflammappbpk.paths import project_root
from inflammappbpk.tissue_exposure import TissueParameters, equivalent_parameters, simulate


@st.fragment
def render_tissue_lab(show_chart):
    st.subheader("Tissue-exposure research lab", anchor=False)
    st.caption(
        "Synthetic identifiability experiment · separate from the sidebar whole-body scenario. "
        "No patient data were fitted. All local rates and assay settings are hypothetical."
    )
    st.write(
        "Can the same biopsy result hide different free-drug exposure? This local model "
        "separates free drug, reversibly bound drug and internalisation, then models "
        "what an assay would detect."
    )
    st.mermaid_chart(
        "flowchart LR\nP[Prescribed plasma] --> F[Free tissue drug]\n"
        "F --> B[Bound drug]\nB --> F\nF --> E[Local exit]\nB --> I[Internalised loss]\n"
        "P --> A[Assay: blood contribution + recovered free and bound]\n"
        "F --> A\nB --> A\nF --> X[Independent calibrated free-drug readout]",
        alt="Local tissue model and the distinct signals sampled by each assay",
    )
    q = st.slider(
        "Candidate internalisation rate (per day)",
        0.005,
        0.060,
        0.060,
        0.001,
        key="tissue_lab_internalisation",
    )
    weight = st.slider(
        "Assay detection of bound relative to free drug",
        0.0,
        1.0,
        1.0,
        0.1,
        key="tissue_lab_bound_detection",
    )
    half = st.select_slider(
        "Prescribed plasma half-life (days)",
        [8.75, 14.0, 21.0, 26.0],
        value=26.0,
        key="tissue_lab_half",
    )
    base = replace(TissueParameters(), bound_detection=weight)
    a, b = equivalent_parameters(base, 0.005), equivalent_parameters(base, q)
    times = np.linspace(0, 56, 225)
    ref, candidate = simulate(a, times, half), simulate(b, times, half)
    left, right = st.columns(2)
    left.metric(
        "Free AUC: reference / candidate",
        f"{ref.free_auc.iloc[-1] / candidate.free_auc.iloc[-1]:.2f}×",
    )
    right.metric(
        "Largest assay difference (hypothetical µg/mL)",
        f"{(ref.biopsy - candidate.biopsy).abs().max():.3g}",
    )
    curves = pd.concat([ref.assign(model="Reference"), candidate.assign(model="Candidate")])
    for channel, title in [
        ("biopsy", "What the assay sees"),
        ("free", "Latent free tissue exposure"),
    ]:
        show_chart(
            px.line(
                curves,
                x="day",
                y=channel,
                color="model",
                title=title,
                labels={"day": "Days", channel: "Hypothetical µg/mL"},
            )
        )
    st.caption(
        "At equal detection (1.0), the total-biopsy curves coincide for this family. "
        "Known differential detection can distinguish them. Actual assay selectivity "
        "must be measured; free drug is not interchangeable with receptor occupancy or efficacy."
    )
    with st.expander("Inspect the two models and download trajectories"):
        st.dataframe(
            pd.DataFrame([asdict(a), asdict(b)], index=["Reference", "Candidate"]),
            alt="Hypothetical model rates and assay settings",
        )
        st.download_button(
            "Download tissue lab trajectories",
            curves.to_csv(index=False),
            "synthetic_tissue_trajectories.csv",
            "text/csv",
        )
    root = project_root()
    path = root / "results/tissue_identifiability/finding.json"
    if not path.exists():
        st.info("Run scripts/tissue_identifiability.py to generate the saved design screen.")
        return
    report = json.loads(path.read_text("utf-8"))
    st.subheader("Which measurement resolves the ambiguity?", anchor=False)
    st.write(
        "In the saved benchmark, total-biopsy observations identify four of five local "
        "rate directions. Adding one calibrated free-drug observation restores local rank "
        "when assay recovery and blood contribution are known. Unknown assay quantities "
        "leave unresolved directions: assay calibration is part of the experiment."
    )
    ranks = []
    for key, label in [
        ("biopsy_only_sensitivity", "Biopsy; known assay"),
        ("biopsy_plus_free_sensitivity", "Biopsy + free; known assay"),
        ("unknown_assay_biopsy_sensitivity", "Biopsy; unknown assay"),
        ("unknown_assay_plus_free_sensitivity", "Biopsy + free; unknown assay"),
    ]:
        item = report[key]
        ranks.append(
            {
                "Experiment": label,
                "Local rank": item["rank"],
                "Unknown parameters": item["parameters"],
            }
        )
    st.dataframe(
        pd.DataFrame(ranks),
        hide_index=True,
        alt="Local sensitivity ranks with and without assay calibration",
    )
    ranking = pd.read_csv(path.with_name("design_ranking.csv"))
    show_chart(
        px.line(
            ranking.sort_values("day"),
            x="day",
            y="worst_case_separation",
            color="channel",
            title="Saved sampling screen · 12 hypothetical backgrounds",
            labels={"day": "Days", "worst_case_separation": "Signal separation score"},
        )
    )
    st.caption(
        "Separate saved experiment: 15% proportional noise plus 0.1 µg/mL noise floor; "
        "equal errors for free and bound channels are assumed. This score is not power "
        "or a clinical sampling recommendation. Sidebar and lab sliders do not rerun this screen."
    )
    with st.expander("Robustness, limitations and research protocol"):
        st.dataframe(
            pd.DataFrame(report["noise_sensitivity"]),
            hide_index=True,
            alt="Candidate sampling times under nine noise assumptions",
        )
        st.json(report)
        st.markdown((root / "research/tissue_exposure_protocol.md").read_text("utf-8"))
    st.download_button(
        "Download tissue experiment report",
        path.read_bytes(),
        "tissue_identifiability.json",
        "application/json",
    )
    with st.expander("New published systemic PK benchmarks and data template"):
        benchmark = root / "data/benchmarks/vedolizumab_japanese_aggregate_pk.csv"
        if benchmark.exists():
            facts = pd.read_csv(benchmark)
            st.caption(
                "22 aggregate endpoints extracted from Parikh et al. 2026, Tables S1/S2. "
                "Predictions belong to that published model, not this application. "
                "These are systemic benchmarks, not patient-level tissue data; cohort "
                "overlap must be checked before calibration or validation."
            )
            st.dataframe(
                facts[
                    [
                        "population",
                        "dose_mg",
                        "endpoint",
                        "observed_mean",
                        "published_model_prediction",
                        "unit",
                        "original_source",
                    ]
                ],
                hide_index=True,
                alt="Published Japanese vedolizumab PK endpoints",
            )
            st.link_button("Read the source study", "https://doi.org/10.1007/s40262-026-01682-w")
            st.download_button(
                "Download attributed systemic benchmarks",
                benchmark.read_bytes(),
                "vedolizumab_japanese_aggregate_pk.csv",
                "text/csv",
            )
        template = root / "data/templates/tissue_exposure_samples.csv"
        st.download_button(
            "Download empty tissue-data template",
            template.read_bytes(),
            "tissue_exposure_samples.csv",
            "text/csv",
        )
