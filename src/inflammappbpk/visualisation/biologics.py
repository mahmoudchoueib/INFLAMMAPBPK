"""Multi-biologic comparison with explicit model coverage and source populations."""

from pathlib import Path

import pandas as pd
import plotly.express as px
import streamlit as st

from inflammappbpk.molecules.catalogue import biologic_catalogue, terminal_profiles
from inflammappbpk.paths import data_root


def render_biologics(show_chart):
    table = biologic_catalogue()
    st.subheader("UC and Crohn’s biologics", anchor=False)
    st.write(
        "Compare targets, indications and reported pharmacokinetics across nine biologics. "
        "Sources are labelled by jurisdiction and population; reviewed 11 November 2026."
    )
    indication = st.segmented_control(
        "Indication filter",
        ["All", "UC", "Crohn’s", "Both UC and Crohn’s"],
        default="All",
        key="biologic_indication",
        width="stretch",
    )
    filtered = table
    if indication == "UC":
        filtered = table[table.UC]
    elif indication == "Crohn’s":
        filtered = table[table.CD]
    elif indication == "Both UC and Crohn’s":
        filtered = table[table.UC & table.CD]
    st.dataframe(
        filtered[
            [
                "biologic",
                "brand",
                "target",
                "format",
                "UC",
                "CD",
                "indication_scope",
                "route_context",
                "reported_half_life",
            ]
        ],
        hide_index=True,
        width="stretch",
        alt="Biologic targets, jurisdictions, IBD indications and reported half-lives",
    )
    names = st.multiselect(
        "Compare reference kinetics",
        filtered.biologic.tolist(),
        default=[
            n
            for n in ["adalimumab", "vedolizumab", "ustekinumab", "risankizumab"]
            if n in filtered.biologic.values
        ],
        key="biologic_comparison",
    )
    days = st.slider("Reference horizon (days)", 14, 168, 84, 7, key="reference_pk_days")
    st.caption(
        "Terminal-phase reference only: each curve starts at 100%. Half-life summaries "
        "come from different studies and populations. These are not dose-response, "
        "whole-body exposure, clinical efficacy or treatment-ranking predictions."
    )
    if names:
        curves = terminal_profiles(names, days)
        show_chart(
            px.line(
                curves,
                x="time_day",
                y=names,
                title="Reported terminal kinetics · normalised reference",
                labels={
                    "time_day": "Days into terminal phase",
                    "value": "Concentration relative to starting value (%)",
                    "variable": "Biologic",
                },
            )
        )
        st.dataframe(
            table[table.biologic.isin(names)][
                [
                    "biologic",
                    "half_life_days",
                    "reported_half_life",
                    "pk_population",
                    "pk_source",
                    "model_status",
                ]
            ],
            hide_index=True,
            column_config={"pk_source": st.column_config.LinkColumn("PK source")},
        )
        st.download_button(
            "Download reference curves",
            curves.to_csv(index=False),
            "biologic_terminal_reference.csv",
            "text/csv",
        )
    else:
        st.info("Choose at least one biologic to draw a reference curve.")
    st.download_button(
        "Download full biologic evidence catalogue",
        table.to_csv(index=False),
        "biologic_evidence_catalogue.csv",
        "text/csv",
    )
    with st.expander("Published clearance, volume, absorption and exposure data"):
        parameters = pd.read_csv(data_root() / "benchmarks/biologic_pk_parameters.csv")
        st.caption(
            "Original units, population and statistic are retained. These additional "
            "facts are not silently substituted into the whole-body model. "
            "A terminal half-life need not equal ln(2) × Vss / CL in a multicompartment model."
        )
        st.dataframe(
            parameters,
            hide_index=True,
            column_config={"source_url": st.column_config.LinkColumn("Source")},
        )
        st.download_button(
            "Download published PK inputs",
            parameters.to_csv(index=False),
            "biologic_pk_parameters.csv",
            "text/csv",
        )
    st.info(
        "Whole-body ADME remains an exploratory adalimumab/infliximab scaffold. "
        "The systemic-to-tissue platform adds sourced systemic PK for adalimumab, vedolizumab, "
        "ustekinumab and risankizumab, with explicit evaluation status. Integrin, p40 and p19 "
        "mechanisms need separate binding/trafficking models. Certolizumab has no Fc region."
    )
    review = Path(__file__).resolve().parents[3] / "research/multi_biologic_review.md"
    if review.exists():
        with st.expander("Tissue studies, contradictory findings and supplementary data"):
            st.markdown(review.read_text("utf-8"))
            facts = pd.read_csv(
                review.parents[1] / "data/benchmarks/vedolizumab_tissue_summaries.csv"
            )
            st.dataframe(facts, hide_index=True)
            st.download_button(
                "Download attributed vedolizumab tissue summaries",
                facts.to_csv(index=False),
                "vedolizumab_tissue_summaries.csv",
                "text/csv",
            )
