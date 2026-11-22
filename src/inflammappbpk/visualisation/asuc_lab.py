"""ASUC clearance lab: true vs estimated infliximab clearance for one virtual patient.

Synthetic. The page simulates a single virtual patient from the nested truth models
of the ASUC study and applies the published PREDICT-UC estimator to the simulated
serum levels. It is not a dosing tool.
"""

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from inflammappbpk.asuc import SYNTHETIC_NOTICE
from inflammappbpk.asuc.estimators import (
    EstimatorConfig,
    estimate_windows,
    estimator_v1,
    predose_clearance,
    q_readings,
)
from inflammappbpk.asuc.parameters import value
from inflammappbpk.asuc.truth_models import TruthParameters, restrict_to_model, simulate
from inflammappbpk.asuc.vpop import SALVAGE_DAY, SAMPLE_DAYS


@st.cache_data(max_entries=32, show_spinner=False)
def _simulate(settings):
    s = dict(settings)
    v1 = float(estimator_v1(s["weight"], s["female"])) * s["v1_scale"]
    parameters = restrict_to_model(
        TruthParameters(
            cl=s["cl"],
            v1=v1,
            v2=s["v2"],
            q=s["q"],
            rc0=value("ASUC_BER_BMAX"),
            qt=s["qt"],
            kp=value("ASUC_KP"),
            rt0=s["rt0"],
            kss_t=value("ASUC_KSS_T"),
            kint_t=value("ASUC_KINT_T"),
            kdeg_t=value("ASUC_KDEG_T"),
            cl_bleed=s["cl_bleed"],
            k_shed=s["k_shed"],
        ),
        s["model"],
    )
    doses = np.array([[s["dose"] * s["weight"], s["salvage"] * s["weight"]]])
    grid = np.unique(np.r_[np.linspace(0, 7, 141), SAMPLE_DAYS])
    truth = simulate(parameters, [0.0, SALVAGE_DAY], doses, grid)
    columns = [truth.index(day) for day in SAMPLE_DAYS]
    rows = []
    for label, q in q_readings().items():
        config = EstimatorConfig().with_q(q)
        for omit in (False, True):
            entered = doses.copy()
            if omit:
                entered[:, 1] = 0.0
            estimates = estimate_windows(
                SAMPLE_DAYS,
                truth.serum[:, columns],
                [0.0, SALVAGE_DAY],
                entered,
                s["weight"],
                s["female"],
                config,
            )
            rows.append(
                {
                    "Estimator Q read as": label,
                    "Salvage dose in estimator input": "omitted" if omit else "entered",
                    "Day 3 (L/day)": float(estimates["day3"][0]),
                    "Day 7 (L/day)": float(estimates["day7"][0]),
                    "Early, days 1-7 (L/day)": float(estimates["early"][0]),
                }
            )
    oracle = {name: float(v[0]) for name, v in truth.oracle_clearance(0.0, 7.0).items()}
    curve = pd.DataFrame({"day": grid, "serum": truth.serum[0]})
    samples = pd.DataFrame({"day": SAMPLE_DAYS, "serum": truth.serum[0, columns]})
    return curve, samples, pd.DataFrame(rows), oracle, v1


@st.fragment
def render_asuc_lab(show_chart):
    st.subheader("ASUC clearance lab", anchor=False)
    st.warning(SYNTHETIC_NOTICE)
    st.write(
        "One virtual patient with acute severe ulcerative colitis. The **true** clearance is "
        "set below. The **estimated** clearance is what the published PREDICT-UC method returns "
        "from the simulated serum levels, with V1, V2 and Q fixed as printed in the paper."
    )
    left, right = st.columns(2)
    with left:
        model = st.selectbox(
            "Truth model",
            ["M0", "M1", "M2", "M3"],
            key="asuc_model",
            help="M0 linear; M1 + serum TNF binding; M2 + colon tissue target; M3 + faecal loss.",
        )
        cl = st.slider("True clearance (L/day)", 0.1, 1.5, 0.4, 0.05, key="asuc_cl")
        q = st.select_slider(
            "True intercompartmental clearance Q (L/day)",
            [0.1, 0.1668, 0.25, 0.344, 0.5, 0.74, 1.2, 2.2, 4.0, 7.14],
            value=0.5,
            key="asuc_q",
            help="Published infliximab models: median 0.74, inter-quartile range 0.15-2.2 L/day.",
        )
        v2 = st.select_slider(
            "True peripheral volume (L)", [1.64, 2.5, 4.13], value=4.13, key="asuc_v2"
        )
        v1_scale = st.slider(
            "True V1 relative to the estimator's formula", 0.8, 2.0, 1.0, 0.05, key="asuc_v1_scale"
        )
    with right:
        weight = st.slider("Body weight (kg)", 40.0, 150.0, 75.0, 1.0, key="asuc_weight")
        female = st.toggle("Female", value=False, key="asuc_female")
        albumin = st.slider(
            "Day-0 albumin (g/L), for the pre-dose formula",
            12.0,
            45.0,
            27.0,
            0.5,
            key="asuc_albumin",
        )
        dose = st.radio("First dose (mg/kg)", [5.0, 10.0], horizontal=True, key="asuc_dose")
        salvage = st.radio(
            f"Salvage dose on day {SALVAGE_DAY:g} (mg/kg)",
            [0.0, 5.0, 10.0],
            horizontal=True,
            key="asuc_salvage",
        )
    qt = rt0 = cl_bleed = k_shed = 0.0
    if model in {"M2", "M3"}:
        rt0 = st.select_slider(
            "Colon tissue target (nM), hypothesis",
            [0.46, 5.0, 20.0, 100.0, 300.0],
            value=0.46,
            key="asuc_rt0",
        )
        qt = value("ASUC_QT")
    if model == "M3":
        cl_bleed = st.slider(
            "Serum lost to the lumen by bleeding (L/day), hypothesis",
            0.0,
            0.15,
            0.02,
            0.005,
            key="asuc_bleed",
        )
        k_shed = st.slider(
            "Shedding of free tissue drug (per day), hypothesis",
            0.0,
            5.0,
            0.3,
            0.1,
            key="asuc_shed",
        )
    settings = tuple(
        sorted(
            dict(
                model=model,
                cl=cl,
                q=q,
                v2=v2,
                v1_scale=v1_scale,
                weight=weight,
                female=female,
                dose=dose,
                salvage=salvage,
                qt=qt,
                rt0=rt0,
                cl_bleed=cl_bleed,
                k_shed=k_shed,
            ).items()
        )
    )
    curve, samples, table, oracle, v1 = _simulate(settings)
    figure = go.Figure()
    figure.add_trace(go.Scatter(x=curve.day, y=curve.serum, mode="lines", name="Simulated serum"))
    figure.add_trace(
        go.Scatter(
            x=samples.day,
            y=samples.serum,
            mode="markers",
            name="Samples (days 1, 3, 5, 7)",
            marker={"size": 10},
        )
    )
    figure.update_layout(
        title="Synthetic serum infliximab, one virtual patient",
        xaxis_title="Days after first infusion",
        yaxis_title="Serum infliximab (ug/mL)",
    )
    show_chart(figure, width="stretch")
    a, b, c = st.columns(3)
    a.metric("True clearance, days 0-7 (L/day)", f"{oracle['total']:.2f}")
    printed = table[
        (table["Estimator Q read as"] == "0.1668 L/day")
        & (table["Salvage dose in estimator input"] == "entered")
    ].iloc[0]
    b.metric(
        "Estimated, day-3 window (L/day)",
        f"{printed['Day 3 (L/day)']:.2f}",
        delta=f"{100 * (printed['Day 3 (L/day)'] / oracle['total'] - 1):+.0f}% vs true",
        delta_color="off",
    )
    c.metric("Pre-dose formula (L/day)", f"{float(predose_clearance(albumin, female)):.2f}")
    st.caption(
        f"True V1 {v1:.2f} L. On-treatment cut-off {value('ASUC_CUT_ONTREATMENT')} L/day; pre-dose "
        f"cut-off {value('ASUC_CUT_PREDOSE')} L/day. An estimate at the lower search bound (0.005) "
        "means that reading of Q cannot fit the simulated levels at all."
    )
    st.dataframe(table.round(3), hide_index=True, width="stretch")
    st.caption(
        "True clearance by pathway (L/day): "
        + ", ".join(
            f"{name.replace('_', ' ')} {v:.3f}" for name, v in oracle.items() if name != "total"
        )
        + ". Protocol and results: docs/asuc/."
    )
