"""Research-facing ADME and evidence pages for the Streamlit workspace."""

import json
from html import escape
from pathlib import Path

import pandas as pd
import streamlit as st

from inflammappbpk.visualisation.evidence import PRIORITIES, source_catalogue
from inflammappbpk.visualisation.journey import (
    POOL_COLORS,
    POOL_NAMES,
    balance_figure,
    body_map,
    exposure_figure,
    inventory,
    pathway_svg,
    tissue_heatmap,
)
from inflammappbpk.visualisation.scene import render_scene

STAGES = {
    "Absorption": (
        "01 / Absorption · entering the circulation",
        "For SC administration, drug leaves a depot at the configured first-order rate. "
        "The bioavailable fraction enters lymph and then venous blood; the remainder enters "
        "the model’s loss sink. IV bolus enters venous blood immediately and bypasses the depot. "
        "This whole-body scaffold does not implement infusion. The separate systemic-to-tissue "
        "platform supports IV infusion and repeated dosing for its sourced systemic models.",
    ),
    "Distribution": (
        "02 / Distribution · reaching the intestinal tissue",
        "Venous blood passes through the lung, then arterial blood supplies organs. Drug "
        "exchanges between vascular and interstitial spaces; lymph returns interstitial drug "
        "to blood. Intestinal and splenic venous return passes through liver. The displayed "
        "tissue concentration is free interstitial antibody, not a biopsy-homogenate prediction.",
    ),
    "Metabolism": (
        "03 / Metabolism · degradation or FcRn rescue",
        "Cellular uptake moves antibody into endosomes. FcRn binding protects a fraction "
        "and returns it to the vascular space. Unprotected drug is degraded. Soluble target "
        "complex clearance and membrane complex internalisation provide additional removal "
        "routes when target sites are enabled. Their rates remain research assumptions.",
    ),
    "Elimination": (
        "04 / Elimination · what the model actually records",
        "The cumulative eliminated/lost pool combines endosomal degradation, target-complex "
        "removal and non-bioavailable SC loss. This model has no separate urinary or faecal "
        "excretion states. It therefore cannot show intact antibody leaving through kidney "
        "or bile. The E stage is a lumped removal account, not a measured excretion pathway.",
    ),
}


def render_journey(result, show_chart):
    st.subheader("The antibody’s journey", anchor=False)
    st.caption(
        "Play inside the scene for smooth animation. Pause or release its time slider to "
        "update the exact snapshot, body map and chart markers below."
    )
    fingerprint = result["summary"]["configuration_sha256"]
    if st.session_state.get("journey_configuration") != fingerprint:
        st.session_state["journey_frame"] = min(17, len(result["curves"]) - 1)
        st.session_state["journey_last_frame"] = st.session_state["journey_frame"]
        st.session_state["journey_configuration"] = fingerprint

    @st.fragment
    def timeline():
        curves, config = result["curves"], result["configuration"]
        if "journey_frame" not in st.session_state:
            st.session_state["journey_frame"] = int(st.session_state.get("journey_last_frame", 17))
        index = st.slider(
            "Detailed snapshot time",
            min_value=0,
            max_value=len(curves) - 1,
            key="journey_frame",
            format="Sample %d",
            help="Samples follow the solver’s time grid, including dose times.",
        )
        st.session_state["journey_last_frame"] = index
        row = curves.iloc[index]
        pools = inventory(result).iloc[index]
        administered = float(row.administered_nmol)
        eliminated_pct = 100 * row.eliminated_nmol / administered if administered > 0 else 0
        region_column = config["region"] + "_free_interstitial_nmol_L"
        st.caption(
            f"SELECTED SNAPSHOT · DAY {row.time_day:.2f} / {curves.time_day.max():g} · "
            f"{row.time_h:.1f} hours after the first administration"
        )
        for column, label, value, unit in zip(
            st.columns(4),
            [
                "Venous plasma",
                config["region"].replace("_", " ").capitalize() + " · free",
                "Drug remaining",
                "Eliminated / lost",
            ],
            [row.plasma_nmol_L, row[region_column], row.drug_remaining_nmol, eliminated_pct],
            ["nmol/L", "nmol/L", "nmol", "% of given dose"],
        ):
            column.metric(label, f"{value:.2f}", help=unit, border=True)
            column.caption(unit)

        render_scene(result, index)
        left, right = st.columns([1.4, 1], gap="medium")
        with left, st.container(border=True):
            st.markdown("**ADME pathway**")
            st.caption("Solver-derived amounts · conceptual transport links")
            with st.container(key="journey_canvas"):
                st.iframe(pathway_svg(result, index), height=330, alt="ADME transport pathway")
            st.caption(
                "Moving dashes indicate direction only; their speed and size do not encode flux."
            )
            stage = st.segmented_control(
                "Explore an ADME stage",
                list(STAGES),
                default="Absorption",
                key="adme_stage",
                selection_mode="single",
                width="stretch",
            )
            title, description = STAGES[stage or "Absorption"]
            st.html(
                '<div class="stage-note"><strong>'
                + escape(title)
                + "</strong>"
                + escape(description)
                + "</div>"
            )
        with right, st.container(border=True):
            st.markdown("**Inside the body**")
            st.caption("Free interstitial antibody · nmol/L")
            with st.container(key="anatomy_canvas"):
                st.iframe(body_map(result, index), height=360, alt="Schematic tissue exposure map")
            st.caption(
                "Stylised compartments. Colours share one scale across organs and time; "
                "dot size is fixed. Values are hypothetical tissue exposure."
            )

        a, b = st.columns(2, gap="medium")
        with a, st.container(border=True):
            show_chart(exposure_figure(result, index))
            st.caption(
                "Compare plasma with the two intestinal interstitial regions. "
                "Vertical markers identify the selected sample and administrations."
            )
        with b, st.container(border=True):
            show_chart(balance_figure(result, index))
            st.caption(
                "Disjoint drug pools sum to administered amount. Recycling is a repeatable "
                "flux and is excluded from this stacked inventory."
            )

        with st.container(border=True):
            show_chart(tissue_heatmap(result))
            st.caption(
                "Compare the timing and magnitude of free interstitial exposure across "
                "all model organs. This is simulated exposure, not observed tissue data."
            )
        with st.expander("Exact inventory at the selected time"):
            table = pd.DataFrame(
                {
                    "Drug pool": POOL_NAMES,
                    "Amount (nmol)": [pools[name] for name in POOL_NAMES],
                    "Colour": POOL_COLORS,
                }
            )
            st.dataframe(
                table.drop(columns="Colour"),
                hide_index=True,
                alt="Mutually exclusive drug inventories at the selected simulation time",
            )
            residual = float(pools[POOL_NAMES].sum() - administered)
            st.caption(
                f"Inventory balance residual: {residual:.3g} nmol. "
                "No target sites enabled means target occupancy is undefined."
            )

    timeline()
    with st.container(border=True):
        st.markdown("**What are we trying to achieve?**")
        st.write(
            "Test whether externally supported regional inflammation physiology improves "
            "predictions of intestinal anti-TNF exposure over a reference model, while "
            "preserving the plasma fit and a conservative drug balance."
        )
        st.info(
            "Next decisive evidence: independent, paired intestinal biopsy and serum "
            "measurements with known dose history, sampling times and assay recovery. "
            "The current human tissue prediction claim remains unvalidated.",
            icon=":material/science:",
        )
    render_discovery(Path(__file__).resolve().parents[3], show_chart)


def render_discovery(root, show_chart):
    st.subheader("How the research system fits together", anchor=False)
    st.mermaid_chart(
        (root / "docs/system_map.mmd").read_text("utf-8"),
        alt="Evidence, conservative PBPK solver, assay validation and experiment design",
    )
    path = root / "results/discovery/finding.json"
    if not path.exists():
        st.info("Run scripts/research_discovery.py to generate the reproducible hypothesis screen.")
        return
    report = json.loads(path.read_text("utf-8"))
    best = report["best"]
    st.subheader("Research lead: tissue changes that plasma could miss", anchor=False)
    st.caption(
        report["classification"] + ". This saved screen is separate from the current scenario."
    )
    a, b, c = st.columns(3)
    a.metric("Selected tissue AUC change", f"{best['tissue_auc_change_pct']:+.1f}%")
    b.metric("Plasma AUC change", f"{best['plasma_auc_change_pct']:+.2f}%")
    c.metric("Background checks", str(len(report["robustness"])))
    st.write(
        f"In the {best['region'].replace('_', ' ')} fixture, permeability "
        f"×{best['permeability']:g} and lymph ×{best['lymph']:g} produce this difference. "
        + report["limitations"]
    )
    with st.expander("Full grid, selection rule and reproducible results"):
        st.write(report["design"] + ". " + report["selection_rule"])
        st.caption(report["threshold_status"])
        table = pd.read_csv(path.with_name("transport_grid.csv"))
        st.dataframe(table, hide_index=True)
        st.dataframe(pd.DataFrame(report["robustness"]), hide_index=True)
        st.download_button(
            "Download all screened scenarios",
            table.to_csv(index=False),
            "transport_grid.csv",
            "text/csv",
        )
    st.info(report["next_experiment"])


def render_evidence(root: Path):
    catalogue = source_catalogue(root)
    curation_path = root / "data/metadata/chunk3_curation.json"
    curation = json.loads(curation_path.read_text("utf-8")) if curation_path.is_file() else {}
    counts = [
        ("Mouse aggregate records", curation.get("animal_rows", "—")),
        ("Human summary endpoints", curation.get("human_summary_rows", "—")),
        ("Held-out human trials", curation.get("independent_heldout_human_studies", "—")),
        ("Independent human tissue rows", curation.get("usable_independent_tissue_rows", "—")),
    ]
    for col, (label, count) in zip(st.columns(4), counts):
        col.metric(label, str(count), border=True)
    st.caption(
        "Counts are from the saved curation audit, not independent patients. "
        "Current local file availability is checked separately below."
    )
    st.subheader("What we have so far", anchor=False)
    cards = [
        (
            "PUBLIC BENCHMARK",
            "Mouse 7E3 · OSP",
            "Pinned model source, reports and 174 aggregate "
            "observations across 24 profiles; includes tissue and FcRn-knockout comparisons.",
            "Mouse radiolabel signal is not independent human free-interstitial validation.",
        ),
        (
            "HUMAN AGGREGATES",
            "Adalimumab plasma PK",
            "Five published NCA summary endpoints "
            "from two healthy trials: two calibration endpoints and three from one held-out trial.",
            "No individual human concentration–time records; endpoints are correlated.",
        ),
        (
            "REGULATORY / STRUCTURE",
            "Humira & minimal PBPK",
            "EMA Humira information supplies "
            "regimen/PK descriptors. The Cao et al. minimal PBPK primary equations were checked.",
            "Regulatory averages and model equations do not validate whole-body tissue parameters.",
        ),
        (
            "TISSUE CANDIDATES",
            "ATLAS & Yoshihara",
            "Study metadata and abstracts identify "
            "potential intestinal anti-TNF datasets and guide data requests.",
            "No usable paired dose/time/assay-normalised human tissue observations obtained.",
        ),
        (
            "MECHANISTIC CONTEXT",
            "TAURUS & molecular resources",
            "TAURUS article/metadata are "
            "recorded; GEO, Atlas, UniProt, HPA, ChEMBL and structure candidates are tracked.",
            "No TAURUS matrix acquired. Expression and sequence annotations are not kinetic rates.",
        ),
        (
            "GENERATED ANALYSES",
            "Simulation & inference artifacts",
            "Local calibration, "
            "sensitivity, mouse posterior and synthetic comparisons support model investigation.",
            "Generated model outputs are not new experimental observations.",
        ),
    ]
    for start in range(0, len(cards), 3):
        for col, (tag, title, body, limitation) in zip(st.columns(3), cards[start : start + 3]):
            with col:
                st.html(
                    '<div class="evidence-card"><div class="tag">'
                    + escape(tag)
                    + "</div><h3>"
                    + escape(title)
                    + "</h3><p>"
                    + escape(body)
                    + '</p><div class="limit">'
                    + escape(limitation)
                    + "</div></div>"
                )

    st.subheader("Source catalogue", anchor=False)
    st.write(
        "Acquisition manifests and the dataset registry are combined by local file path. "
        "A historical retrieval record can coexist with a file missing from this checkout."
    )
    filter_col, search_col = st.columns([1.2, 1], vertical_alignment="bottom")
    status = filter_col.segmented_control(
        "Local availability",
        ["All sources", "Present", "Missing locally"],
        default="All sources",
        key="source_availability",
        width="stretch",
    )
    query = search_col.text_input(
        "Find a source", key="source_search", placeholder="Study, molecule, identifier or file…"
    )
    filtered = catalogue.copy()
    if status == "Present":
        filtered = filtered[filtered["Available here"] == "Present"]
    elif status == "Missing locally":
        filtered = filtered[filtered["Available here"] != "Present"]
    if query:
        mask = (
            filtered.astype(str)
            .apply(lambda col: col.str.contains(query, case=False, regex=False))
            .any(axis=1)
        )
        filtered = filtered[mask]
    st.caption(
        f"{len(filtered)} of {len(catalogue)} source files shown · "
        f"{int(catalogue['Available here'].eq('Present').sum())} currently present"
    )
    st.dataframe(
        filtered[
            [
                "Source",
                "Available here",
                "Description / use",
                "Source URL",
                "Local file",
                "Historical record",
                "Size (KB)",
                "Provenance records",
                "Recorded SHA256",
            ]
        ],
        hide_index=True,
        height=390,
        width="stretch",
        column_config={
            "Source URL": st.column_config.LinkColumn("Original source"),
            "Description / use": st.column_config.TextColumn(width="large"),
        },
        alt="Research source catalogue with current file presence and historical provenance",
    )
    st.download_button(
        "Download complete source catalogue",
        catalogue.to_csv(index=False),
        "inflammappbpk_source_catalogue.csv",
        "text/csv",
        icon=":material/download:",
    )
    st.caption(
        "Present means a file exists here; it is not a content, licence or checksum "
        "verification. Data and system status verifies required benchmark checksums. "
        "Public access does not establish redistribution rights."
    )
    literature_path = root / "research/literature_registry.csv"
    if literature_path.is_file():
        with st.expander("Full literature register and verification status"):
            literature = pd.read_csv(literature_path, dtype=str).fillna("")
            st.dataframe(
                literature,
                hide_index=True,
                width="stretch",
                height=300,
                column_config={"source_url": st.column_config.LinkColumn("Original source")},
                alt="Complete literature register including unverified references and limitations",
            )
            st.download_button(
                "Download literature register",
                literature.to_csv(index=False),
                "inflammappbpk_literature_register.csv",
                "text/csv",
            )
            st.caption(
                "Unverified identifiers and supplied bibliographic descriptions are "
                "retained as candidates, not treated as established evidence."
            )

    st.subheader("What would be most valuable to obtain next?", anchor=False)
    st.info(
        "Priority 01: a fully timed, matched intestinal biopsy–serum dataset. "
        "Keep calibration and external validation cohorts separate before fitting.",
        icon=":material/flag:",
    )
    priorities = pd.DataFrame(PRIORITIES)
    for item in PRIORITIES:
        with st.container(border=True):
            st.markdown(f"**{item['Priority']} · {item['Data to obtain']}**")
            a, b = st.columns([1, 1.4])
            a.write(item["Why it matters"])
            b.caption("MINIMUM USEFUL PACKAGE")
            b.write(item["Minimum useful package"])
            st.caption("Enables: " + item["Decision enabled"])
    st.download_button(
        "Download data acquisition priorities",
        priorities.to_csv(index=False),
        "inflammappbpk_data_priorities.csv",
        "text/csv",
        icon=":material/download:",
    )

    update = root / "research/literature_update_2026-11-11.md"
    if update.exists():
        with st.expander("New tissue studies and supplementary resources — November 2026"):
            st.markdown(update.read_text("utf-8"))
            facts = pd.read_csv(root / "data/benchmarks/tissue_literature_summaries.csv")
            st.dataframe(facts, hide_index=True)
            st.download_button(
                "Download attributed tissue-study summaries",
                facts.to_csv(index=False),
                "tissue_literature_summaries.csv",
                "text/csv",
            )
            manifest = root / "data/metadata/tissue_supplement_manifest.json"
            if manifest.exists():
                st.dataframe(pd.DataFrame(json.loads(manifest.read_text("utf-8"))), hide_index=True)
