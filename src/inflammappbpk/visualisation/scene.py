"""Offline canvas scene: solver concentrations on a rotatable compartment diagram."""

from pathlib import Path

import streamlit as st

_SCENE = st.components.v2.component(
    "adme_scene",
    html='<canvas aria-label="Rotatable ADME compartment simulation" '
    'role="img" tabindex="0"></canvas>'
    '<div class="controls"><button class="play" type="button">Play timeline</button>'
    '<label>Time <input class="time" aria-label="Animation time" type="range" '
    'min="0" step="0.01"></label><label>Speed <select class="speed" '
    'aria-label="Playback speed"><option value="1">1×</option>'
    '<option value="2">2×</option><option value="0.5">0.5×</option></select></label></div>'
    '<p class="hint"></p>',
    css="""
    canvas {width:100%;height:440px;display:block;border-radius:14px;
      background:#102c40;touch-action:none;cursor:grab}
    .hint {font:12px sans-serif;color:#5d7889;margin:8px 0}
    .controls {display:flex;gap:12px;align-items:center;flex-wrap:wrap;padding-top:10px;
      font:13px sans-serif;color:#365a6d}
    button,select {padding:7px 12px;border:1px solid #a9c3ce;border-radius:7px;
      background:#eef7f8;color:#194c5b;cursor:pointer}
    .controls label {display:flex;align-items:center;gap:8px}
    .controls label:first-of-type {flex:1} input {width:100%;accent-color:#0c8793}
    """,
    js=Path(__file__).with_name("scene.js").read_text("utf-8"),
)


def render_scene(result, index):
    curves = result["curves"]
    columns = [c for c in curves if c.endswith("_free_interstitial_nmol_L")]

    def select_snapshot():
        selected = st.session_state.get("adme_scene", {}).get("selected")
        if selected is not None:
            st.session_state["journey_frame"] = max(0, min(int(selected), len(curves) - 1))
            st.session_state["journey_last_frame"] = st.session_state["journey_frame"]

    _SCENE(
        key="adme_scene",
        data={
            "organs": [c.removesuffix("_free_interstitial_nmol_L") for c in columns],
            "values": curves[columns].to_numpy().tolist(),
            "times": curves.time_day.tolist(),
            "plasma": curves.plasma_nmol_L.tolist(),
            "remaining": curves.drug_remaining_nmol.tolist(),
            "dose_times": [
                i * result["configuration"]["interval_days"]
                for i in range(result["configuration"]["dose_count"])
            ],
            "index": index,
            "fingerprint": result["summary"]["configuration_sha256"],
            "maximum": max(float(curves[columns].max().max()), 1e-12),
            "route": result["configuration"]["route"],
        },
        on_selected_change=select_snapshot,
        height=550,
    )
