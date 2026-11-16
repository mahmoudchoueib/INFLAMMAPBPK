"""Views of actual solver inventories; diagrams do not introduce new kinetics."""

from html import escape

import pandas as pd
import plotly.graph_objects as go

COLORS = ["#38bdf8", "#167d9a", "#0e9488", "#8b72ce", "#e4a83e", "#e57766"]
POOL_NAMES = [
    "SC depot",
    "Blood & lymph",
    "Free interstitium",
    "Endosomal unbound",
    "FcRn protected",
    "Target-bound",
    "Eliminated / lost",
]
POOL_COLORS = ["#38bdf8", "#167d9a", "#0e9488", "#b6a3de", "#8b72ce", "#e4a83e", "#e57766"]


def inventory(result):
    """Mutually exclusive drug pools, excluding unbound targets and recycling flux."""
    states = result["states"]

    def total(suffix):
        return states.filter(regex=rf"\.{suffix}$").sum(axis=1)

    return pd.DataFrame(
        {
            "time_day": result["curves"].time_day,
            "SC depot": states.depot,
            "Blood & lymph": states[["arterial", "venous", "lymph"]].sum(axis=1)
            + total("vascular"),
            "Free interstitium": total("interstitial"),
            "Endosomal unbound": total("endosomal"),
            "FcRn protected": total("fcrn_bound"),
            "Target-bound": total("soluble_complex") + total("membrane_complex"),
            "Eliminated / lost": states.eliminated,
        }
    )


def exposure_figure(result, index):
    curves, config = result["curves"], result["configuration"]
    fig = go.Figure()
    series = {
        "Venous plasma": "plasma_nmol_L",
        "Colon interstitium": "colon_free_interstitial_nmol_L",
        "Small intestine interstitium": "small_intestine_free_interstitial_nmol_L",
    }
    for (label, column), color in zip(series.items(), COLORS):
        fig.add_scatter(
            x=curves.time_day,
            y=curves[column],
            name=label,
            mode="lines",
            line={"color": color, "width": 3},
        )
        fig.add_scatter(
            x=[curves.time_day.iloc[index]],
            y=[curves[column].iloc[index]],
            mode="markers",
            marker={"color": color, "size": 9},
            showlegend=False,
            hoverinfo="skip",
        )
    fig.add_vline(x=curves.time_day.iloc[index], line_dash="dot", line_color="#8297a5")
    for dose in range(config["dose_count"]):
        fig.add_vline(x=dose * config["interval_days"], line_color="#d7e3e9", line_width=1)
    fig.update_layout(
        title="Plasma and intestinal exposure",
        xaxis_title="Time (days)",
        yaxis_title="Free concentration (nmol/L)",
        height=330,
        legend={"orientation": "h", "y": -0.28, "x": 0},
        margin={"l": 10, "r": 10, "t": 45, "b": 90},
    )
    return fig


def balance_figure(result, index):
    pools = inventory(result)
    fig = go.Figure()
    for name, color in zip(POOL_NAMES, POOL_COLORS):
        fig.add_scatter(
            x=pools.time_day,
            y=pools[name],
            name=name,
            stackgroup="drug",
            mode="lines",
            line={"width": 0.5, "color": color},
            fillcolor=color,
            hovertemplate="%{y:.3f} nmol<extra>" + name + "</extra>",
        )
    fig.add_vline(x=pools.time_day.iloc[index], line_dash="dot", line_color="#486879")
    fig.update_layout(
        title="Where the administered drug goes",
        xaxis_title="Time (days)",
        yaxis_title="Drug amount (nmol)",
        height=340,
        legend={"orientation": "h", "y": -0.28, "x": 0},
        margin={"l": 10, "r": 10, "t": 45, "b": 100},
    )
    return fig


def body_map(result, index):
    """Stylised anatomy with a shared concentration scale, never a clinical image."""
    curves = result["curves"]
    columns = [c for c in curves if c.endswith("_free_interstitial_nmol_L")]
    maximum = max(float(curves[columns].max().max()), 1e-12)
    # Dots indicate labelled compartments, not anatomical boundaries or tissue masses.
    sites = [
        ("lung", 270, 139, 380, 114),
        ("liver", 237, 190, 94, 178),
        ("spleen", 282, 190, 380, 183),
        ("kidney", 275, 229, 380, 245),
        ("small_intestine", 251, 258, 65, 259),
        ("colon", 251, 290, 380, 309),
        ("muscle", 215, 365, 80, 379),
        ("skin", 312, 180, 380, 48),
        ("adipose", 201, 213, 76, 111),
        ("remaining", 280, 350, 380, 379),
    ]
    dots = []
    for organ, x, y, tx, ty in sites:
        column = organ + "_free_interstitial_nmol_L"
        if column not in curves:
            continue
        value = max(0.0, float(curves[column].iloc[index]))
        intensity = value / maximum
        color = (
            f"rgb({int(187 - 171 * intensity)},{int(224 - 80 * intensity)},"
            f"{int(233 - 100 * intensity)})"
        )
        label = organ.replace("_", " ").capitalize()
        end = tx + 90 if tx < 200 else tx - 10
        dots.append(
            f'<path d="M{x} {y} L{end} {ty + 5}" stroke="#a9c3ce" fill="none"/>'
            f'<circle cx="{x}" cy="{y}" r="11" fill="{color}" stroke="#fff" '
            f'stroke-width="2"><title>{label}: {value:.3f} nmol/L</title></circle>'
            f'<text x="{tx}" y="{ty}" class="organ-name">{label}</text>'
            f'<text x="{tx}" y="{ty + 17}" class="organ-value">{value:.3f}</text>'
        )
    return f"""<svg viewBox="0 0 535 455" role="img" aria-label="Stylised body map of free
    interstitial concentrations at day {curves.time_day.iloc[index]:.2f}">
    <defs><linearGradient id="body-fill" x2="0" y2="1"><stop stop-color="#edf6f9"/>
    <stop offset="1" stop-color="#dcecf1"/></linearGradient>
    <linearGradient id="scale"><stop stop-color="#bbe0e9"/><stop offset="1" stop-color="#109085"/>
    </linearGradient></defs>
    <style>.organ-name{{font:600 12px sans-serif;fill:#244c60}}
    .organ-value{{font:12px monospace;fill:#527185}}</style>
    <circle cx="255" cy="48" r="29" fill="url(#body-fill)" stroke="#bdd4de"/>
    <path d="M240 79 L270 79 L276 95 Q309 97 319 121 L348 222 Q351 238 338 239
    Q328 239 324 226 L299 155 L299 266 L286 402 Q284 420 270 416 L257 303
    L253 303 L240 416 Q224 421 223 402 L210 266 L210 155 L186 226
    Q181 242 169 237 Q160 233 164 220 L191 121 Q200 98 234 95 Z"
    fill="url(#body-fill)" stroke="#bdd4de" stroke-width="1.5"/>
    <path d="M247 117 C222 109 223 149 243 155 M263 117 C288 110 289 149 267 155"
    fill="none" stroke="#b2ced9" stroke-width="10" stroke-linecap="round"/>
    <path d="M228 252 h48 v12 h-48 v12 h48 v12 h-48" fill="none" stroke="#abcfcf"
    stroke-width="7" stroke-linecap="round"/>
    {"".join(dots)}
    <rect x="174" y="440" width="160" height="5" rx="3" fill="url(#scale)"/>
    <text x="170" y="433" class="organ-value">0</text>
    <text x="275" y="433" class="organ-value">{maximum:.2f} nmol/L</text></svg>"""


def pathway_svg(result, index):
    config, row = result["configuration"], result["curves"].iloc[index]
    pools = inventory(result).iloc[index]
    sc = config["route"] == "sc"
    region = config["region"].replace("_", " ").capitalize()
    nodes = [
        (
            20,
            30,
            "01 / ABSORPTION",
            "SC injection" if sc else "IV bolus",
            f"{pools['SC depot']:.2f} nmol in depot" if sc else "Direct venous entry",
            "#38bdf8",
        ),
        (
            270,
            30,
            "02 / DISTRIBUTION",
            "Blood & lymph",
            f"{pools['Blood & lymph']:.2f} nmol",
            "#167d9a",
        ),
        (
            520,
            30,
            "REGIONAL EXPOSURE",
            region,
            f"{row[config['region'] + '_free_interstitial_nmol_L']:.3f} nmol/L free",
            "#0e9488",
        ),
        (
            520,
            208,
            "TARGET ENGAGEMENT",
            "Soluble / membrane",
            f"{pools['Target-bound']:.3f} nmol bound",
            "#e4a83e",
        ),
        (
            270,
            208,
            "03 / METABOLISM",
            "Endosomal uptake",
            f"{pools['Endosomal unbound']:.3f} nmol unbound",
            "#8b72ce",
        ),
        (
            20,
            208,
            "04 / ELIMINATION",
            "Eliminated / lost",
            f"{pools['Eliminated / lost']:.2f} nmol cumulative",
            "#e57766",
        ),
    ]
    boxes = []
    for x, y, eyebrow, title, value, color in nodes:
        boxes.append(
            f'<g><rect x="{x}" y="{y}" width="210" height="106" rx="14" '
            f'fill="white" stroke="#d9e5eb"/><rect x="{x}" y="{y + 18}" '
            f'width="4" height="35" rx="2" fill="{color}"/>'
            f'<text x="{x + 16}" y="{y + 25}" class="eyebrow">{eyebrow}</text>'
            f'<text x="{x + 16}" y="{y + 53}" class="node-title">{escape(title)}</text>'
            f'<text x="{x + 16}" y="{y + 80}" class="node-value">{value}</text></g>'
        )
    entry = "Depot → lymph → venous blood" if sc else "Venous → lung → arterial blood"
    return f"""<svg viewBox="0 0 750 385" role="img"
    aria-label="ADME pathway with solver-derived amounts and concentrations">
    <style>.eyebrow{{font:600 10px sans-serif;letter-spacing:1px;fill:#6b8492}}
    .node-title{{font:600 17px sans-serif;fill:#193f53}}
    .node-value{{font:12px monospace;fill:#456b7d}}
    .link-label{{font:11px sans-serif;fill:#658392}}
    .flow{{stroke-dasharray:5 7;animation:flow 3s linear infinite}}
    @keyframes flow{{to{{stroke-dashoffset:-48}}}}
    @media(prefers-reduced-motion:reduce){{.flow{{animation:none}}}}</style>
    <defs><marker id="arrow" markerWidth="7" markerHeight="7" refX="6" refY="3.5"
    orient="auto"><path d="M0 0 L7 3.5 L0 7" fill="#8aa8b6"/></marker></defs>
    <g fill="none" stroke="#8aa8b6" stroke-width="2" marker-end="url(#arrow)">
    <path class="flow" d="M230 83 H268"/><path class="flow" d="M480 83 H518"/>
    <path d="M375 136 V206"/><path d="M625 136 V206"/>
    <path d="M270 261 H232"/><path d="M625 314 V342 H125 V316"/>
    <path class="flow" d="M478 225 C515 160 475 143 420 136"/></g>
    <text x="23" y="160" class="link-label">{entry}</text>
    <text x="425" y="170" class="link-label">FcRn salvage → blood</text>
    <text x="280" y="336" class="link-label">Complex removal / internalisation</text>
    <text x="23" y="375" class="link-label">Recycling flux:
    {row.recycled_flux_integral_nmol:.2f} nmol · counts repeated cycles</text>
    {"".join(boxes)}</svg>"""


def tissue_heatmap(result):
    curves = result["curves"]
    columns = [c for c in curves if c.endswith("_free_interstitial_nmol_L")]
    fig = go.Figure(
        go.Heatmap(
            x=curves.time_day,
            y=[
                c.replace("_free_interstitial_nmol_L", "").replace("_", " ").capitalize()
                for c in columns
            ],
            z=curves[columns].to_numpy().T,
            colorscale=[[0, "#eff7f8"], [0.4, "#7cc9c5"], [1, "#096b72"]],
            colorbar={"title": "nmol/L", "thickness": 12},
            hovertemplate="%{y}<br>Day %{x:.2f}<br>%{z:.3f} nmol/L<extra></extra>",
        )
    )
    fig.update_layout(
        title="Tissue exposure over time",
        xaxis_title="Time (days)",
        height=390,
        margin={"l": 10, "r": 10, "t": 45, "b": 35},
    )
    return fig
