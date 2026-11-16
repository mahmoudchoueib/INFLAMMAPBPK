"""Render dashboard figures as PNG without a browser or a JavaScript chart engine."""

from io import BytesIO
from threading import RLock

import numpy as np
from matplotlib.figure import Figure

_RENDER_LOCK = RLock()


def chart_png(figure) -> bytes:
    """Preserve the data, labels and error bars of supported dashboard traces."""
    with _RENDER_LOCK:
        canvas = Figure(figsize=(10, 4.8), layout="constrained")
        axes = canvas.subplots()
        stack_totals: dict[str, np.ndarray] = {}
        for trace in figure.data:
            label = trace.name if trace.showlegend is not False else None
            x = np.asarray(trace.x) if trace.x is not None else np.array([])
            y = np.asarray(trace.y) if getattr(trace, "y", None) is not None else np.array([])
            if trace.type == "histogram":
                axes.hist(x.astype(float), bins=40, label=label, color="#176c80", alpha=0.85)
            elif trace.type == "bar":
                errors = trace.error_y.array if trace.error_y is not None else None
                axes.bar(x, y, yerr=errors, capsize=4, label=label, color="#176c80")
            elif trace.type in {"scatter", "scattergl"}:
                color = trace.line.color or trace.marker.color or None
                if getattr(trace, "stackgroup", None):
                    lower = stack_totals.get(trace.stackgroup, np.zeros(len(y)))
                    upper = lower + y.astype(float)
                    axes.fill_between(
                        x.astype(float), lower, upper, label=label, color=trace.fillcolor or color
                    )
                    stack_totals[trace.stackgroup] = upper
                elif trace.mode and "lines" in trace.mode:
                    axes.plot(x, y, label=label, linewidth=2, color=color)
                else:
                    axes.scatter(x, y, label=label, color=color or "#176c80", zorder=3)
            elif trace.type == "heatmap":
                image = axes.pcolormesh(
                    x.astype(float),
                    np.arange(len(y)),
                    np.asarray(trace.z, dtype=float),
                    shading="nearest",
                    cmap="BuGn",
                )
                axes.set_yticks(np.arange(len(y)), labels=y)
                canvas.colorbar(image, ax=axes, label=trace.colorbar.title.text or "")
            else:
                raise ValueError(f"Static rendering is not implemented for {trace.type}")
        axes.set_title(figure.layout.title.text or "")
        axes.set_xlabel(figure.layout.xaxis.title.text or "")
        axes.set_ylabel(figure.layout.yaxis.title.text or "")
        axes.grid(alpha=0.2)
        for shape in figure.layout.shapes or []:
            if shape.type == "line" and shape.x0 == shape.x1:
                axes.axvline(
                    float(shape.x0),
                    color=shape.line.color or "#8297a5",
                    linestyle=":" if shape.line.dash == "dot" else "-",
                    alpha=0.7,
                )
        if any(trace.name and trace.showlegend is not False for trace in figure.data):
            axes.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=3, fontsize="small")
        if any(trace.type == "bar" for trace in figure.data):
            axes.tick_params(axis="x", labelrotation=25)
        output = BytesIO()
        canvas.savefig(output, format="png", dpi=150)
        return output.getvalue()
