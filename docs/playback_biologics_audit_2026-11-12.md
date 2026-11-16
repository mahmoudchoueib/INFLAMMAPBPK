# Playback and biologic comparison verification

## Changes

- Replaced repeated server-driven ADME playback with browser animation on a persistent canvas. Play, pause, time scrubbing and speed controls interpolate existing solver output. Pausing or releasing the slider synchronises the detailed snapshot.
- Added nine attributed biologic reference profiles, indication filters, mechanism and jurisdiction labels, 17 additional published PK facts, and four attributed vedolizumab tissue summaries.
- Fixed static chart export for Plotly WebGL traces used by larger comparisons.
- Recorded source retrieval successes and failures separately. Six label files were retrieved; three label downloads were rate-limited and one supplementary document was inaccessible. Linked evidence does not imply a successful local download.

## Verification

- 119 pytest tests passed; mypy passed for 42 source files; Ruff passed.
- Browser audit passed for all 19 pages, with no page errors or failed assets.
- Playback audit confirmed the canvas stayed mounted, time advanced, pause stopped time, and no WebSocket messages were sent during the measured 3.5-second playback window.
- Dashboard page/mode audit passed all 38 checks.
- Live server health check returned HTTP 200 at http://127.0.0.1:8501.

Machine-readable reports are in `results/quality/browser_audit.json`,
`results/quality/smooth_playback.json` and `results/quality/dashboard_audit.json`.
Browser observations cover the tested Edge environment, not every possible device.

## Scientific scope

The nine-molecule comparison uses sourced terminal-phase kinetics, not calibrated
whole-body predictions. The whole-body model remains an exploratory
adalimumab/infliximab scaffold. Tissue summaries retain their assay and model-adjustment
limitations. Contradictory vedolizumab studies inform a testable research direction;
they do not establish a novel finding. See `research/multi_biologic_review.md`.
