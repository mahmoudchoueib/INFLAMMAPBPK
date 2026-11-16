# Systemic-to-tissue milestone verification — 12 November 2026

All five functional research gates passed. Clinical qualification and independent
human tissue validation remain outstanding. The [scientific milestone report](../research/systemic_tissue_platform_milestone.md)
explains the model, sources, limitations and significance.

- Full repository suite: **144 passed**. Temporary files used the writable project
  results directory after Windows denied access to an existing system pytest folder.
- Final affected dashboard/platform suite after presentation changes: **20 passed**.
- End-to-end `scripts/reproduce_systemic_platform.py`: completed successfully,
  rebuilt all five stages from the hash-checked source archive and passed its
  **12 platform tests**. Digitisation no longer depends on manual image extraction.
- Dashboard audit: **40 page/mode checks** passed (20 pages, static and interactive).
- Live Edge audit: all 20 pages, CSS, plot assets and static charts passed without
  frontend errors. Separate platform checks covered four biologics, workflow
  diagram, CSV download contents, measured plasma upload, observed assay upload,
  measurement selection, reserved evidence, exact-solver comparison and mobile view.
- Playback kept the same canvas and emitted **zero WebSocket messages during play**;
  time advanced and pause stopped it. No repeated server redraw was needed.
- Streamlit agent API: Simulation, Measurement design, Evidence and ML surrogate
  views plus exact-solver comparison ran successfully.
- Ruff passed; mypy passed for **48 source files**. The served dashboard logs have
  no new application warnings or exceptions. AppTest emits its documented bare-mode
  ScriptRunContext warning outside a server; this is not a dashboard failure.

Numerical verification includes analytic superposition of overlapping infusions,
the independent Bateman solution for repeated SC dosing, DOP853/Radau agreement,
measured-plasma matrix-exponential comparison, separate systemic/local balances,
invalid-input rejection and assay-budget/spacing constraints. An initial small
solver disagreement was resolved by tightening integration tolerance. Across the
four reference runs, maximum systemic balance error is below 3e-12 mg.

Machine-readable records are local generated artifacts:

- `results/platform/five_step_audit.json`
- `results/platform/systemic_evaluation.json`
- `results/platform/measurement_experiment.json`
- `results/platform/surrogate_audit.json`
- `results/quality/platform_test_results.xml`
- `results/quality/platform_reproduction.log`
- `results/quality/dashboard_audit.json`
- `results/quality/browser_audit.json`
- `results/quality/platform_browser.json`
- `results/quality/smooth_playback.json`

The final server is bound to `127.0.0.1:8501`. It was refreshed to discard stale
imported modules; existing development sessions may need a browser refresh.
No changes were deployed or submitted remotely.
