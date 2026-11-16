# Dashboard and research audit — 11 November 2026

Active checkout: `INFLAMMAPBPK`. Existing working-tree changes were preserved.

## Repairs and verification

- CSS had been passed to `st.html` as bare text. Passing the stylesheet Path
  applies the required style wrapper; browser-computed gradient verified.
- SVG pathway/body markup now renders in isolated frames. Both SVGs verified in
  the browser. Heatmap and stacked-inventory PNG exports have regression checks.
- Two installations listened on port 8501: the PBPK process on IPv4 and a
  separate Spyder-launched app on IPv6. `localhost` could reach a different
  frontend. The PBPK server was restarted with the project environment;
  **http://127.0.0.1:8501** passed final browser checks. The Spyder app was left running.
- Equal numeric configurations previously produced different fingerprints for
  integers and floats. Canonical numeric serialization now gives identical hashes.
- The offline canvas scene is keyboard/drag rotatable, follows the selected solver
  sample, and distinguishes conceptual particle motion from quantitative flux.
- JS scene assets are included in the Python package. The declared Streamlit
  minimum now matches the 1.67 APIs already used; the frozen version remains 1.67.0.

Verification: **116 tests passed**, Ruff passed, mypy passed (40 source files),
**38 dashboard page/mode checks passed**. Final headless Edge verification covered
all 19 pages, applied CSS, rotating canvas, timeline playback, both SVG frames and
fully loaded static PNG charts. No page JavaScript errors or invalid JS asset
responses were captured. The Streamlit agent API returned ready after timeline
interaction. Whole-body CLI and four reference scenarios ran with nonnegative
states and maximum mass residual below 9e-10 nmol.

Machine-readable records and screenshots are in `results/quality/`. The Python
Playwright binding hit Windows application-control restrictions on greenlet;
the audit used the same installation's Node runtime and headless Edge instead.
The separate audit server on 8765 is stopped after verification; the user-facing
dashboard remains on 127.0.0.1:8501.

## Research outcome and limits

The 64-scenario screen and nine background checks are documented in
`research/discovery_2026-11-11.md`. Six new attributed summary facts and one
downloaded TAURUS supplement are documented in the literature update and retrieval
manifest. One publisher DOCX returned HTTP 403. These aggregate/context resources
do not create independent assay-ready patient tissue observations.

No scientific novelty or clinical validation is claimed. The concrete next study
is an externally constrained, assay-aware comparison of transport and binding
explanations using held-out matched tissue/serum data. Tests establish specified
software behaviour and numerical checks; they cannot establish absence of all bugs.
