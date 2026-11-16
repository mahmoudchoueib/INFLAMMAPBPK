# Tissue-exposure lab audit — 12 November 2026

Implemented a separate local free/bound tissue subsystem with an explicit assay
observation model, exact total-output equivalence construction, local sensitivity
rank checks and a noise-sensitive sampling design screen. No clinical model was
trained or calibrated. The existing whole-body simulations remain separate.

## Research outputs

- 41 equivalent models; 3.2497-fold free AUC range with identical total-biopsy curves.
- Twelve background checks: free AUC contrast 2.8148–3.5698-fold; maximum assay
  discrepancy 3.20e-14 and local balance error 2.14e-13 in hypothetical ug/mL units.
- Known assay: sensitivity rank rises from 4/5 to 5/5 with a calibrated free readout.
- Unknown recovery and blood contribution: rank remains 6/7 after the extra readout.
- Nine noise settings change the best candidate free-sample time from 21 to 42 days.
  This is a toy design result, not a sampling recommendation or power calculation.
- Downloaded and hashed the Parikh 2026 supplement; extracted 22 aggregate systemic
  endpoints and the published model's separate predictions. All reported P/O ratios
  were checked against extracted values. No patient-level data were inferred.

## Verification

- 132 tests passed, including independent numerical integration, nonexponential
  forcing, positive states, balance, exact equivalence, assay selectivity, local
  sensitivity, invalid inputs and dashboard interaction/static rendering.
- Mypy passed for 44 source files; Ruff passed.
- All 38 dashboard page/rendering-mode checks passed.
- Live Edge browser check passed: ADME shortcut, charts, assay slider rerun and
  source-data download controls. No browser page errors; server log has no new errors.
- Exported scientific figure and dashboard screenshot inspected visually.

Reproduction, derivation, prior art and the proposed falsification protocol are
in `research/tissue_exposure_protocol.md`. Machine-readable artifacts are in
`results/tissue_identifiability/`, and browser evidence is in
`results/quality/tissue_lab_browser.json`. Clinical relevance and publication
novelty remain unestablished until appropriate measurements and independent
validation are available.
