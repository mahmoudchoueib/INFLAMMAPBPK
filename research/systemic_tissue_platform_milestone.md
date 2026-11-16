# Five-step systemic-to-tissue milestone

12 November 2026. Functional research implementation; **not clinically qualified, and no human tissue validation**.

Open **Systemic-to-tissue platform** in the dashboard: Simulation, Measurement design, Evidence and ML surrogate. The nine-drug catalogue links to this workspace; four entries now have sourced systemic models. The original whole-body ADME model remains separate. A workflow diagram is available above the controls.

## 1. Vedolizumab systemic reference

The event-aware solver supports IV infusion, overlapping infusions, repeated dosing and first-order SC absorption. States include central/peripheral amounts, SC depot, elimination, non-bioavailable loss, cumulative administration and integrated AUC. Units are mg, L and days; mg/L equals micrograms/mL.

Vedolizumab uses two compartments with linear and Michaelis–Menten elimination from [Rosario et al. (2015)](https://doi.org/10.1111/apt.13243). This is a systemic PK reference, **not an implementation of the complete 2026 PBPK model**. Only clearance and central volume were fitted: approximately 0.16246 L/day and 3.00782 L. Other parameters remained fixed.

Inputs contain **22 aggregate endpoints and 25 manually digitised observed profile points**, preserving population, units, dose history, source hashes, pixel coordinates and approximate digitisation uncertainty. Ambiguous near-infusion points are excluded from fitting. Digitisation cannot recover individual data or remove source-figure uncertainty.

The pre-fit split is in `configs/platform_acceptance.json`: Japanese 150 mg cohort for development (three subjects represented by means), 300 mg same-study check, and NCT02039505 UC/NCT02038920 CD for reserved study-level evaluation. The endpoints were previously inspected descriptively, so evaluation is not blinded. Curve and summary residual groups receive equal total weight, with overlapping subjects acknowledged; no patient-level confidence intervals are inferred.

All **10 reserved aggregate endpoints** passed the declared broad 0.5–2 prediction/observation screening interval, against an 80% pass requirement. Several UC means are nevertheless underpredicted by roughly 25–35%. This discrepancy remains visible. The reported day-420 endpoint is evaluated at day 420, not treated as a nominal 56-day trough under the reconstructed schedule. Individual covariates, immunogenicity and deviations from nominal dosing are not reconstructed.

**Source correction:** Supplement Table S1 of [Parikh et al. (2026)](https://doi.org/10.1007/s40262-026-01682-w) labels two AUC intervals inconsistently with [Kobayashi et al., Table 2](https://doi.org/10.1002/jcph.1307). Observed values 865/1863 are 28-day AUCs after the day-43 dose; 1154/2621 are 56-day AUCs. Curated intervals are corrected; raw source material remains unchanged and each affected row records the discrepancy. Published comparator predictions remain attributed but their interval interpretation is unverified; they are not fit targets.

## 2. Coupled tissue hypotheses

Simulated plasma or uploaded measured plasma drives local transport, reversible free/bound exchange, exit and bound-drug loss. Measured plasma is interpolated linearly without extrapolation and must start at day zero. The dashboard discloses its zero initial free/bound tissue assumption; this is not appropriate automatically for previously treated patients.

The assay model includes recovery, blood admixture and bound-drug detectability. Free, bound and biopsy concentrations are separate. These states do not establish receptor occupancy, lymphocyte trafficking or response. Local tissue states do not feed back into systemic PK. Systemic mass and local concentration-equivalent balance are audited separately.

Twenty-six candidate hypotheses cover equivalent binding/loss mechanisms, changes in influx, exit, binding, internalisation and recovery. A candidate is retained only if every observation residual satisfies the selected SD tolerance. The resulting exposure envelope is a **finite candidate-set range, not a confidence interval**; absent mechanisms may lie outside it.

## 3. Reusable modules

| Biologic | Sourced systemic model | Evaluation tier |
|---|---|---|
| Vedolizumab | Two compartments; linear + saturable elimination | Development fit and reserved-study aggregate screening |
| Adalimumab | One compartment, first-order SC; Crohn's disease | Label consistency only |
| Ustekinumab | Two compartments, first-order SC; coherent UC parameters | Label consistency only |
| Risankizumab | Two compartments, first-order SC; coherent UC phase-3 parameters | Label consistency only |

`data/metadata/systemic_models.json` preserves values, source links, locators, population, model limitations and research schedules. Adalimumab uses apparent SC CL/V: F=1 is a mathematical convention, not complete biological absorption; IV use is blocked. Sources include [Vande Casteele et al.](https://doi.org/10.1093/ecco-jcc/jjz050), the [EMA ustekinumab UC assessment](https://www.ema.europa.eu/en/documents/variation-report/stelara-h-c-958-ii-0071-epar-assessment-report-variation_en.pdf), and the [risankizumab UC analysis](https://doi.org/10.1002/cpt.3330).

Steady SC trough ratios to sourced reference values are approximately 1.03, 0.79 and 0.77 for adalimumab, ustekinumab and risankizumab. Typical simulations are compared with reported means or model-predicted medians; source cohorts may overlap. These are **not independent clinical validations**. All tissue modules remain unvalidated generic adapters; target-specific engagement models are not implemented. The other five catalogue entries remain evidence/reference entries.

## 4. Measurement selection and significance

Users specify available assays, cost, budget, sampling window, candidate times, spacing, proportional noise, noise floor and the free-AUC contrast of interest. The greedy algorithm maximises separation of the least distinguishable eligible model pair. Different assays may occur simultaneously; spacing applies between distinct days. The score assumes independent errors and is not statistical power. Uninformative available assays are reported explicitly.

In the reproducible synthetic expected-observation experiment, three total-biopsy observations retain **20/26** candidates with free AUC **1484–5119 microgram·day/mL**, a **3.45-fold** range. Budget four and free-assay cost two lead to free measurements at **days 28 and 56**. Adding their expected values at 15% CV plus a 0.1 microgram/mL noise floor retains six candidates, including the reference, and narrows free AUC to **1841–2946**, a **1.60-fold** range. This is known synthetic truth, not a clinically validated schedule.

The exact-equivalence family shares total-biopsy trajectories within numerical error while differing **3.44-fold in free AUC** under repeated infusion. More total-biopsy measurements cannot resolve this constructed ambiguity. The useful capability is distinguishing inadequate sampling from an assay that cannot identify the requested quantity.

Antibody identifiability and experimental design have precedent: [Lavezzi et al. (2018)](https://pubmed.ncbi.nlm.nih.gov/30415351/). Novelty is **not established**. The candidate contribution is the IBD-specific integration of compatible exposure bounds, assay interpretation, realistic sampling constraints and evaluated systemic drivers. Biological confirmation requires assay-qualified paired plasma/tissue measurements with recovery, blood contamination and free/bound interpretation documented.

## 5. ML with a measured purpose

A supervised degree-2 polynomial predicts log endpoints for a fixed 168-day vedolizumab schedule. Six inputs vary clearance, central volume, influx, exit, binding and internalisation by 0.5–2 times reference. Outputs are plasma AUC, free AUC, bound AUC and final plasma concentration.

Training/validation/test comprise **1024/256/256** separately seeded solver runs. Degree selection uses validation only. Test error is **2.22% pooled 95th percentile**, **9.49% maximum**; per-output 95th percentiles are 0.87%, 1.13%, 1.21% and 3.21%. A separate 64-corner stress test reaches **12.44% maximum**. Numerical-accuracy changes were rebuilt and reverified with the unchanged split and selection rule; test outcomes were not used to tune architecture.

The local benchmark for 32 endpoint-only exact solves took about 0.82 seconds versus 0.000047 seconds for surrogate predictions in the final rebuild. Loading/UI overhead is excluded. This is simulator acceleration, not biological evidence. Out-of-domain inputs are rejected; model, simulator and fit hashes guard against stale weights. The UI can compare any supported prediction with the exact solver. Patient residual learning is not attempted without patient data.

## Reproduction

With the environment active (the workflow acquires the hash-pinned public supplement if absent):

```powershell
python scripts/reproduce_systemic_platform.py
python scripts/audit_dashboard.py
$env:PYTEST_DEBUG_TEMPROOT = Join-Path (Get-Location) 'results/quality'
python -m pytest -q
python -m ruff check .
python -m mypy src
```

`make platform` runs the same workflow and `make reproduce` includes it. Existing source hashes are checked before use; changed downloads are rejected. Digitisation coordinates are committed and image bytes are read directly from the source archive. The generated local artifacts are under `results/platform`; `five_step_audit.json` records all five functional gates, while separate systemic, measurement and surrogate reports preserve their different meanings. Synthetic upload examples are explicitly named in `data/templates`.

Tests cover independent analytic infusion/SC solutions, overlapping administrations, two-solver agreement, measured-input matrix solutions, separate balances, assay constraints, invalid inputs and dashboard interactions. Browser records and screenshots are in `results/quality`. The next biological milestone is a reserved, assay-qualified paired plasma/tissue dataset; the platform now makes its measurement requirements testable.
