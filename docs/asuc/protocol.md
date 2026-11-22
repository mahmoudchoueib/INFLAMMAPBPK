# ASUC infliximab clearance study — protocol

Written and committed on 16 November 2026, **before any experiment in this study was
run**. Deviations are logged at the end of `docs/asuc/results.md`.

Everything produced under this protocol is **synthetic**: virtual patients simulated
from models and compared with **published aggregate** numbers. No patient-level data
are used. Nothing here is validated against individual patients, and nothing is a
dosing recommendation.

## 1. Questions

**Primary.** Is the early infliximab clearance used to guide dosing in acute severe
ulcerative colitis (ASUC) a property of the patient's drug elimination, or partly a
product of the estimation method, the sampling schedule and the dose?

**Secondary.**

1. Which combinations of mechanisms reproduce the published observations together:
   early serum levels, falling estimated clearance, higher estimated clearance at
   10 mg/kg, supra-proportional faecal levels at 10 mg/kg, and a weak serum–faecal
   relationship?
2. Are the on-treatment (≥0.62 L/day) and pre-dose (≥0.627 L/day) cut-offs
   interchangeable, and how often do they classify the same virtual patient
   differently?
3. *(Exploratory.)* Which early bedside measurements best separate pharmacokinetic
   failure from pharmacodynamic (non-TNF-driven) failure?

## 2. Evidence base and what was checked

Numbers quoted in the study brief were checked against the papers in `references/`.
Page and table locators are in `data/asuc/targets.csv` and
`data/asuc/parameters.csv`.

| Item in the brief | Check | Outcome |
|---|---|---|
| PREDICT-UC estimator: V1 = 3.29 × (weight/77)^0.538 × 0.863^female, V2 = 4.13, Q = 0.1668; maximum likelihood, log-normal; windows; half-LLOQ rule | Li Wai Suen 2026, p.121 | Confirmed. **No unit is printed for Q.** The lower limit of quantification is not stated. Infusion duration and exact sampling times are not stated. |
| Clearance 0.72, 0.56, 0.36, 0.39 L/day at days 3, 7, 30, 90 | p.124 | Confirmed (with IQRs). |
| Early clearance 0.69 vs 0.57 L/day at 10 vs 5 mg/kg | p.124 | Confirmed (P = .0037). |
| Faecal medians 7.2 vs 1.5 (day 1), 4.7 vs 1.5 (day 3) | p.123 | Confirmed. |
| Faecal–clearance rho 0.36; stool volume not measured | p.124, p.129 | Confirmed. |
| Serum medians and IQRs; cohort covariates | p.121, Table 1 | Confirmed. |
| "Cut-off of about 0.62 L/day" | p.121, p.126 | Confirmed, with a qualification: 0.62 L/day is the **median split of this cohort** (66 vs 66 patients), not a threshold optimised against outcome. The cohort mixes 91 patients given 5 mg/kg with 44 given 10 mg/kg. |
| Cited sources "Fasanmade 2009 and Whaley 2022" | reference list p.130 | Whaley is cited as *Clin Gastroenterol Hepatol* 2023;21:1338–1347 (online 2022). |
| Battat pre-dose formula and 0.627 L/day | Con 2026 p.7–9; Battat abstract | Formula confirmed in the review. The 0.627 cut-off is confirmed only from the abstract; the full paper is not in `references/`. |
| Con 2026 uses "≥0.62 or ≥0.627" | Con 2026 p.9 | Confirmed, verbatim. |
| Fasanmade Q = 7.14 L/day | Fasanmade abstract; Con 2026 Fig. 3 caption | Confirmed from those two places; full paper not available. |
| Brandse 2015: 66% of samples, day-1 median 1.70, 5.01 vs 0.54, Fab caveat | p.351–353 | Confirmed. |
| Brandse: "no correlation between serum and faecal concentrations" | p.352, Suppl. Fig. 1 | Qualified: the correlation (r = −0.15, P = .44) is between **day-1 faecal** and **week-2 serum** levels. Serum was not measured on the day of the faecal sample. It is not a same-day correlation. |
| Berends 2019: TNF baseline 19.8 pg/mL, Kss 13.6 nM | p.547, Table 2 | Confirmed (Table 2 prints Kss as 14). The authors note that the non-linear elimination term is negligible for infliximab pharmacokinetics (p.549). |
| Ternant 2021 parameters | abstract only | Values match the abstract. The full paper is not available, so the target turnover rate is unknown and is treated as an assumed, scanned parameter. |
| Yang 2017, Kim 2007 | abstracts / titles only | Cited as background; no parameter is taken from them. |
| Portillo 2026 | full paper | Closest mechanistic prior art: four-equation TNF–receptor–antibody model with one infliximab compartment, clearance updated from trough concentration by a fitted inverse-Hill function. It has no ASUC parameterisation, no tissue or faecal compartment, no dose comparison and no analysis of a clearance estimator. This study differs on all four points. |

A further observation made while checking (recorded before modelling): the
10 : 5 mg/kg ratio of faecal concentrations is 9.0 at the lower quartile, 4.8 at the
median and 1.8 at the upper quartile on day 1 (8.0, 3.1 and 1.3 on day 3). The
supra-proportionality is confined to the lower half of the distribution.

Prior knowledge held before this protocol was written: the single-scenario check in
the study brief (true clearance 0.40 L/day, true Q 0.5 L/day gives estimates near
0.65 and 0.53 L/day), and order-of-magnitude reasoning that the serum TNF pool of
Berends 2019 and the peripheral target of Ternant 2021 are small compared with the
drug amounts at 5–10 mg/kg. Both are leads, not results.

## 3. Estimators (`asuc/estimators.py`)

1. **PREDICT-UC estimator**, as printed: two-compartment model, first-order
   elimination, fixed V1 formula, V2 and Q; clearance by maximum likelihood under
   log-normal error (equivalently least squares on log concentration); windows
   day 3 (levels at days 1, 3), day 7 (days 5, 7), day 30 (days 14, 30), day 90
   (days 42, 90) and overall early (days 1–7); undetectable levels set to half the
   LLOQ. Infusion of configurable duration (default 2 h, assumed). Run with three
   readings of Q: **0.1668 L/day**, **0.1668 L/h = 4.003 L/day**, and Fasanmade's
   **7.14 L/day**. Doses given between samples are entered at their true times; a
   variant omits salvage doses from the estimator input.
2. **Pre-dose formula** (Battat/Fasanmade): CL = 0.407 × (ALB/4.1)^−1.54 ×
   1.471^ATI × 0.764^SEX, albumin in g/dL.
3. **Oracle clearance**: in the truth model, cumulative amount eliminated by each
   pathway over a window divided by the serum AUC over the same window.

Acceptance test: when truth and estimator share the same linear structure and
parameters, the estimator recovers true clearance within 1%.

## 4. Truth models (`asuc/truth_models.py`)

Nested; each adds one mechanism. Amounts in nmol, volumes in L, time in days;
reported concentrations in µg/mL. Every pathway has its own cumulative state and the
mass balance is tested per pathway.

| ID | Adds | Parameters |
|---|---|---|
| M0 | Linear two-compartment model; true Q, V1, V2 and clearance free | assumed ranges from published models |
| M1 | Serum TNF binding, quasi-steady state | Berends 2019 (all four parameters); variant with Ternant 2021 central target, turnover assumed |
| M2 | Colon tissue compartment with target binding | Ternant 2021 peripheral values as the starting point; capacity scanned up to 300 nM as the explicit hypothesis |
| M3 | Faecal loss: (a) from serum, proportional to serum concentration; (b) from tissue, proportional to **free** tissue drug | hypothesis; no measurements exist |
| M4 | Inflammation state I(t) scaling leak, tissue TNF production and proteolytic clearance; I falls with tissue TNF neutralisation in proportion to f_TNF | hypothesis |
| M5 | FcRn/albumin/IgG module | **not planned** (optional in the brief); stated here so its absence is not a silent omission |

Faecal observation: supernatant concentration = (amount shed over the preceding
24 h × recovery × intact fraction) / stool water volume, with stool volume and
recovery as uncertain nuisance parameters. No published concentration is ever
converted to a mass.

## 5. Targets and hold-out (pre-registered)

All targets are aggregate (`data/asuc/targets.csv`).

- **Used for calibration:** serum medians and IQRs at days 1 and 3 for both doses
  (T01–T04); faecal medians and IQRs at 5 mg/kg on days 1 and 3 (T05, T07).
- **Held out, not used in any fitting:**
  - **H1** faecal medians at 10 mg/kg, days 1 and 3 (T06, T08);
  - **H2** estimated early clearance by dose, 0.57 vs 0.69 L/day (T13, T14);
  - **H3** estimated day-7 clearance (T10) — conditional on an assumed salvage
    schedule, reported with that caveat;
  - **H4** faecal–clearance rank correlation of 0.36 (T19, T20).
- **Check only:** day-3 estimated clearance (T09) follows from T01–T04 through the
  estimator and is not counted as an independent success.
- **Not simulated as targets:** day-30 and day-90 clearance (dosing between day 7
  and day 90 depended on a second randomisation whose schedule is not in the
  paper). Any day-30/90 output uses an explicitly assumed schedule and is labelled.

Calibration method: approximate Bayesian computation by rejection on virtual
populations (the accepted set is the closest 5% of prior draws by a normalised
distance over the calibration statistics; the tolerance reached is reported).
A held-out target counts as **predicted** if the observed value lies inside the
central 90% interval of the accepted simulations **and** that interval is narrower
than a five-fold range (so that a vague model cannot "predict" everything).

## 6. Experiments and falsification criteria

**E1 — estimator artefact, constant truth (M0).** Grid over true clearance
(0.2–1.0 L/day), true Q (0.05–10 L/day, including 0.146, 0.1668, 0.344, 0.74, 1.2,
4.003 and 7.14), true V1 (0.8, 1.0, 1.25, 1.6 × the formula value) and true V2
(1.64, 2.5, 4.13 L); 75 kg male, 5 mg/kg, 2 h infusion, noise-free. The estimator
is applied under all three readings of Q.

- *Plausible true Q*: 0.15–2.2 L/day (inter-quartile range of published infliximab
  models, Le Tilly 2020).
- *Consistent with the observed medians*: simulated day-1 and day-3 concentrations
  both within ±10% of 91.8 and 56.0 µg/mL (sensitivity: within the observed IQRs).
- **Refuted** if, over scenarios that are both plausible and consistent, the
  absolute bias of the day-3 estimate (Q read as 0.1668 L/day) stays below 10%.
- **Supported** if bias reaches 10% or more in that set; the share of the set and
  the range of bias are reported, together with whether a falling estimate
  (day 7 below day 3) appears with constant true clearance.
- Reported regardless: bias under the other two readings of Q; the effect of an
  omitted salvage dose; day-30/90 estimates under an assumed 0–2–6 week schedule.
- Stated in advance: a linear model cannot make the estimate depend on dose, so
  M0 alone is expected to fail the dose criterion of E2.

**E2 — dose dependence (M0–M4).** Identical virtual patients are simulated at 5 and
10 mg/kg. For each model, 2,000 parameter sets are drawn from the pre-specified
ranges. Criteria, each evaluated per parameter set:

- (a) estimated early clearance higher at 10 mg/kg: ratio ≥ 1.10 (observed 1.21);
- (b) supra-proportional faecal concentration: 10 : 5 mg/kg ratio ≥ 2.5 on day 1
  (observed 4.8 at the median);
- (c) day 3 ÷ day 1 serum ratio not lower at 10 mg/kg: difference ≥ −0.01
  (observed +0.05 from medians; a ratio of medians, treated with care);
- (d) absolute plausibility: day-1 and day-3 serum levels within the observed IQRs
  at both doses.

A model structure **can** reproduce the pattern if any parameter set meets (a)–(d)
together; it **cannot** if none does. For structures that can, the parameter region
is described and compared with the literature starting values. The mucosal
sink-saturation hypothesis is **refuted for literature-scale targets** if no
parameter set with tissue target ≤ 10 × Ternant's 0.46 nM meets (a) and (b); the
smallest capacity that does is reported.

A model-free check is also reported: the estimator applied directly to the
published group medians (days 1 and 3) by dose.

**E3 — cut-off portability.** For calibrated virtual populations: Cohen's kappa and
misclassification rate between pre-dose formula ≥ 0.627 and on-treatment early
estimate ≥ 0.62; the proportion of virtual patients classified differently by the
on-treatment cut-off when given 5 vs 10 mg/kg; and the 10 mg/kg threshold that
selects the same patients as 0.62 does at 5 mg/kg. The link between albumin and
true clearance is not known for ASUC, so the albumin exponent is varied (0, 0.5,
1.13, 1.54). Interchangeability is **refuted** if kappa < 0.6 in every scenario;
**supported** if kappa ≥ 0.8 in every scenario; otherwise scenario-dependent.

**E4 — failure-type signatures (exploratory, M4).** Virtual non-responders
(inflammation above 60% of baseline on day 7) are labelled *pharmacokinetic
failure* if the same patient responds at 10 mg/kg and *pharmacodynamic failure*
otherwise. Logistic regression with five-fold cross-validation on day-3 serum level,
early clearance estimate, faecal level, and simulated CRP and albumin change. CRP
and albumin are simple assumed functions of I(t). No threshold is pre-specified;
discrimination is reported as cross-validated AUROC. Entirely synthetic.

**E5 — residual exposure at switch.** Optional in the brief; run only if E1–E4 and
the write-up are complete.

**Identifiability (M3, M4).** From the accepted calibration set: the ratio of
posterior to prior inter-quartile range for each parameter (identified if < 0.5).
For leak rate, tissue target and stool recovery, candidate additional measurements
are ranked with the existing measurement-design code (pairs of accepted parameter
sets that differ at least 1.5-fold in the fraction of dose lost in faeces by day 7
must be separated).

## 7. Stopping rule

If E1 shows no meaningful artefact **and** E2 cannot reproduce the dose effect with
any defensible mechanism, the study stops there and reports that.

## 8. Reproducibility

Seeds are fixed and written with every result file together with the git commit,
configuration hash and package versions (`inflammappbpk.provenance`).
`python tasks.py asuc` regenerates all results, figures (PNG and SVG) and tables
under `results/asuc/`.

## E5 addendum (written before E5 was run)

Written on 22 November 2026, after E1–E4 and their write-up were complete and
**before any E5 simulation was run**. E5 is descriptive: no hypothesis is tested
and no threshold below is a safety or efficacy threshold.

**Question.** In a virtual ASUC patient who stops infliximab and switches to another
treatment (for example ciclosporin or another biologic), how much infliximab is
still present in serum and in colon tissue (free and target-bound) at the switch
and in the following weeks, and how does that depend on the first dose, the
salvage dose, true clearance and faecal loss?

**Design.**

- Truth models M3 and M4; the 40 accepted calibration parameter sets closest to
  the targets (as in E4), with patients drawn per set from the published cohort
  covariates (`vpop.draw_patients`). The same virtual patients are used in every
  arm.
- Arms: first dose 5 or 10 mg/kg on day 0 × salvage dose none, 5 or 10 mg/kg on
  day 4 (the study's assumed salvage day) = 6 arms. No infliximab after the
  salvage dose.
- Switch on day 7 or day 14 after the first infusion (design choices: end of the
  first week, as in the trial's response assessment, and the scheduled week-2
  induction dose that the switch replaces). A switch only marks the time from
  which exposure is reported: the new treatment is **not modelled** and has no
  effect on infliximab disposition or on the inflammation state.
- Simulated with `truth_models.simulate` on a daily grid to day 70 (day 14 + 56);
  noise-free truth (no assay noise).

**Outputs** (per model, arm and switch day; median and central 90% over virtual
patients):

1. Serum infliximab (total) and colon tissue infliximab, free and target-bound
   (µg/mL of interstitial volume), at the switch and at +7, +14, +28 and +56 days.
2. Time from the switch until serum falls below 1, 3 and 5 µg/mL (daily
   resolution; 0 if already below at the switch; censored at +56 days and the
   censored share reported).
3. Share of virtual patients with serum above 1, 3 and 5 µg/mL at the switch.
4. Dependence on true clearance (oracle total clearance, days 0–7) and on the
   fraction of the dose lost in faeces by day 7: Spearman correlation with serum
   at the switch, and median time to < 3 µg/mL in the lowest and highest
   quartile.

**Reporting levels.** 3 µg/mL is the lower end of the 3–7 µg/mL trough target of
TAXIT (Vande Casteele 2015, doi:10.1053/j.gastro.2015.02.031, abstract), a
maintenance-phase target in stable patients, not an ASUC or switch threshold.
5 µg/mL is **assumed**: it is the level commonly quoted from the AGA guideline
(Feuerstein 2017, doi:10.1053/j.gastro.2017.07.032), but that value could not be
verified (abstract not available). 1 µg/mL is **assumed** (a round lower
reporting level). None of the three is known to predict infection risk or
interaction with the next treatment.

**What counts as a meaningful finding** (fixed in advance).

- A determinant (first dose, salvage dose: between its levels; true clearance,
  faecal fraction: lowest vs highest quartile) is called **important** if it
  changes the median time to < 3 µg/mL by at least 7 days or the median serum
  level at the switch by at least 1.5-fold; otherwise **minor**.
- Tissue is called **lagging** serum if the median ratio of free tissue to serum
  concentration at +28 days differs from that at the switch by at least 1.5-fold.
- A conclusion is **robust** only if it holds in both M3 and M4.
- Reported regardless: if more than half of the virtual patients are above
  3 µg/mL at a day-7 switch in any arm, residual exposure at that switch is
  called **substantial** for that arm; if fewer than 10% are, **negligible**.

**Caveats fixed in advance.** The models were calibrated to serum and faecal
data on days 1 and 3 only; everything after day 7 is extrapolation. No anti-drug
antibodies (which would shorten exposure). In M4 the inflammation state, which
scales proteolysis and faecal loss, continues to evolve with tissue TNF
neutralisation by infliximab alone. Synthetic output; not a dosing or switching
recommendation.
