# ASUC infliximab clearance study — results

16 November 2026. Protocol: [protocol.md](protocol.md) (committed before any
experiment ran, commit `5463089`). Deviations from it are listed in section 8.

> **Everything here is synthetic.** Virtual patients were simulated from models and
> compared with **published aggregate** numbers only. No patient-level data were
> used. Nothing is validated against individual patients. Nothing here is a dosing
> recommendation.

## Summary

| Question | Answer from this study |
|---|---|
| Is the early clearance a property of the patient's elimination, or partly a product of the method? | **Partly a product of the method.** With the distribution parameters fixed as printed, the same day-1 and day-3 levels are produced by true clearances from 0.20 to 0.60 L/day, depending on how fast the drug distributes. The estimate overstates true clearance by a median of 36% in scenarios that match the published levels, and it falls from day 3 to day 7 to day 30 in a patient whose clearance never changes (E1: hypothesis supported). |
| Which mechanisms reproduce the published observations together? | **None of those tested reproduces the higher estimated clearance at 10 mg/kg.** Serum TNF binding, a saturable tissue target, faecal loss and an inflammation feedback all leave the estimate equal or lower at the higher dose (E2). Supra-proportional faecal levels need a tissue target of at least 6.3 nM, about 14 times the literature value. Mucosal sink saturation with a literature-scale target is refuted. |
| Are the ≥0.62 (on-treatment) and ≥0.627 L/day (pre-dose) cut-offs interchangeable? | **No (refuted under the pre-registered criterion).** In every scenario the two definitions agree little better than chance (kappa −0.01 to 0.28) and label the same virtual patient differently in 38–54% of cases. The pre-dose formula labels 60% of this cohort "high clearance", largely by sex (E3). |
| *(Added later, M5)* Do FcRn saturation and protein-losing colitis change these answers? | **No for the dose effect and for E3; partly for albumin.** FcRn saturation by 10 mg/kg raises the estimate by at most 0.7% (refuted for plausible FcRn capacity). The albumin–clearance correlation is reproduced in direction and size (ρ −0.22 vs −0.27), but the albumin exponent of true clearance is −0.58, not −1.54. Cut-off agreement stays near chance (kappa 0.10–0.13). M5 was added after the other results were seen (section M5). |
| *(Exploratory)* Which bedside measurements separate the two kinds of failure? | **Not answered.** In the assumed model, serum level, clearance estimate and faecal level barely separate the two kinds of failure (AUROC 0.54–0.59). The apparent value of CRP and albumin change (0.73) is built into the model (E4). |
| *(Added later, descriptive)* How much infliximab remains when a patient is switched to another treatment on day 7 or 14? | **Substantial in every simulated arm.** At a day-7 switch, 98–100% of virtual patients still have serum infliximab above 3 µg/mL (median 30 µg/mL after a single 5 mg/kg dose); the median time to fall below 3 µg/mL is about a month after the switch, and longer after a salvage dose or 10 mg/kg. Patients with high true clearance clear it much faster. Extrapolated beyond the calibration data (E5). |

The stopping rule (protocol section 7) was not triggered: E1 showed an artefact,
so the study continued although E2 could not reproduce the dose effect.

Negative results are results. The failures are stated in each section and
collected in section 6.

## 1. E1 — the estimator applied to a patient with constant clearance

Design: 2,604 noise-free scenarios (true clearance 0.2–1.0 L/day × 31 values of
true Q from 0.05 to 10 L/day × 4 central volumes × 3 peripheral volumes), 75 kg
man, 5 mg/kg, 2-hour infusion. The PREDICT-UC estimator is applied with Q read
three ways. Code: `asuc/experiments/e1_estimator_artefact.py`; output:
`results/asuc/e1_estimator_artefact/`.

**Pre-registered criterion.** Refuted if the absolute bias of the day-3 estimate
stays below 10% across scenarios with plausible true Q (0.15–2.2 L/day) whose
day-1 and day-3 levels are within 10% of the published medians (91.8 and
56.0 µg/mL). **Verdict: supported.**

| Quantity, in the 105 scenarios that are plausible and match the medians | Value |
|---|---|
| True clearance | 0.20–0.60 L/day |
| True Q | 0.16–1.58 L/day |
| Day-3 estimate | 0.54–0.77 L/day (median 0.64) |
| Bias of the day-3 estimate | −4% to +282% (median +36%); at least 10% in 88% of scenarios |
| Day-7 ÷ day-3 estimate | 0.49–1.05; below 1 in 90% of scenarios |
| Day-30 estimate (assumed 0–2–6-week schedule) | 0.14–0.61 L/day (median 0.38); bias −31% to +1% |
| Day-90 estimate (same assumed schedule) | 0.16–1.33 L/day (median 0.53); not interpretable |

Sensitivity (levels within the published inter-quartile ranges, 341 scenarios):
bias −21% to +293% (median +41%), at least 10% in 82%, falling estimate in 79%.

What this means:

1. **The estimate does not separate elimination from distribution.** The day-3
   estimate is a function of two concentrations. The same two concentrations
   arise from a true clearance of 0.2 L/day with fast distribution or 0.6 L/day
   with slow distribution. With V1, V2 and Q fixed, the estimator attributes all
   of the early fall to elimination.
2. **A falling estimate does not need a falling clearance.** One example from the
   grid: true clearance constant at 0.50 L/day, true Q 0.63 L/day, V1 as in the
   estimator's formula, V2 2.5 L. The estimates are 0.75 (day 3), 0.55 (day 7)
   and 0.37 L/day (day 30, assumed schedule). The published medians are 0.72,
   0.56 and 0.36. This does not show that clearance was constant in the trial;
   it shows that the published fall cannot by itself show that it was not.
   The same scenario gives 0.56 L/day at day 90 against a published 0.39, so the
   match does not extend to day 90 under the assumed schedule.
3. **Only one reading of Q can produce the published values.** Read as L/h
   (4.0 L/day) or replaced by Fasanmade's 7.14 L/day, the estimator cannot reach
   the published day-1 levels at any clearance and returns the lower bound of
   the search (0.005 L/day) in 100% of the scenarios that match the medians. The
   printed value therefore has to be 0.1668 L/day, which is 43 times slower than
   the Fasanmade value it is attributed to. Truths with rapid distribution fit
   inside the published inter-quartile ranges only if the total volume is at
   most 4.2 L (the estimator assumes 7.4 L).
4. **Model-free check.** The estimator applied to the published group medians of
   days 1 and 3 (74.6 kg) gives 0.63 (male V1) or 0.69 L/day (female V1) at
   5 mg/kg and 0.61 or 0.67 L/day at 10 mg/kg. The day-1 and day-3 medians
   carry no sign of a higher clearance at 10 mg/kg. The published difference
   (0.69 vs 0.57 L/day over days 1–7) must come from the day-5 and day-7
   samples, from which patients contributed them, or from the make-up of the
   two arms.

Figures: [bias by true clearance and true Q](figures/bias_heatmap_day3.png),
[estimate by window against true Q](figures/estimate_vs_true_q.png).

## 2. E2 — does any mechanism make the estimate depend on dose?

Design: identical typical virtual patients at 5 and 10 mg/kg; 2,000 parameter
sets per model from the recorded ranges; four pre-registered criteria per set.
Code: `asuc/experiments/e2_dose_dependence.py`.

| Model | (a) clearance ratio ≥ 1.10 | (b) faecal ratio ≥ 2.5 | (c) serum ratio not lower | (d) levels inside IQRs | all four |
|---|---|---|---|---|---|
| M0 linear | 0% | 0% | 100% | 15.0% | 0% |
| M1 + serum TNF (Berends) | 0% | 0% | 100% | 14.6% | 0% |
| M1 with Ternant central target | 0% | 0% | 100% | 14.3% | 0% |
| M2 + tissue target | 0% | 0% | 100% | 15.6% | 0% |
| M3 + faecal loss | 0% | 4.8% | 100% | 13.8% | 0% |
| M4 + inflammation feedback | 0% | 4.0% | 100% | 14.1% | 0% |

- **No structure meets criterion (a) in any parameter set.** The largest ratio
  of estimated early clearance (10 : 5 mg/kg) is 1.00 for M0, M1, M2, M3 and M4
  and 1.02 for the Ternant variant. The published ratio is 1.21.
- **Saturable binding pushes the estimate the wrong way.** When a target
  saturates at the higher dose, a smaller share of the dose is removed through
  it, so both the true clearance over days 0–7 and the serum-based estimate are
  equal or *lower* at 10 mg/kg (estimate ratio down to 0.67, true ratio down to
  0.71, for tissue targets above 20 nM). Faecal loss of free tissue drug can
  raise the true clearance at 10 mg/kg, by at most 7%, and the estimate does
  not follow it.
- **Supra-proportional faecal levels are possible, with a large target.**
  Criterion (b) is met in 4.8% (M3) and 4.0% (M4) of sets, with ratios up to 18.
  All of them have a tissue target of at least 6.3 nM (M4) or 6.9 nM (M3); the
  literature value is 0.46 nM (Ternant 2021, Table 2). **Mucosal sink saturation with a
  literature-scale target (≤ 4.6 nM): refuted.**
- (a) and (b) are never met together.

**Two non-mechanistic explanations, tested under a linear truth** (3,000 virtual
patients, the same patients in both arms, salvage dose on day 4 at the published
frequencies):

- *Salvage dose left out of the estimator's dosing record* (pre-registered). The
  10 : 5 ratio of median early estimates is 0.98 with correct records and 1.03
  with the salvage dose omitted. **This does not reproduce the dose effect.**
  Omission also drives the estimate to the lower search bound in more than half
  of the salvaged patients at 5 mg/kg, which would have been noticed.
- *Unequal sample availability* (**post hoc**, added after E1 and E2 had been
  seen; a lead, not a test). A patient with only the day-1 and day-3 samples
  gets an estimate 1.30 times that of the same patient with all four samples
  (0.76 vs 0.59 L/day). If the share of such patients differed between the arms,
  the arm medians would differ with no difference in the patients. A ratio of
  1.10 needs a difference in that share of at least 40 percentage points, and
  the published 1.21 needs at least 80 (for example 90% at 10 mg/kg against 10%
  at 5 mg/kg). An imbalance of that size between randomised arms is unlikely
  but can be checked from the trial records in minutes (question 8 in
  [questions_for_authors.md](questions_for_authors.md)).

**Result of E2: the published dose effect on estimated clearance is not
explained** by any mechanism or record-keeping scenario examined here.

Figure: [dose dependence across parameter sets](figures/dose_dependence.png).

## 3. Calibration, hold-out test and identifiability

Method: approximate Bayesian computation by rejection; each draw is a virtual
trial of 100 patients at 5 mg/kg and 50 at 10 mg/kg; the closest 5% of draws are
accepted. Calibration targets: serum medians and quartiles on days 1 and 3 at
both doses; faecal median and quartiles at 5 mg/kg (M3, M4). Code:
`asuc/calibration.py`, `asuc/experiments/calibrate.py`.

| | M0 | M3 | M4 |
|---|---|---|---|
| Draws / accepted | 4,000 / 200 | 12,000 / 600 | 12,000 / 600 |
| Distance tolerance reached (best draw) | 0.62 (0.20) | 1.05 (0.38) | 1.06 (0.39) |
| True clearance, population median (L/day) | 0.43 (0.22–0.66) | 0.45 (0.29–0.70) | 0.39 (0.24–0.64) |
| Simulated day-3 estimate (L/day) | 0.67 (0.57–0.75) | 0.68 (0.51–0.84) | 0.67 (0.49–0.81) |
| Median bias of the day-3 estimate | +38% (0% to +169%) | +36% (−2% to +125%) | +52% (+3% to +148%) |
| Share of true clearance leaving in faeces | none (by construction) | 15% (4–40%) | 13% (3–36%) |
| Dose fraction in faeces by day 7 | — | 9% (2–23%) | 8% (2–21%) |

Ranges are the central 90% of accepted sets.

**Quality of fit.** The serum targets are reproduced (accepted medians within 9%
of every target except the day-3 lower quartile at 10 mg/kg, which is 10–12%
high). The
faecal targets are reproduced at the median (1.35 vs 1.5 µg/mL on day 1) but
**not in their spread**: the published quartiles at 5 mg/kg are 0.2 and
7.0 µg/mL (35-fold), the simulated ones 0.7 and 2.7 µg/mL (4-fold). The models
do not reproduce the published share of patients with almost no faecal drug.
This is why the tolerance for M3 and M4 is larger than for M0.

**Hold-out test** (pre-registered rule: the published value lies inside the
central 90% of accepted simulations and that interval is narrower than
five-fold).

| Held-out target | Published | M0 | M3 | M4 |
|---|---|---|---|---|
| H1 faecal median, 10 mg/kg, day 1 (µg/mL) | 7.2 | not simulated | 2.8 (1.1–8.0): inside, interval too wide → **not predicted** | 2.8 (1.1–7.9): **not predicted** |
| H1 faecal median, 10 mg/kg, day 3 | 4.7 | not simulated | 2.3 (0.9–6.1): **not predicted** | 2.0 (0.7–5.1): **not predicted** |
| H2 early clearance, 5 mg/kg (L/day) | 0.57 | 0.53 (0.41–0.67): predicted | 0.55 (0.41–0.73): predicted | 0.51 (0.39–0.68): predicted |
| H2 early clearance, 10 mg/kg | 0.69 | 0.53 (0.40–0.66): **not predicted** | 0.54 (0.40–0.72): predicted by the rule, see below | 0.50 (0.37–0.66): **not predicted** |
| H3 day-7 clearance (assumed salvage timing) | 0.56 | 0.51 (0.38–0.66): predicted | 0.52 (0.38–0.71): predicted | 0.48 (0.36–0.64): predicted |
| H4 faecal–clearance rank correlation, day 1 | 0.36 | not simulated | 0.22 (−0.12 to 0.68): interval too wide → **not predicted** | 0.21 (−0.14 to 0.67): **not predicted** |
| H4 same, day 3 | 0.36 | not simulated | 0.13 (−0.23 to 0.59): **not predicted** | 0.17 (−0.20 to 0.59): **not predicted** |
| Predicted | | 2 of 7 | 3 of 7 | 2 of 7 |

Reading the hold-out honestly:

- **The dose effect is not predicted by any model.** M3 passes the letter of
  the rule for the 10 mg/kg clearance because its interval is wide enough to
  contain 0.69, not because it produces a dose effect: its median is lower at
  10 mg/kg (0.54) than at 5 mg/kg (0.55). The simulated 10 : 5 ratio of early
  clearance is 0.98 (0.87–1.11) in M3, 0.98 (0.89–1.12) in M0 and 0.98
  (0.86–1.10) in M4. A ratio of 1.21 or more occurs in 0%, 0.5% and 0.8% of
  accepted virtual trials. Chance imbalance between arms of this size is
  therefore an unlikely explanation, in agreement with the published P = .0037.
  The pre-registered rule was too lenient for this target; the direction of the
  effect should have been part of it.
- **The faecal dose ratio is not predicted.** Simulated faecal medians roughly
  double with the dose (day-1 ratio 2.1, central 90% 1.4–3.3 in M3; 2.0,
  1.3–3.2 in M4); the published ratio is 4.8. A ratio of 4.8 or more occurs in 0.8% (M3) and 0% (M4) of accepted sets.
- The day-7 estimate and the 5 mg/kg early estimate are predicted by all three
  models, including the linear one. They follow from the estimator and the
  serum levels and say little about mechanism.

**Identifiability** (identified if the inter-quartile range of the accepted sets
is less than half that of the prior).

| Parameter | M0 | M3 | M4 |
|---|---|---|---|
| Central volume scale | **0.31, identified** | **0.44, identified** | **0.43, identified** |
| True clearance | 0.67 | 0.65 | 0.63 |
| True Q | 0.75 | 0.68 | 0.67 |
| Peripheral volume | 1.00 | 1.01 | 1.02 |
| Stool recovery of intact drug | — | 0.56 | 0.64 |
| Leak from serum / shedding from tissue | — | 0.82 / 0.90 | 0.80 / 0.91 |
| Tissue target baseline | — | 0.96 | 0.94 |
| All other tissue, leak and inflammation parameters | — | 0.91–1.01 | 0.93–1.06 |

- **Only the central volume is identified** by the published aggregate data. True
  clearance and true Q are not: in M0 they trade off against each other (rank
  correlation −0.78 among accepted sets), which is the E1 result seen from the
  other side.
- **Leak rate, tissue target and stool recovery are not identified.** The
  fraction of the dose lost in faeces by day 7 is compatible with anything from
  2% to 23%.

**Which additional measurement would identify the faecal loss?** Ranking by the
existing measurement-design code, one measurement added at a time, for a
typical patient at 5 mg/kg. The quantity to resolve is the fraction of the dose
lost in faeces by day 7.

| Added measurement | Best day | Rank variance explained, M3 / M4 |
|---|---|---|
| 24-hour faecal infliximab mass with an assay that also recovers fragments | 3 | 0.99 / 0.99 |
| 24-hour faecal mass of intact drug (concentration × measured stool volume) | 1–2 | 0.25 / 0.07 |
| Faecal supernatant concentration alone (as in PREDICT-UC) | 1 | 0.13 / 0.03 |
| Serum level | 2–7 | 0.02 / 0.07 |
| Free drug in a colon biopsy | 1 | 0.01 / 0.01 |

The first row is close to measuring the quantity itself, so its score is
expected. The informative part is the rest of the table: a faecal
concentration without a stool volume, and a faecal mass of intact drug without
knowing how much is degraded before measurement, each leave most of the
uncertainty in place. Even the best single measurement does not separate every
pair of accepted parameter sets: the worst pair is separated by 0.21 (M3) and
0.05 (M4) standard deviations of the difference between two measurements, at an
assumed assay CV of 20%.

Figure: [true clearance compatible with the aggregate targets](figures/true_clearance_posterior.png).

## 4. E3 — are the two "high clearance" cut-offs interchangeable?

Design: the 40 closest accepted parameter sets of M0 and of M3, 250 virtual
patients each (10,000 per scenario), simulated at 5 and at 10 mg/kg with a
salvage dose at the published frequencies. The pre-dose formula (Battat, with
day-0 albumin and sex) is compared with the on-treatment early estimate. The
link between albumin and true clearance is unknown in ASUC, so it is varied from
none to the Fasanmade exponent; a last scenario also gives women the formula's
lower clearance. Code: `asuc/experiments/e3_cutoff_portability.py`.

**Pre-registered criterion.** Interchangeability refuted if kappa is below 0.6 in
every scenario. **Verdict: refuted.**

| Truth model | Albumin exponent of true clearance | Sex effect on true clearance | Kappa | Same patient labelled differently | "High" by pre-dose formula | "High" on treatment (5 mg/kg) |
|---|---|---|---|---|---|---|
| M0 | 0 | none | −0.00 | 54% | 60% | 34% |
| M0 | 0.5 | none | 0.10 | 48% | 60% | 35% |
| M0 | 1.13 | none | 0.22 | 41% | 60% | 36% |
| M0 | 1.54 | none | 0.28 | 38% | 60% | 38% |
| M3 | 0 | none | −0.01 | 54% | 60% | 37% |
| M3 | 0.5 | none | 0.09 | 48% | 60% | 37% |
| M3 | 1.13 | none | 0.18 | 43% | 61% | 39% |
| M3 | 1.54 | none | 0.22 | 41% | 61% | 41% |
| M0 | 1.54 | as in the formula (×0.764) | 0.28 | 39% | 60% | 31% |
| M3 | 1.54 | as in the formula (×0.764) | 0.22 | 41% | 60% | 34% |

- **The two definitions are different measurements that share a number.** Even
  when true clearance depends on albumin and sex exactly as the pre-dose formula
  assumes, agreement is poor (kappa 0.22–0.28).
- **The pre-dose formula is dominated by sex in this cohort.** This follows from
  the formula alone, with no simulation: a man is "high clearance" (≥ 0.627
  L/day) whenever albumin is below 31 g/L, a woman only when it is at or below
  26 g/L. The cohort mean is 27.1 g/L. The formula median in the virtual
  cohort is 0.68 L/day; the true clearance median compatible with the published
  levels is 0.38–0.46 L/day.
- **The on-treatment estimate ranks patients better than the pre-dose formula**
  in these virtual populations: rank correlation with true clearance 0.76–0.86,
  against 0.00–0.53 for the formula. This is an optimistic figure for the
  on-treatment estimate, because every patient in a virtual population was given
  the same Q; between-patient differences in distribution would lower it.
- **Dose.** In these models the same patient is labelled differently at 5 and at
  10 mg/kg in 7–9% of cases (kappa 0.80–0.85), mostly from assay noise, and the
  10 mg/kg threshold that selects the same patients is 0.60–0.61 L/day. The
  models contain no systematic dose effect (E2), so this is a lower bound. The
  published medians themselves say more: 0.69 L/day at 10 mg/kg and 0.57 at
  5 mg/kg lie on opposite sides of 0.62. More than half of the patients given
  10 mg/kg, and fewer than half of those given 5 mg/kg, were therefore in the
  "high clearance" group. The 0.62 L/day value is the median of a cohort that
  mixed the two doses 91 : 44.

Figure: [agreement by albumin link](figures/kappa_by_albumin_link.png).

## 5. E4 — exploratory: separating the two kinds of failure

Design: 12,000 virtual patients from the 40 closest accepted M4 sets, the
TNF-driven fraction of inflammation drawn uniformly per patient. A virtual
non-responder at 5 mg/kg (inflammation above 60% of baseline on day 7) is a
*pharmacokinetic failure* if the same patient responds at 10 mg/kg and a
*pharmacodynamic failure* otherwise. Code: `asuc/experiments/e4_failure_signatures.py`.

- 9,301 of 12,000 virtual patients (78%) do not respond at 5 mg/kg. Of these, 631
  (7%) respond at 10 mg/kg.

| Early measurements used | Cross-validated AUROC |
|---|---|
| All of the below | 0.75 (SD 0.01) |
| CRP change to day 3 and albumin change to day 7 | 0.73 (SD 0.02) |
| Serum level, clearance estimate and faecal levels | 0.65 (SD 0.03) |
| Faecal levels, days 1 and 3 | 0.59 (SD 0.02) |
| Early clearance estimate | 0.55 (SD 0.02) |
| Serum level, day 3 | 0.54 (SD 0.02) |

**This experiment does not answer its question.** Three reasons:

1. CRP and albumin are assumed functions of the same inflammation variable that
   defines the labels. Their AUROC is circular.
2. The virtual response rate (22%) was not calibrated and is far below the 63% of
   trial patients who did not need a salvage dose. In this model, doubling the
   dose rescues few patients because drug exposure is rarely limiting; that is an
   assumption of the model, not a finding about patients.
3. What can be said is narrow: *if* response is limited mainly by how much of the
   inflammation is TNF-driven, then drug levels, the clearance estimate and
   faecal levels carry little information about who would benefit from a higher
   dose.

Figure: [classifier comparison](figures/classifier_auroc.png).

## E5 — residual exposure at switch

Added 22 November 2026. Pre-registered in the E5 addendum of
[protocol.md](protocol.md) (commit `0f4faa8`), written after E1–E4 and their
write-up were complete and before E5 was run. Descriptive: no hypothesis is
tested.

Design: the 40 closest accepted parameter sets of M3 and of M4, 50 virtual
patients each (2,000 per model), the same patients in every arm. First dose 5 or
10 mg/kg on day 0; salvage dose none, 5 or 10 mg/kg on day 4; no infliximab
afterwards. Switch on day 7 or day 14. The next treatment is **not modelled**: the
switch only marks the time from which exposure is reported. Noise-free truth on a
daily grid to day 70. Code: `asuc/experiments/e5_residual_exposure.py`; output:
`results/asuc/e5_residual_exposure/`.

Reporting levels (not safety thresholds): 3 µg/mL, the lower end of the TAXIT
maintenance trough target (Vande Casteele 2015, abstract); 5 µg/mL, *assumed*
(commonly quoted from the AGA guideline, value not verified); 1 µg/mL, *assumed*.

**Serum infliximab at the switch** (M3: median and central 90% of virtual
patients; M4 medians are within 10% of M3 at a day-7 switch and up to 13% higher
at day 14) and share of virtual patients above 3 µg/mL.

| First / salvage dose (mg/kg) | Switch day 7, M3 (µg/mL) | Above 3 µg/mL (M3 / M4) | Switch day 14, M3 (µg/mL) | Above 3 µg/mL (M3 / M4) |
|---|---|---|---|---|
| 5 / none | 30 (6–55) | 98% / 98% | 14 (1.4–36) | 90% / 91% |
| 5 / 5 | 86 (33–141) | 99% / 100% | 35 (4.3–82) | 96% / 98% |
| 5 / 10 | 144 (61–229) | 99% / 100% | 57 (7.2–128) | 98% / 99% |
| 10 / none | 60 (12–111) | 98% / 99% | 28 (2.8–73) | 95% / 96% |
| 10 / 5 | 117 (40–197) | 99% / 100% | 50 (5.8–118) | 98% / 98% |
| 10 / 10 | 173 (67–283) | 99% / 100% | 71 (8.6–164) | 98% / 99% |

**After the switch** (5 mg/kg, no salvage, switch on day 7; M3 / M4 medians):

| Days after switch | 0 | +7 | +14 | +28 | +56 |
|---|---|---|---|---|---|
| Serum (µg/mL) | 29.9 / 30.4 | 14.0 / 15.3 | 7.8 / 9.3 | 3.3 / 4.1 | 0.8 / 1.0 |
| Free colon tissue (µg/mL) | 4.8 / 4.3 | 1.9 / 1.9 | 1.0 / 1.0 | 0.40 / 0.41 | 0.09 / 0.09 |
| Target-bound colon tissue (µg/mL of interstitial volume) | 2.5 / 2.3 | 2.0 / 1.6 | 1.6 / 1.0 | 1.0 / 0.70 | 0.39 / 0.30 |

**Time from the switch until serum falls below each level** (median days, daily
resolution; 56+ means more than half of the virtual patients were still above
the level 56 days after the switch):

| First / salvage (mg/kg), switch day | < 5 µg/mL (M3 / M4) | < 3 µg/mL | < 1 µg/mL |
|---|---|---|---|
| 5 / none, day 7 | 21 / 25 | 30 / 34 | 51 / 56+ |
| 5 / none, day 14 | 14 / 18 | 23 / 27 | 44 / 50 |
| 10 / none, day 7 | 34 / 40 | 43 / 50 | 56+ / 56+ |
| 10 / none, day 14 | 27 / 33 | 36 / 43 | 56+ / 56+ |
| 5 / 10, day 7 | 44 / 52 | 55 / 56+ | 56+ / 56+ |
| 10 / 10, day 7 | 49.5 / 56+ | 56+ / 56+ | 56+ / 56+ |

All arms, levels and percentiles are in `time_below_levels.csv`.

**Pre-registered classification.**

- *Residual exposure at a day-7 switch*: **substantial** (more than half above
  3 µg/mL) in all 6 arms in both models. No arm is *negligible*.
- *Determinants* (important = median time to < 3 µg/mL changes by ≥ 7 days or
  median serum at the switch by ≥ 1.5-fold):
  - **Salvage dose** (10 mg/kg vs none): important in every arm, switch day and
    model (serum at the switch 2.5–4.9-fold higher). Robust.
  - **True clearance** (upper vs lower quartile of the oracle clearance, days
    0–7): important everywhere, and the largest effect. Robust. Serum at a
    day-7 switch is 0.30–0.56 times as high in the upper quartile. After
    5 mg/kg without salvage, the upper quartile falls below 3 µg/mL a median 9
    (M3) or 10 (M4) days after a day-7 switch, while more than half of the lower
    quartile is still above 3 µg/mL 56 days later. Rank correlation of serum at
    the switch with true clearance: −0.66 to −0.90.
  - **Faecal loss** (upper vs lower quartile of the fraction of the dose lost in
    faeces by day 7): important everywhere (serum ratio 0.33–0.72; rank
    correlation −0.34 to −0.45). Robust, but not independent of true clearance:
    faecal loss is part of it in these models, and it is not identified by the
    published data (section 3).
  - **First dose** (10 vs 5 mg/kg): important without a salvage dose or with a
    5 mg/kg salvage (about 2-fold higher serum at the switch and 13–16 days
    longer to < 3 µg/mL without salvage). After a 10 mg/kg salvage it is minor
    in M3 at a day-14 switch (1.25-fold, 5 days) and not resolved within
    56 days in M4. Not robust across all arms.
- *Tissue lagging serum*: **no**, in every arm. The ratio of free tissue to
  serum concentration stays at 0.16–0.22 (M3) and 0.12–0.18 (M4) from the
  switch to 28 days later (change at most 1.3-fold; criterion 1.5-fold).

Observed but not pre-registered (descriptive): target-bound tissue drug falls
more slowly than free tissue drug. After 5 mg/kg without salvage it is about
half the free concentration at a day-7 switch and three to four times it 56 days
later. In the upper 5% of virtual patients (large tissue target) it hardly falls
over 56 days in M4. The tissue target size behind this is not identified by the
published data (section 3), so this reflects the model's prior range, not a
finding about patients.

What this means, and what it does not:

1. **In these models, a switch on day 7 or 14 does not start from an
   infliximab-free patient.** Serum levels above the lower end of the
   maintenance trough target are the rule at the switch and typically persist
   for weeks, longer after a salvage dose or a 10 mg/kg first dose.
2. **Patients with high clearance clear it much faster.** PREDICT-UC linked
   higher early clearance to worse outcome, so the patients who are switched
   may sit in the upper part of the clearance distribution. The population
   medians above may therefore overstate residual exposure in patients who
   fail. How much depends on the link between clearance and failure, which
   these models do not contain.
3. **Limits.** Everything after day 7 is extrapolation from models calibrated to
   days 1 and 3. Anti-drug antibodies, which would shorten exposure, are not
   modelled. The next treatment has no effect on infliximab disposition or on
   inflammation here. The reporting levels have no established link to
   infection risk, to interaction with ciclosporin or another biologic, or to
   outcome. Synthetic output; not a switching or dosing recommendation.

Figure: [serum and free tissue infliximab after a switch](figures/residual_exposure.png).

## M5 — FcRn, albumin and IgG

**Added after the results above had been seen.** Pre-registered in the M5
addendum of [protocol.md](protocol.md) (commit `ba1e286`), written before any M5
code ran. Code: `asuc/truth_models.py` (M5), `asuc/vpop.py`
(`protein_loss_state`), `asuc/experiments/m5_fcrn.py`; output:
`results/asuc/m5/`. Run time 4 min.

**What M5 adds to M4.** (1) Proteolytic clearance depends on FcRn occupancy, in
the saturable form fitted to human IgG data by Kim 2007 (Km 140 µM; endogenous
IgG competes; infliximab is assumed to compete like endogenous IgG). (2) Enteric
protein loss: whole serum lost into the lumen at a clearance that removes
infliximab, IgG and albumin alike, with its own eliminated state; the
infliximab lost counts in the faecal level. (3) Each virtual patient's loss is
derived from their day-0 albumin by an albumin steady state (Kim 2007 albumin
kinetics, albumin synthesis s × healthy, s a hypothesis between 0.5 and 1), and
their IgG from the IgG steady state with the same loss. With every M5 parameter
switched off, M5 reproduces M4 exactly, and M0–M4 outputs were checked
bit-identical before and after the change.

### (b) E2 on M5: can FcRn saturation by 10 mg/kg raise the estimate?

2,000 parameter sets, typical patient (74.6 kg man, albumin 27.1 g/L),
criteria unchanged.

| Criterion | M5 |
|---|---|
| (a) clearance ratio ≥ 1.10 | 0% |
| (b) faecal ratio ≥ 2.5 | 1.8% |
| (c) serum ratio not lower | 100% |
| (d) levels inside IQRs | 14.4% |
| all four | 0% |

- **No.** The largest ratio of estimated early clearance (10 : 5 mg/kg) is
  1.007 over all 2,000 sets (Km 353 µM, p_max 0.99) and 1.003 over the 999 sets
  with FcRn values near Kim 2007 (Km 70–280 µM, p_max ≥ 0.5). Median 1.00
  (central 90%: 0.95–1.00). **FcRn saturation as the explanation of the dose
  effect: refuted for literature-plausible capacity** (pre-registered rule).
- The reason is the one stated in advance: endogenous IgG is about 70–80 µM
  and 10 mg/kg adds about 1–1.5 µM of infliximab, so the FcRn load changes by
  about 2%. Within the ranges scanned (Km down to 35 µM, up to 560 µM), no
  combination comes near a 10% change.
- The largest **true** clearance ratio (days 0–7) is 1.11, in one set with a
  large tissue target (112 nM) and fast shedding; its estimated ratio is 0.84,
  in the wrong direction. This is the saturable-tissue-sink behaviour already
  seen in M3 and M4, not FcRn.
- Supra-proportional faecal levels (b) again need a tissue target of at least
  7.4 nM (16 × Ternant's value). (a) and (b) are never met together.

### Reduced calibration of M5 (REDUCED: 2,000 draws)

The M3 and M4 calibrations used 12,000 draws; this one used 2,000 to stay
within the time limit, so its 100 accepted sets give wide intervals.

| | M5 (reduced) |
|---|---|
| Draws / accepted | 2,000 / 100 |
| Distance tolerance reached (best draw) | 0.97 (0.43) |
| True clearance, population median (L/day) | 0.43 (0.27–0.62) |
| Share of true clearance leaving in faeces (incl. protein loss) | 23% (8–48%) |
| Early estimate 5 / 10 mg/kg (L/day) | 0.54 (0.39–0.66) / 0.51 (0.40–0.67) |
| 10 : 5 ratio of early estimates | 0.98 (0.86–1.10) |
| Faecal median day 1, 5 / 10 mg/kg (µg/mL) | 1.8 (0.8–3.8) / 3.6 (1.4–8.2) |

Hold-out (pre-registered rule): **3 of 7 predicted** — H2 at 5 mg/kg, H3, and
H4 on day 3 (0.26, interval 0.01 to 0.58, just narrower than the 0.6 limit).
Not predicted: H1 on both days (interval too wide), H2 at 10 mg/kg (0.51,
0.40–0.67: the published 0.69 lies outside), H4 on day 1 (interval too wide).
The H4 day-3 pass is the first H4 pass in the study; it rests on 100 accepted
sets and an interval only just inside the width limit, so it is weak. Enteric
protein loss links faecal drug to clearance, which pushes the correlation the
right way.

Identifiability: as in M0–M4, only the central volume (IQR ratio 0.48) is
identified. The FcRn Km (1.05), p_max (0.93) and albumin synthesis (0.81) are
not identified by the aggregate targets.

### (a) Does M5 reproduce the albumin association?

40 closest accepted sets, 250 virtual patients each, trial dose mix, salvage
doses as in E3.

| Pre-registered check | Published | M5, median over sets (central 90%) | Within band? |
|---|---|---|---|
| A1 Spearman ρ, early estimate vs day-0 albumin | −0.27 (band −0.42 to −0.10) | −0.22 (−0.43 to −0.01) | yes |
| A2 albumin exponent of true clearance | −1.54 (band −2.31 to −1.03) | −0.58 (−1.05 to −0.06) | **no** |

**Verdict: direction only.** M5 produces the correlation of the published size
with the clearance *estimate*, but the underlying dependence of true clearance
on albumin is about a third of the Fasanmade exponent. In M5 the rank
correlation of *true* clearance with albumin is −0.27 (−0.58 to −0.02) with an
exponent of only −0.58: between-patient variation in clearance that has nothing
to do with albumin dilutes the correlation, and the estimate weakens it a little
further (−0.22). So a correlation of the published size is compatible with an
albumin exponent well below Fasanmade's; the published −0.27 does not by itself
require a strong albumin effect on clearance.

- The derived enteric protein clearance is plausible: median 0.057 L/day over
  sets (75% of virtual patients have some loss), against a faecal
  α1-antitrypsin clearance of 0.104 L/day in Crohn's disease and 0.018 in
  controls (Hundegger 1992). No accepted set was flagged as implausible
  (> 0.3 L/day), so the "plausible subset" result is identical.
- Median endogenous IgG 71 µM (healthy reference 81 µM). Lower IgG means more
  FcRn protection of infliximab, which works *against* the albumin association;
  the enteric loss dominates.
- The link from albumin to protein loss is a hypothesis; one study found no
  correlation between α1-antitrypsin clearance and albumin in IBD (Fischbach
  1987), another an inverse one (Grill 1984).

### (c) E3 on M5

| Scenario | Kappa (trial mix) | Labelled differently | Rank correlation of pre-dose formula with true clearance |
|---|---|---|---|
| Albumin link from the mechanism, no sex effect | 0.10 | 48% | 0.24 |
| Same, women's clearance × 0.764 as in the formula | 0.13 | 48% | 0.35 |

**The E3 verdict does not change** (kappa < 0.6 in both scenarios; refuted). A
mechanistic albumin link gives the pre-dose formula some ranking ability
(rank correlation 0.24–0.35) but agreement with the on-treatment cut-off stays
near chance. The 10 mg/kg threshold matching 0.62 at 5 mg/kg is 0.60 L/day,
and 8% of virtual patients change class between doses, as in M0 and M3.

Figure: [M5: FcRn, dose and albumin](figures/m5_fcrn.png).

## 6. Negative results and failures, collected

1. No mechanism tested reproduces the higher estimated clearance at 10 mg/kg
   (E2 criterion (a): 0 of 12,000 parameter sets). Saturable binding moves the
   estimate in the opposite direction.
2. The calibrated models do not reproduce the 4.8-fold faecal difference between
   doses (simulated about 2-fold). Supra-proportional faecal levels need a tissue
   target about 14 times the literature value or larger.
3. The calibrated models do not reproduce the spread of faecal levels (35-fold
   between quartiles in the paper, about 4-fold simulated).
4. Hold-out test: 2 of 7 (M0), 3 of 7 (M3) and 2 of 7 (M4) targets predicted, and
   the three that pass are the least informative.
5. Leak rate, tissue target and stool recovery cannot be identified from the
   published aggregate data. Neither can true clearance or true Q separately.
6. The day-90 clearance is not matched by the constant-clearance scenario that
   matches days 3, 7 and 30 (assumed dosing schedule).
7. The median early estimate in the calibrated virtual populations (0.51–0.54
   L/day) is below the published cohort median of 0.62 L/day.
8. E4 is uninformative for the reasons given above.
9. Omitting the salvage dose from the dosing record does not reproduce the dose
   effect. Unequal sample availability could, but only with an imbalance of 80
   percentage points between randomised arms.
10. E5: tissue does not lag serum by the pre-registered criterion; free tissue
    concentrations follow serum at a near-constant ratio after the switch.
11. M5 (added later): FcRn saturation does not reproduce the dose effect (largest
    estimated ratio 1.007 of 2,000 sets; criterion 1.10). M5 reproduces the
    albumin correlation only in direction and size of ρ, not the Fasanmade
    albumin exponent (−0.58 vs −1.54). It does not change the E3 verdict. Its
    calibration is reduced (2,000 draws) and its FcRn parameters are not
    identified.

## 7. What was not done

- **E5** (residual exposure at a switch) was not part of the original run; it
  was added on 22 November 2026 under a protocol addendum (section E5 above).
- **M5** (FcRn/albumin/IgG module) was not run with the original study. It was
  added afterwards (section M5) with a **reduced** calibration (2,000 draws);
  M5 was not run through E1, E4 or E5, and its calibration was not repeated at the
  12,000 draws used for M3 and M4.
- Day-30 and day-90 clearance were not calibration or hold-out targets: the
  dosing between day 7 and day 90 is not given in the paper. E1 reports them
  under an assumed 0–2–6-week schedule only.
- Anti-drug antibodies were not modelled (early window).
- No individual-level analysis: no such data are available.

## 8. Limitations

- Aggregate data only. A model that matches medians and quartiles can still be
  wrong about individuals.
- Assumed, because the paper does not state them: 2-hour infusion; samples at
  exactly 1, 3, 5 and 7 days after the start of the infusion; serum and faecal
  lower limits of quantification of 0.03 µg/mL; salvage dose on day 4.
- Salvage doses were assigned at random at the published frequencies. In the
  trial they followed non-response.
- Covariates were sampled independently (no joint distribution is published).
  True central volume was assumed to follow the estimator's weight and sex
  formula up to a scale factor. Q was the same for every patient in a virtual
  population.
- Ternant 2021, Fasanmade 2009, Battat 2021, Kevans 2018 and the four systemic-model
  sources were checked against their full texts on 22 November 2026; every value
  used matches (details in the protocol, section 2, note of 22 November). One
  assumption is outside the source: Ternant fixes target turnover at 20 /day,
  above the assumed range (0.17–5.12 /day) of the M1-Ternant variant; a scratch
  sensitivity run with 20 /day gave the same E2 verdict (largest 10 : 5 ratio
  1.015). The source of Q = 0.1668 is still unknown: it is not in Fasanmade, and
  Whaley 2023 reports its population values only in Supplementary Table 2, which
  is not available.
- The closest mechanistic prior work, Portillo 2026, models TNF–receptor–antibody
  binding with one infliximab compartment. It has no ASUC parameters, no tissue
  or faecal compartment, no dose comparison and no analysis of the estimator, so
  nothing here could be checked against it.

## 9. Deviations from the protocol

1. **Post-hoc analysis.** The unequal-sample-availability scenario (section 2)
   was added after E1 and E2 had been seen. It is labelled post hoc wherever it
   appears and no verdict rests on it.
2. **Correction before reporting.** The omitted-salvage scenario first drew the
   random patient effects separately for the two arms (ratios 0.96 and 1.00).
   It now uses the same patients in both arms (0.98 and 1.03). The conclusion is
   the same.
3. **Hold-out rule.** The rule counted the 10 mg/kg early clearance as predicted
   by M3. Section 3 reports that pass and explains why it is not a prediction of
   the dose effect. The rule was not changed.
4. **Parameters added after the protocol** (before E4 ran, class *assumed*):
   `ASUC_E4_CRP_EXP` and `ASUC_E4_ALB_GAIN`, which link the inflammation state to
   CRP and albumin in E4 only.
5. **Details the protocol left open:** 4,000 (M0) and 12,000 (M3, M4) calibration
   draws; virtual arms of 100 and 50 patients (the trial had 91 and 44); E3 on M0
   and M3 with one added scenario in which sex affects true clearance as in the
   formula; a second score (rank variance explained) reported beside the design
   screen in the measurement ranking.
6. The effect of an omitted salvage dose is reported in E2 (section 2), not in
   the E1 grid.
7. Figure layout was corrected after the results were seen (labels and legends
   only; no data or criteria changed).
8. **E5** was pre-registered in an addendum written after E1–E4 had been seen
   (the protocol made E5 conditional on E1–E4 being complete). Parameters added
   with it, class *assumed* except where stated: `ASUC_E5_LEVEL_1`,
   `ASUC_E5_LEVEL_3` (literature estimate), `ASUC_E5_LEVEL_5`. E5 used the
   accepted calibration sets of the run in section 3, unchanged. The
   observation on target-bound tissue drug in the E5 section is not
   pre-registered. The E5 figure legend was moved inside a panel after the
   first run (layout only).
9. **M5 was added after the main results had been seen.** The protocol listed
   M5 as "not planned". Its addendum (protocol, "M5 addendum", commit `ba1e286`)
   was written after E1–E4 were known but before any M5 code ran. Knowing that
   no M0–M4 structure produced the dose effect and that E3 was refuted shaped
   the choice to test M5 and its questions; the arithmetic expectation that
   FcRn saturation would be too small was written down beforehand. Details the
   addendum left open: the albumin-check simulation used its own seed
   (20261124); the M5 calibration writes `results/asuc/calibration/accepted_M5.csv`
   so that E3's code can be reused unchanged; the M5 figure's axis ticks were
   fixed after the first render (layout only). No M5 parameter was changed after
   the runs. M0–M4 outputs were verified bit-identical before and after M5 was
   added, so no earlier result changed.

## 10. Reproducing these results

`python tasks.py asuc` (or `python scripts/run_asuc.py`) regenerates every table
and figure under `results/asuc/` and copies the figures cited here to
`docs/asuc/figures/`. Run times on the development laptop: E1 3 s, E2 12 s,
calibration 47 min, E3 83 s, E4 47 s, E5 31–51 s, M5 4 min
(`python scripts/run_asuc.py --only m5`). Seeds: E2 20261116; calibration
11601 (M0), 11603 (M3), 11604 (M4); E3 20261117; E4 20261118; E5 20261122;
E1 is noise-free; M5: E2 20261122, reduced calibration 11605, albumin check
20261124, E3 20261123. Every
result file has a `.meta.json` sidecar with the seed, git commit, configuration
hash and package versions. Parameters, with unit, source and evidence class:
`data/asuc/parameters.csv`. Targets: `data/asuc/targets.csv`.
