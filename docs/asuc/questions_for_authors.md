# Questions for the PREDICT-UC team

Re: Li Wai Suen CFD, et al. Early infliximab levels and clearance predict outcomes
after infliximab rescue in acute severe ulcerative colitis. *Gastroenterology*
2026;170:118–131.

These questions come from a simulation study that re-implemented the clearance
estimation described on p.121 and applied it to synthetic patients. None of them
questions the trial; each asks for a detail that the paper does not state and that
changes how the clearance values should be read. They are ordered by how much the
answer matters.

## A. The fixed parameters

1. **What is the unit of Q = 0.1668?** The paper prints no unit. Read as L/day it is
   43 times smaller than the Fasanmade value (7.14 L/day) cited as its source; read
   as L/h it is 4.0 L/day. In our re-implementation only the L/day reading can
   produce estimates near those published: with Q at 4.0 or 7.14 L/day the model
   cannot reach the observed day-1 levels at any clearance, and the estimate falls
   to the lower bound of the search. Can you confirm L/day, and say where the value
   comes from (it is not in Fasanmade 2009, whose Table 3 gives Q = 7.14 L/day;
   is it from Whaley 2023, Supplementary Table 2, which reports in L/h)?
2. **Were V1, V2 and Q held at the same values for every window**, including
   day 30 and day 90, and was V1 computed from baseline weight?
3. **Was the fit one-parameter least squares on log concentration** (clearance only,
   common residual variance), or was a residual variance estimated per patient or
   fixed? Were there bounds on clearance, and did any patient reach them?

## B. Dosing records and timing

4. **How were salvage doses entered into the estimation?** Initial non-responders
   received a second dose between day 3 and day 7. Were the actual dose amounts and
   clock times of every infusion used for each patient?
5. **What was the infusion duration**, and was it the same for 5 and 10 mg/kg?
6. **When were the "day 1", "day 3", "day 5" and "day 7" samples drawn relative to
   the start of the first infusion** (hours), and relative to any salvage infusion
   on the same day? Was a day-3 or day-5 sample ever taken after a salvage dose
   given that day?
7. **For the day-30 and day-90 windows, what doses were given between day 7 and
   day 90 in each induction strategy**, and were the day-14 and day-42 samples
   pre-dose troughs?

## C. The dose comparison

8. **Estimated early clearance was higher at 10 mg/kg (0.69 vs 0.57 L/day).** Applying
   the estimator to the published group medians for days 1 and 3 gives almost the
   same value at both doses (about 0.63 vs 0.61 L/day for a 74.6 kg man). The
   difference therefore seems to arise from the day-5 and day-7 samples, or from
   which patients contributed them. Could you share, by initial dose:
   - the day-3 window clearance (medians and IQR);
   - the number of patients with day-5 and day-7 samples, and how many had only
     day-1 and day-3 samples (for example because they were discharged). In our
     simulations a patient with only the first two samples gets an estimate about
     30% higher than the same patient with all four, so a large difference in
     this number between the arms could produce the dose effect by itself;
   - the median day-5 and day-7 serum levels, separately for patients with and
     without a salvage dose;
   - sex and weight (the fixed V1 depends on both).
9. **Could the per-patient day 3 ÷ day 1 serum ratio be summarised by dose** (median
   and IQR)? The paper gives it by response; the ratio of group medians (0.61 at
   5 mg/kg, 0.66 at 10 mg/kg) is not the same quantity.
10. **Were high-concentration samples diluted in the same way in both arms**, and was
    dilution linearity checked above 150 µg/mL?

## D. The 0.62 L/day threshold

11. The paper describes the high and low clearance groups as two halves split at the
    median (p.121), 66 patients each. **Is 0.62 L/day simply the cohort median of
    early clearance?** If so, it depends on this cohort's mix of doses (91 : 44) and
    on which samples each patient had. Has it been compared with an
    outcome-optimised threshold, or examined within each dose group?
12. The 2026 *JCC* review uses "≥0.62 or ≥0.627 L/day" for both the on-treatment
    estimate and the pre-dose albumin formula. **In PREDICT-UC, how often did the
    two definitions agree in the same patient?** Day-0 albumin and sex are available
    for nearly all patients, so the cross-tabulation should be possible.

## E. Faecal infliximab

13. **Was any measure of stool output recorded** (frequency is in Table 1; weight or
    volume for the collection?), so that concentration could be converted to an
    amount for even a subset?
14. **What was the lower limit of quantification in stool supernatant** and how many
    samples were below it at each dose? The dose ratio of faecal concentrations is
    about 9 at the lower quartile, 4.8 at the median and 1.8 at the upper quartile
    on day 1, which suggests the difference is concentrated among patients with
    little or no detectable drug at 5 mg/kg.
15. **Does the assay detect infliximab fragments in stool?** Brandse 2015 noted that
    the Sanquin assay detects intact antibody and F(ab')2 but may miss Fab.

## F. Data that would settle the main question

16. Would you be willing to **re-estimate clearance with Q (and V2) freed or set to
    alternative published values**, and report whether the fall from day 3 to day 30
    and the association with outcome persist? In our simulations a patient with
    constant clearance shows a falling estimate whenever true distribution is faster
    than the fixed Q assumes.
17. Alternatively, could **de-identified serum level–time–dose records** be shared
    under the data-availability statement, for an individual-level re-analysis?
