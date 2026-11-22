# What does "early infliximab clearance" measure in acute severe colitis?

*One-page summary for clinicians, 16 November 2026. Computer simulation only: the
"patients" are simulated and were matched to published summary figures, not to
individual patients. This is not dosing advice.*

**Why we looked.** PREDICT-UC reported that patients whose early infliximab
clearance was 0.62 L/day or higher did worse. A 2026 review suggests using that
value, or 0.627 L/day from a formula based on albumin and sex, to select patients
for intensified dosing. We asked what the number measures.

**What we did.** We simulated patients whose true rate of drug removal we set
ourselves, gave them infliximab as in the trial, "sampled" blood on the trial
days and applied the trial's published calculation.

**What we found**

1. **The calculation cannot tell drug that has been removed from drug that has
   moved from blood into tissue.** Both make the blood level fall in the first
   days. The calculation assumes one fixed, slow rate of movement into tissue for
   everyone. If the real rate is faster, the result is too high. In simulated
   patients matching the published blood levels it was typically a third too
   high, and the same blood levels fitted true values anywhere from 0.2 to
   0.6 L/day.
2. **The number falls over the first month even when nothing changes in the
   patient.** A simulated patient with a constant true value of 0.5 L/day gave
   0.75, 0.55 and 0.37 at days 3, 7 and 30. The trial reported 0.72, 0.56 and
   0.36.
3. **We could not explain why the number was higher after 10 mg/kg than after
   5 mg/kg.** Drug binding to TNF, uptake by the inflamed bowel wall and loss
   into stool were all tested. None produced it; uptake by the bowel wall
   lowers the number at the higher dose. This is unexplained.
4. **0.62 is the middle value of that trial's patients, who received two
   different doses.** Because the number ran higher after 10 mg/kg, more than
   half of the patients given 10 mg/kg, and fewer than half of those given
   5 mg/kg, were labelled "high clearance".
5. **The albumin formula does not pick the same patients.** In simulation the two
   methods disagreed in 4 to 5 of every 10 patients. The formula depends heavily
   on sex: a man is "high" whenever albumin is below 31 g/L, a woman only at
   26 g/L or below.
6. **Stool drug levels do not yet show how much drug is lost through the
   bowel.** The published figures fit a loss of anything from 2% to 23% of the
   dose in the first week. A stool concentration without the stool volume says
   little.
7. *(Added 22 November 2026.)* **Infliximab is still there when a patient is
   switched.** In simulated patients switched to another treatment on day 7,
   almost all still had blood levels above 3 µg/mL (typically 30 µg/mL after
   one 5 mg/kg dose), and levels took about a month to fall below 3 µg/mL,
   longer after a rescue dose or 10 mg/kg. Simulated patients who remove the
   drug fast (the top quarter) fell below 3 µg/mL within about 10 days. These are extrapolations: antibodies
   against the drug and the new treatment were not simulated, and no level here
   is known to be safe or unsafe for the next treatment.

**What this means for the 0.62 L/day cut-off**

- It can still be a useful warning sign. It summarises how fast the blood level
  falls in the first week, and the trial linked it to outcome. Nothing here
  disputes that link.
- It should not be read as a measured rate of drug loss.
- It belongs to that trial's calculation, sampling days and mix of doses. A value
  from another method, other sampling days or the albumin formula is not the
  same measurement.
- Whether patients above it benefit from more drug is a question for trial data.
  These simulations cannot answer it.

**What the trial team could check from existing records**

1. The unit and source of the fixed tissue-movement value (0.1668).
2. Whether the fall over time and the link with outcome remain when that value is
   changed or estimated.
3. For each dose, how many patients had only the day-1 and day-3 samples. In
   simulation, two samples give a value about 30% higher than four.
4. Whether every rescue dose was entered with its real time and amount.
5. Whether the cut-off performs equally within each dose group.
6. How often the albumin formula and the measured value agree in the same
   patient.
7. Whether stool weight or volume was recorded.

The full list is in [questions_for_authors.md](questions_for_authors.md); methods
and all results, including what failed, are in [results.md](results.md).

**Limits.** No patient-level data. Infusion time and exact sampling times were
assumed. Because the dose effect is unexplained, our simulations are missing
something.
