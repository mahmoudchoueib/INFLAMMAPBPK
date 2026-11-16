# Tissue exposure: an assay-aware identifiability experiment

Research update: 12 November 2026. Status: mathematical counterexample and
synthetic experiment design, not an established biological or clinical finding.

## Question and significance

Can plasma plus total-biopsy drug measurements determine free intestinal drug
exposure, or can transport and binding mechanisms remain indistinguishable?
The practical objective is to identify the measurements needed before fitting a
more complicated PBPK or machine-learning model.

The implemented counterexample gives **3.25-fold different 0–56-day free AUCs**
despite identical plasma and total-biopsy curves. Across 12 hypothetical kinetic
backgrounds, the contrast is 2.81–3.57-fold. This is an existence result under
specified assumptions, not the likely range in patients or a confidence interval.
Neither an accurate fit nor more total-biopsy sampling alone resolves this family.

## Literature boundary and prior art

- [Lavezzi et al., 2018](https://doi.org/10.1007/s10928-018-9608-7)
  already studied mPBPK-TMDD identifiability and sampling design. Some of their
  structures are identifiable under their assumptions; our counterexample is
  specific to the stated local model and observation scheme, not a universal
  impossibility theorem for antibody PBPK.
- [Eigenmann et al., 2017](https://doi.org/10.1113/JP274819) combined direct
  interstitial sampling in mice with correction for tissue composition and PBPK.
  This supplies experimental precedent for a distinct interstitial readout, not
  evidence that the procedure is validated for human intestinal biopsies.
- A [2026 vedolizumab PBPK study](https://doi.org/10.1007/s40262-026-01682-w)
  already incorporates TMDD and disease-dependent target abundance. A new
  vedolizumab PBPK implementation alone is not a defensible novelty claim. Its
  supplement is downloaded with a hash; Tables S1/S2 supply aggregate Japanese
  systemic PK benchmarks. Its simulation files are available by author request,
  not acquired here.
- [Pauwels et al.](https://doi.org/10.1093/ibd/izab053) used lysed biopsies,
  protein normalisation, an assumed 1 mm³ biopsy volume, and model-adjusted trough
  estimates. These measurements cannot simply be labelled free interstitial drug.
- [Van den Berghe et al.](https://doi.org/10.1093/ecco-jcc/jjaa239) found no
  tissue-exposure difference between response groups with adequate serum exposure.
  Differences in cohorts, sampling and assays need resolving before pooling.
- [Gabriëls et al.](https://doi.org/10.1136/gutjnl-2023-331696) provide a
  fluorescent-tracer and blocking experiment that motivates a binding-sensitive
  readout. Fluorescence is not a calibrated free-drug concentration.
- [Ungar et al.](https://doi.org/10.1093/ecco-jcc/jjab067) provide a counterweight
  to an exposure-only explanation: receptor saturation does not establish response.

These sources motivate the question; they do not supply the numerical rates in
the synthetic laboratory. This is a targeted literature scan, not a systematic
review establishing publication novelty. Compartment-model nonidentifiability
itself is established methodology; the proposed contribution is an assay-specific,
IBD-focused design and independently validated application.

## Implemented model and exact ambiguity

Let P be an externally supplied plasma concentration, F free tissue drug and B
reversibly bound tissue drug on a common hypothetical concentration basis:

```text
dF/dt = kin*P - (kexit + kbind)*F + koff*B
dB/dt = kbind*F - (koff + kint)*B
Y = recovery * [blood_fraction*P + (1-blood_fraction)*(F + w*B)]
```

All five rates have units day^-1. kbind is a lumped pseudo-first-order rate, not
an affinity constant; this is not a saturable receptor model. kexit combines local
return/loss and is not individually identified as lymph flow or degradation.
Internalised drug leaves the detectable pools. The baseline driver is
P(t)=20*exp(-ln(2)*t/26), a prescribed terminal decay, not a 300-mg dosing simulation.
The initial tissue pools are empty. Plasma has no tissue feedback here.

For equal free/bound detection w=1, put z=kbind+koff+kint and
b=kexit*(koff+kint)+kbind*kint. The transfer function from P to F+B is

```text
Htotal(s) = kin*(s+z) / [s^2 + (kexit+z)*s + b]
```

Keeping kin, kexit, z and b fixed and choosing q=kint generates the exact family:

```text
koff = [b - q*(kexit+z) + q^2] / (kexit-q)
kbind = z-koff-q
```

Only nonnegative, nonsingular members are retained. This preserves the total
output for any common plasma input and zero tissue initial conditions, not just
the exponential example. The free-drug transfer numerator changes, so free AUC
changes. All 41 family members and trajectories are saved. Equal assay recovery
and blood contribution preserve the equality. Known differential detection (w≠1)
can break it; unknown selectivity creates additional nuisance uncertainty.

The rates (kin=.15, kexit=.2, kbind=.8, koff=.1, kint=.05), recovery=.7 and
blood_fraction=.05 are deliberately hypothetical. Endpoints q=.005 and .06 define
the reported contrast. Different chosen ranges change its magnitude. Mass balance
is audited only for the local subsystem in concentration-equivalent units.

## Measurement and timing experiment

The tool computes log-sensitivity ranks and a pairwise signal-separation score.
Seven total-biopsy times have rank 4/5 for the five rates. One calibrated free
readout restores rank 5/5 if the assay settings are known. If recovery and blood
fraction are also unknown, biopsy plus one free readout remains rank 6/7.
Full local rank is not proof of global uniqueness or useful practical precision.

The design screen compares 12 backgrounds (four plasma half-lives and three
local-rate scales) at 12 candidate times. It maximises worst-case separation of
the two preselected models, assuming independent error SD sqrt((CV*C)^2+floor^2).
It does not optimise all parameters or simulate a clinical trial. At CV=.15 and
floor=.1 µg/mL, day 28 ranks highest for free drug. Across nine noise assumptions,
the top candidate shifts between days 21, 28 and 42. Those times are consequences
of the toy input and rates, not a recommendation to schedule biopsies then.

## A falsifiable development path

1. **Assay pilot before model fitting.** Use controlled ex vivo recovery and
   dilution experiments. Establish what fraction of free, surface-bound and
   internalised drug each assay detects, whether processing changes binding,
   the quantification limit, and specimen volume/protein conversions. Measure a
   blood-contamination marker. Reject a free-drug interpretation if selectivity
   and recovery cannot be established.
2. **Paired study design.** Use opportunistic clinically indicated sampling with
   dose history, same-time serum, measured tissue normalisation, site and
   histology. Where feasible, compare inflamed/noninflamed sites within patient.
   Add an orthogonal calibrated free or binding-sensitive readout. Feasibility
   and prospective protocol review precede patient sampling.
3. **Competing models.** Compare systemic exposure alone, tissue transport, and
   tissue binding/retention explanations with the same measurement model. Include
   subject/site effects and correlated measurement error. Profile parameter and
   free-exposure uncertainty; do not rely on fit quality alone.
4. **Independent evaluation.** Split by patient and study, never by biopsy row.
   Keep all samples from a patient together; deduplicate trial cohorts. Evaluate
   a held-out free/bound observation and interval coverage before any association
   with response. A failure to improve held-out prediction rejects the extra
   mechanism; a response association still does not establish causality.

The raw-data contract is in `data/templates/tissue_exposure_samples.csv`. It is
empty by design. The published group medians and supplement endpoints are not
individual observations and cannot supply patient-level ML training labels.

## Why no clinical ML model yet?

For the counterexample, identical inputs map to different latent answers. A
point-predicting ML model trained on synthetic labels would select the simulator's
assumptions, not learn which mechanism a patient has. The useful first output is
an equivalence set and a measurement recommendation. Later, ML could accelerate
likelihood calculations or model measured residual variation, evaluated on
independent patients against the mechanistic baseline.

## Reproduce

```powershell
.venv/Scripts/python.exe scripts/tissue_identifiability.py
.venv/Scripts/python.exe scripts/acquire_tissue_identifiability_source.py
.venv/Scripts/python.exe scripts/curate_vedolizumab_supplement.py
.venv/Scripts/python.exe -m pytest tests/test_tissue_exposure.py -q
```

Results: `results/tissue_identifiability/`. Interactive lab: **Experimental
validation → Tissue-exposure research lab**. The numerical tests also compare
matrix propagation with an independent ODE integrator and test a nonexponential
plasma input.
