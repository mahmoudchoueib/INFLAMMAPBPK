# Biologics beyond anti-TNF — reviewed 11 November 2026

The dashboard now compares nine molecules using attributed half-life summaries.
The catalogue records indication jurisdiction, PK study population and model coverage.
It is a research reference, not an efficacy ranking or dosing tool. Biosimilars are
not counted as different mechanisms. Small molecules such as JAK and S1P agents
are outside this biologic catalogue.

| Mechanism | Medicines covered | Model extension required |
|---|---|---|
| TNF | Adalimumab, infliximab, golimumab | Molecule-specific binding, absorption, infusion and ADA calibration |
| alpha4beta7 integrin | Vedolizumab | Cell trafficking, receptor occupancy and internalisation |
| IL-12/23 p40 | Ustekinumab | p40 synthesis, binding and complex disposition |
| IL-23 p19 | Risankizumab, mirikizumab, guselkumab | Separate p19 kinetics and relevant Fc interactions |
| TNF; PEGylated Fab | Certolizumab pegol | No Fc region: existing FcRn salvage must not be reused |

Certolizumab is included for its **US Crohn indication**; it is not an EU IBD
indication ([US label](https://dailymed.nlm.nih.gov/dailymed/lookup.cfm?setid=b4c2c9dc-a0bb-4d64-a667-a67ebe88392d),
[EMA indications](https://www.ema.europa.eu/en/medicines/human/EPAR/cimzia)).
Golimumab's IBD indication is UC. Seven other entries cover both UC and Crohn's
within their stated UK/EU label scope. Full indications and restrictions remain
in the linked product information.

## Useful primary tissue and model studies

- [Pauwels et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8528144/):
  prospective vedolizumab study with 37 enrolled adults. Tissue and serum data
  were collected around week 16; random sampling times were adjusted by a
  mixed-effects model. Four reported tissue medians (13.10, 10.30, 7.37, 6.65
  µg/mL across inflammation grades) are retained as **model-adjusted aggregate
  context**, not raw free-ISF observations. The endoscopic trend had p=0.06.
  Supplementary Figures S1/S2 and Tables S1/S2 are linked. Request the original
  paired sample times, dose records, assay processing and adjustment model before
  independent validation; do not treat model-adjusted trough values as independent
  validation of the same PK model.
- [Tissue Exposure Does Not Explain Non-Response, 2021](https://pubmed.ncbi.nlm.nih.gov/33245363/):
  a separate UC study reports tissue–serum correspondence regardless of macroscopic
  inflammation. This is a counterpoint to an assumed universal inflammatory sink;
  obtain full assay and cohort details before pooling studies.
- [Fluorescent vedolizumab distribution, 2024](https://pubmed.ncbi.nlm.nih.gov/38580386/):
  imaging of labelled drug and target cells is a spatial/target-occupancy resource.
  Fluorescent signal is not interchangeable with an absolute free-drug concentration.
- [Ustekinumab CD population PK, 2022](https://pubmed.ncbi.nlm.nih.gov/36150926/)
  and [integrated population analysis](https://pubmed.ncbi.nlm.nih.gov/35442011/):
  candidates for reconstructing a two-compartment absorption/elimination model.
  Subject records and complete parameter/covariate definitions have not been acquired.

## Parameter provenance and interpretation

Each row of `data/metadata/biologic_catalogue.csv` links its label and section.
The comparison solves **C(t)/C(0) = exp(-ln(2)t/t_half)**. It omits absorption,
distribution, dosing and target binding. No terminal half-life is converted into
a whole-body clearance or substituted into the FcRn mechanism.

Specific distinctions retained: the infliximab plotting value 8.75 days is the
midpoint of the reported 8–9.5-day range; ustekinumab uses the EMA approximate
three-week summary (the US IBD label reports 19 days); risankizumab uses the
21-day Crohn estimate for a typical 70-kg subject, not the longer psoriasis value.
Mirikizumab's 9.3 days is a geometric mean; golimumab's reported ±3 days is not
a patient prediction interval. These heterogeneous summaries cannot support
cross-drug efficacy comparisons.

The strongest next dataset acquisition is **paired vedolizumab tissue/serum data
with the original timing and assay metadata**, alongside an independent cohort.
It would test whether an anti-TNF-derived inflammation assumption transfers to
integrin-directed therapy; existing studies give reason not to assume it does.
