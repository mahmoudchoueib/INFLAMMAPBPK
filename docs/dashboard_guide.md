# Using InflammaPBPK

## Start and see your first graph

Open **http://localhost:8501** while the local server is running. In Windows
PowerShell, start it from the repository folder with:

```powershell
.\.venv\Scripts\python.exe -X utf8 -m streamlit run dashboard/app.py
```

Keep that terminal open. Ctrl+C stops a server started in that terminal. See
`docs/installation.md` for installation; in WSL2 Ubuntu use `make dashboard`.

**ADME journey** opens with an exploratory reference simulation, body map and
linked charts: 70 kg, one 40 mg SC administration, 28 days. This is a research example,
not a treatment recommendation.

1. Use the visible page list in the sidebar's **Workspace** tab. There is no
   navigation dropdown. **Data sources and priorities** is directly below ADME.
2. Charts start in **Interactive** mode for hover values, legend selection and zoom.
   In the sidebar's **Scenario** tab, choose **Static images** for PNG exports.
3. Open **Scenario**, expand the relevant controls, edit them, and press
   **Run exploratory simulation** near the top of the form.
4. Open **Plasma pharmacokinetics**, **Tissue distribution** or **FcRn recycling**.
   Changing pages preserves the successful simulation.
5. Expand **Displayed configuration and numerical audit** to inspect the exact
   inputs, fingerprint and mass balance, or download the configuration and CSV.

The caption identifies the reference preview or last successful run. Form edits
only take effect after Run. Invalid inputs show an error and preserve the previous
successful result, which is not a run of the invalid inputs.

## Pages and what to expect

| Page | Contents and usage |
| --- | --- |
| ADME journey | Play or scrub the timeline; inspect the ADME pathway, body map, plasma/tissue curves, disjoint drug inventory and all-organ exposure heatmap. |
| Data sources and priorities | Evidence summary, searchable source catalogue with current local availability, original-source links, full literature register, and six prioritised data acquisition packages. |
| Project overview | Plasma preview, evidence counts and starting instructions. |
| Whole-body physiology | Organ volumes, flows and an illustrative flow graph. |
| Biologic selection | Implementation and evidence table; no simulation graph. |
| Plasma pharmacokinetics | Free venous plasma curve and exposure summaries. |
| Tissue distribution | Free interstitial curves; select at least one region. |
| Intestinal inflammation model | Automatic configured/reference transport comparison. Curves overlap at reference settings. |
| FcRn recycling | Endosomal inventories and cumulative recycling/elimination curves. |
| Target-mediated disposition | Occupancy curves with nonzero target sites. With both targets at zero, occupancy is undefined and no occupancy graph is drawn. |
| Dose and schedule simulator | Administration times and the administered/remaining/eliminated balance graph. |
| Population variability | Automatic three-weight comparison; change the spread. All weights must be within 40–150 kg. |
| Parameter sensitivity | Stored Sobol analysis; select an endpoint. Live controls do not refit it. |
| Bayesian uncertainty | Stored mouse 7E3 posterior and in-sample predictive data; not a human PBPK posterior. |
| Model comparison | Stored synthetic A–E comparison; select the generating model. |
| Experimental validation | One held-out healthy-trial aggregate comparison and evidence gaps. |
| ASUC clearance lab | Synthetic virtual patient: true infliximab clearance against the published on-treatment estimator and the pre-dose formula. Not a dosing tool. |
| Literature and parameter provenance | Controls, Model parameters, Datasets and Literature tabs. |
| Data and system status | Current file presence, source checksums, readable chart data and optional-source availability. |
| User guide | This guide and its downloadable copy. |

## Try a transport experiment

Choose **regional_hypothesis** as Disease scenario. Expand **Regional transport
hypotheses**, change the regional PS multiplier from 1 to 2, and press Run. Open
**Intestinal inflammation model** to compare against reference transport at the
same dose, weight, target and FcRn settings. These are hypotheses, not observed
inflamed/non-inflamed patient tissue curves.

For an occupancy experiment, set positive soluble or membrane target sites in
**FcRn and target hypotheses**, press Run, and open **Target-mediated disposition**.
The target amounts and kinetics are assumptions; occupancy does not validate them.

## Follow the injected biologic

In **ADME journey**, drag **Simulation time** to select a solver sample. The day
and hours, concentrations, inventory values, body-map colours and chart markers
update together. **Play timeline** runs smoothly in the browser and stops at the end;
pause to scrub. Moving pathway dashes illustrate direction only, not flux speed.
Body-map dot sizes are fixed; colours use a common concentration scale over the
full run. The map is stylised compartment anatomy, not a clinical image.

Select Absorption, Distribution, Metabolism or Elimination for a mechanism
explanation. SC enters a depot, then lymph and blood; IV bolus bypasses the depot.
FcRn protects and recycles drug. Endosomal degradation, complex removal and
non-bioavailable SC loss share one eliminated/lost sink. There are no separate
urinary or faecal excretion states. The stacked chart sums disjoint inventories;
recycling flux and unbound targets are excluded to prevent double counting.

The research objective is to test whether externally supported regional
inflammation physiology improves intestinal exposure prediction while preserving
plasma agreement. Independent paired biopsy/serum evidence is still required.

## Find sources and plan data collection

Open **Data sources and priorities** from Workspace. Filter by **Present** or
**Missing locally**, or search a molecule, study, identifier or filename. The
catalogue unites the dataset registry, acquisition manifests and benchmark
manifest by local path. File presence is checked now; historical retrieval and
recorded checksums are shown separately. Presence alone does not verify content
or rights. Use **Data and system status** for required-source checksum checks.

Download the source catalogue, literature register or acquisition priorities as
CSV. Priorities describe why each dataset matters, its minimum useful metadata
and the scientific decision it would enable. Matched intestinal biopsy and serum
with dose/time/segment/assay information is the first priority. Calibration and
validation cohorts must remain separate.

## Data readiness and stored analyses

The required benchmark consists of the pinned public OSP 7E3 source and README,
and the versioned human summary CSV. Extraction yields **174 aggregate mouse
observations across 24 profiles**. The human CSV has **five aggregate endpoints
from two trials**, with calibration and validation separated. There are no
patient-level records or independent human tissue observations.

**Data and system status** checks the current checkout. Historical retrieval
notes are kept separate from current optional-source presence. TAURUS matrices,
candidate papers and other optional sources are not required for the supported
benchmark. A dataset-registry entry does not mean its raw file is present.

Sensitivity, Bayesian, comparison and validation pages use stored analyses,
which do not change with the live scenario. In WSL2 Ubuntu, regenerate missing
sources, analyses, 15 PNG/SVG/PDF figure sets and reports with:

```bash
bash scripts/install.sh
make reproduce
```

The report is `results/report/research_report.html`. Results and virtual
environments are excluded from Git and must be generated in a new checkout.

To repeat the dataset and dashboard audit on Windows:

```powershell
.\.venv\Scripts\python.exe -X utf8 scripts/audit_dashboard.py
```

It checks all 21 pages in both chart modes and writes
`results/quality/dashboard_audit.json`. It reports missing required files and
runtime/chart errors. Browser appearance still requires a visual check.

## If a graph is missing

- Refresh after an update. If the sidebar is collapsed, use its upper-left arrow.
- Select **Chart display → Static images**. PNGs do not need Plotly's browser
  renderer; each has a **Download chart PNG** button.
- Biologic selection, provenance, guide and status are information pages.
- Select at least one tissue region. Enable target sites before expecting an
  occupancy graph.
- If Run shows an error, fix the inputs and run again. Check the displayed
  configuration and fingerprint to identify the successful snapshot.
- For stored-analysis graphs, check **Data and system status** and regenerate
  missing or invalid files using the commands above.
- If the page cannot connect, start the server and open its printed URL in a
  normal browser such as Brave. Use the exact port shown by Streamlit.

## Interpretation and limits

Every control documents units, bounds, defaults, source and evidence in its help
and the provenance table. Bounds are computational guardrails, not validated
physiological intervals. Reference disease settings require PS/flow/lymph factors
of 1. Clinical severity and albumin are not converted to transport coefficients.

IV is an instantaneous bolus; infusion is not implemented. SC uses a depot and
lymph transit. Absorption controls are inactive for IV. Absolute mg and mg/kg
differ: weight-normalised dosing changes total dose when weight changes. All
administrations must fit within the simulation horizon. Weight scaling is assumed.

Infliximab requires explicit acknowledgement and IV route. It uses a generic
scaffold without drug-specific calibration or external validation. Tissue curves
are free interstitial concentrations, not biopsy homogenates. Recycled flux counts
repeated passages and is excluded from remaining-drug mass. The three-weight grid
is a sensitivity experiment, not a fitted population interval.

The tissue-prediction hypothesis remains **inconclusive**. Zero usable independent
human tissue observations and no validated infliximab transfer are available.
Numerical tests and plausible curves do not establish clinical accuracy. This
application provides no clinical dosing advice.
# November 2026 dashboard repair and research additions

On Windows, launch with `powershell -File scripts/run_dashboard.ps1` from this
checkout and open **http://127.0.0.1:8501**. A separate Spyder Streamlit process
was listening on IPv6 port 8501, so `localhost` could reach a different frontend.
Use the project virtual environment and reload the page after changing server versions.

The ADME page includes an offline canvas projection of the compartment network.
Drag or use arrow keys to rotate; the simulation slider supplies its concentration
values. Particle motion indicates conceptual routes, not flux, counts or individual
molecules. The body map and pathway are rendered in isolated frames to preserve SVG.
The whole-system diagram connects evidence, dosing, solver, assays and validation.

A saved 64-scenario research screen and nine robustness checks are available below
the journey. These results are separate from the current sidebar scenario and are
labelled as unvalidated hypotheses. Data sources and priorities includes newly
reviewed studies, attributed aggregate facts and actual supplement retrieval status.


## Smooth playback and multi-biologic evidence

Use the controls under the scene to play, pause, change speed or scrub time.
Playback interpolates solver samples without repeated Streamlit redraws; it
holds dose discontinuities until administration. Pause/release the slider to
update the nearest exact solver snapshot in the metrics, maps and plots.

Open **Biologic selection** (or the comparison shortcut on ADME journey) for
nine medicines, UC/Crohn filters, target mechanisms, terminal kinetics, 17
additional PK facts and four vedolizumab tissue summaries. Every parameter
retains its units, population and source. Four entries also have sourced systemic
models in the new platform; none has calibrated tissue predictions. Certolizumab is explicitly US-CD
and lacks the Fc region required for the current FcRn salvage mechanism.

## Tissue-exposure research lab

Open the ADME shortcut or **Experimental validation** to compare tissue models
that have identical total-biopsy output but different free exposure. Adjust the
internalisation and assay-selectivity controls to inspect the assumptions. The
lab is a separate synthetic experiment, not the sidebar whole-body simulation.
The saved measurement-design screen includes assay-calibration and noise checks.
Download the report, curves, empty raw-data template and 22 attributed systemic
PK benchmarks from the 2026 vedolizumab supplement. The protocol explains the
mathematical derivation and the proposed validation path.

## Systemic-to-tissue platform

Use the ADME or catalogue shortcut to open the four-biologic workflow. Its controls
are separate from the sidebar whole-body scaffold. **Simulation** shows the sourced
systemic model and exploratory free/bound tissue trajectories, with CSV export.
**Evidence** shows reserved vedolizumab endpoints or clearly labelled consistency
checks for other modules. **Measurement design** accepts simulated or uploaded
plasma and assay CSVs; choose assays, noise, budget and sampling constraints to rank
measurements. CSV column names and units appear beside each uploader. Files named
`synthetic_*` in `data/templates` are test examples, never clinical observations.

**ML surrogate** approximates the fixed 168-day vedolizumab schedule only. It shows
test and parameter-corner errors and can compare predictions with the exact solver.
Its speed and synthetic accuracy do not validate tissue biology. The diagram above
the controls explains the workflow; the [milestone report](../research/systemic_tissue_platform_milestone.md)
records the evidence, data corrections, limitations and reproduction commands.

## ASUC clearance lab

Open **ASUC clearance lab** to simulate one virtual patient with acute severe
ulcerative colitis. Set the true clearance, the true distribution parameters, the
dose and an optional salvage dose; the page shows the simulated serum curve, the
four sampling days, the true clearance over days 0-7 and the clearance returned by
the PREDICT-UC estimator under the three readings of its fixed Q, with the salvage
dose entered or left out of the estimator input. The pre-dose formula value is
shown for the chosen albumin and sex. Everything on the page is synthetic; the
study protocol, results and limits are in `docs/asuc/`.
