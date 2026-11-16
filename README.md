# InflammaPBPK

**Tissue-exposure research lab:** open Experimental validation for an assay-aware
synthetic counterexample, measurement-design screen and newly extracted systemic
PK benchmarks. See [the protocol](research/tissue_exposure_protocol.md) for the
derivation, findings and limits. Run `python scripts/tissue_identifiability.py`
to regenerate the research artifacts.

Windows dashboard: run `powershell -File scripts/run_dashboard.ps1` and open
**http://127.0.0.1:8501**. The ADME journey now includes an offline rotatable
canvas simulation, a system diagram, and a reproducible hypothesis screen.
Playback now runs in the browser without periodic page redraws; pause to update
the detailed snapshot. **Biologic selection** compares nine UC/Crohn's therapies
using sourced terminal-phase references and downloadable PK evidence. Only the
existing anti-TNF scaffold has whole-body tissue simulations.
See [new research lead](research/discovery_2026-11-11.md) and
[tissue literature update](research/literature_update_2026-11-11.md).
Recreate the screen with `.venv/Scripts/python.exe scripts/research_discovery.py`.

An executable **exploratory** anti-TNF pharmacokinetic research platform with
baseline, minimal and whole-body PBPK, numerical tests, a 21-page Streamlit
workspace, inference tools and reproducible scientific reports.

The research dashboard opens on a visual **ADME journey** with timeline playback,
a body exposure map, linked plasma/tissue curves and a conservative drug inventory.
Visible sidebar navigation includes **Data sources and priorities**, with current
file availability, original-source links and prioritised acquisition packages.

**Scientific verdict:** disease-informed tissue prediction improvement is
inconclusive. There are zero usable independent human tissue observations and no
validated infliximab transfer. A limited held-out healthy-trial summary comparison
underpredicts AUC_inf 20.1%, Cmax 15.5%, and AUC_0_336 12.4%. The numerical tests
are not clinical validation. See [final verdict](research/final_report.md),
[scientific findings](research/scientific_findings.md), and
[critical review](research/independent_review.md).

## Install and run

Python 3.12 and uv are required. Every workflow is a task in `tasks.py`, which
needs only the standard library; the Makefile delegates to it, so `make <task>`
and `python tasks.py <task>` are identical. On Windows (no Make or Bash needed):

```powershell
uv sync --frozen --all-extras
.venv\Scripts\python.exe tasks.py test        # tests with coverage
.venv\Scripts\python.exe tasks.py lint        # ruff, ruff format, mypy
.venv\Scripts\python.exe tasks.py reproduce   # regenerate every recorded result
.venv\Scripts\python.exe tasks.py dashboard
```

On Linux, macOS or WSL2:

```bash
bash scripts/install.sh
make test lint
make reproduce
make dashboard
```

The audit of 16 November 2026 (what reproduced, the issues fixed and timings) is
in [docs/audit/](docs/audit/).

The installer uses frozen uv.lock dependencies (reference uv 0.13.5). Without uv,
it bootstraps pinned uv in a local environment. CPU is sufficient. No private data
or GPU is required for the public benchmark. Caches use writable project-local
paths without modifying HOME or proxy/TLS settings.

For the dashboard in Windows PowerShell, see the
[Windows installation commands](docs/installation.md#dashboard-on-windows-powershell).

`make reproduce` obtains the small immutable OSP source, verifies audited public
summary facts, runs supported analyses and simulations, exports 15 figure sets as
PNG/SVG/PDF, builds Markdown/HTML/JSON reports and runs the full tests/static checks.
A cold sensitivity run can take several minutes. `make dashboard` starts Streamlit
on loopback. It does not deploy or publish anything.

## Separate workflows

The **Systemic-to-tissue platform** runs sourced systemic models for vedolizumab,
adalimumab, ustekinumab and risankizumab, connects simulated or measured plasma to
exploratory tissue hypotheses, ranks constrained assays, and includes an audited
synthetic vedolizumab surrogate. See the [five-step milestone and reproduction
instructions](research/systemic_tissue_platform_milestone.md). Clinical qualification
and human tissue validation remain outstanding.

```bash
make check
make data
make baseline
make whole
make analysis
make examples
make figures
make report
make dashboard-smoke
make audit-dashboard
python -m inflammappbpk baseline --route sc --dose-nmol 100 --hours 336
python -m inflammappbpk whole --output results/my_scenario
```

The **ASUC infliximab clearance study** (`src/inflammappbpk/asuc/`) asks whether
the early infliximab clearance used to guide dosing in acute severe ulcerative
colitis measures drug elimination or partly reflects the estimation method. It is
synthetic throughout and uses published aggregate data only. `make asuc` (or
`python tasks.py asuc`, about 50 minutes) regenerates it. Start with the
[protocol](docs/asuc/protocol.md), written before the experiments, then the
[results](docs/asuc/results.md), the [one-page clinician
summary](docs/asuc/clinician_summary.md) and the [questions for the trial
authors](docs/asuc/questions_for_authors.md).

After analyses exist, `python scripts/generate_figures.py` and
`python scripts/build_report.py` regenerate presentation artifacts directly.
The generated report is `results/report/research_report.html`; machine-readable
provenance is in the adjacent JSON. The infliximab figure is explicitly an
evidence-gap panel, not an invented validation plot.

## Repository

- `src/inflammappbpk/`: ODEs, transport, FcRn/TMDD, inference, observation models,
  validated scenario inputs and CLI.
- `dashboard/app.py`: Streamlit/Plotly application with 21 evidence-aware sections.
- The dashboard also includes a user guide, data readiness checks, and PNG graphs
  that work without the interactive chart renderer. A reference graph loads automatically.
- `configs/`: frozen analysis choices, source pins and control provenance.
- `data/benchmarks/`: attributed public aggregate facts; no patient-level records.
- `data/metadata/`: dataset/parameter registries and missingness/provenance.
- `data/asuc/`: published aggregate targets and the sourced parameter table of the ASUC study.
- `scripts/`: acquisition, analysis, figures, reports and clean-install QA.
- `tests/`: unit, numerical, integration and dashboard tests.
- `research/`: literature review, novelty audit, manuscript and scientific verdict.
- `docs/`: equations, assumptions, installation and dashboard guide.
- `results/`: generated, ignored artifacts retained locally and reproducible by code.

See [installation](docs/installation.md), [architecture](docs/architecture.md),
[mathematics](docs/mathematical_model.md), [inference methods](docs/inference_and_validation.md),
[validation](docs/validation.md), [dashboard guide](docs/dashboard_guide.md),
[manuscript](research/manuscript.md), and [current status](PROJECT_STATUS.md).

The [dashboard audit](docs/dashboard_audit.md) records dataset availability, chart
checks and verification limits. Open **User guide** or **Data and system status**
inside the dashboard for usage instructions and the current local file checks.

Whole-body geometry, most kinetics and disease modifiers are assumed. The UI's
weight grid is not a fitted population distribution; its mouse Bayesian panel is
not a human posterior. Infliximab requires explicit acknowledgement and IV route;
it uses a generic scaffold rather than molecule-specific validated parameters.

Generated results and virtual environments are excluded from Git. Article/source
rights and the project's software release licence require author review before a
public release.
