# Repository inventory — 16 November 2026

Branch `audit-and-asuc`. Counts are of git-tracked files unless stated. Nothing in
this repository is validated against individual human tissue or patient data; all
tissue-level output is synthetic.

## Authoritative checkout

| Location | Role | Evidence |
|---|---|---|
| `Project PBPK/INFLAMMAPBPK/` | **Authoritative.** Git repository, remote `origin` (github.com/mahmoudchoueib/INFLAMMAPBPK), branches `main`, `inflammapbpk-platform`, `dashboard-audit`, `audit-and-asuc`. | Newest pre-audit file 12 Nov 10:55. 102 files under `src/` on disk, 24 under `tests/`. |
| `Project PBPK/` (parent) | **Archived older copy, not a git repository.** Left untouched. | Newest file 11 Nov 00:15. Lacks `systemic.py`, `tissue_exposure.py`, `measurement_design.py`, `surrogate.py`, `visualisation/`, the platform scripts and five test files (7 test files vs 12 at baseline). |
| `Project PBPK/references/` | Evidence base for Part B (8 files: PREDICT-UC, the October 2026 review, Brandse 2015, Berends 2019, a 2018 *Clin Pharmacokinet* paper, Portillo 2026, and two literature-search exports). | Outside the repository; read-only. |

The supervisor deck's statement that the subdirectory is newer is confirmed.

## Package `src/inflammappbpk` (Python 3.12, `pyproject.toml`, `uv.lock`)

Two unit conventions coexist and are bridged only through `units.py`.

| Module | Purpose | Units |
|---|---|---|
| `units.py` | pint registry and explicit boundary conversions | — |
| `paths.py` | repository and data roots | — |
| `provenance.py` *(new)* | run metadata written beside result files | — |
| `parameters.py` *(new)* | parameter-registry loader, evidence classes | — |
| `systemic.py` | two-compartment PK with infusion/SC events, saturable loss, one-way local tissue states; batched tissue solver | mg, L, day |
| `tissue_exposure.py` | synthetic tissue identifiability lab (exact matrix solution, equivalence family, design screen) | ug/mL-equivalent, day |
| `measurement_design.py` | candidate ensemble, measured-plasma driver, candidate filter, greedy assay ranking | mg, L, day |
| `surrogate.py` | polynomial surrogate of the coupled vedolizumab simulator, fingerprint checks | log2 multipliers |
| `research_platform.py` | validated `Scenario` configuration and whole-body scenario service | mg in, nmol/h inside |
| `simulation/engine.py` | piecewise BDF integration with bolus events | nmol, h |
| `simulation/whole_body.py` | 10-organ antibody PBPK (two-pore transport, FcRn, target binding) | nmol, L, h |
| `compartments/` | linear one/two-compartment and minimal PBPK reference models | nmol, L, h |
| `fcrn/`, `tmdd/`, `transport/`, `immunogenicity/`, `physiology/` | mechanism components of the whole-body model | nmol, L, h |
| `inference/` | weighted fits, profile likelihood, rank diagnostics, reduced SC model, NumPyro terminal model, whole-body sensitivities | mixed, stated per function |
| `validation/` | data schema and leakage gates, metrics, tissue assay operator, dashboard readiness | nmol/L, nmol/g |
| `molecules/catalogue.py` | nine-biologic terminal-phase catalogue | day |
| `visualisation/` | dashboard rendering (9 Python modules, 1 JS scene) | — |
| `inflammation/`, `population/` | empty namespace packages (docstring only) | — |

Entry points: `python -m inflammappbpk baseline|whole` (no console scripts are
declared). Task runner: `python tasks.py <task>`; the `Makefile` delegates to it.

## Scripts (`scripts/`, 38 files)

| Group | Files |
|---|---|
| Historical whole-body milestone | `fetch_public_data.py`, `extract_osp_7e3.py`, `run_chunk3.py` → `chunk3_{curate,calibrate,bayesian,sensitivity,whole_profile,experiments,report}.py`, `run_reference_simulations.py`, `generate_figures.py`, `build_report.py` |
| Systemic-to-tissue platform | `reproduce_systemic_platform.py` → `curate_vedolizumab_supplement.py`, `digitise_vedolizumab.py`, `evaluate_systemic_platform.py`, `train_platform_surrogate.py`, `audit_systemic_platform.py` |
| Tissue lab and discovery | `tissue_identifiability.py`, `research_discovery.py` |
| Source acquisition (network) | `acquire_sources.py`, `acquire_biologic_sources.py`, `acquire_tissue_supplements.py`, `acquire_tissue_identifiability_source.py` |
| QA | `check_environment.py`, `check_clean_install.py`, `audit_dashboard.py`, `browser_smoke.py`, `browser_{audit,platform,playback,tissue_lab}.cjs` |
| Shell helpers | `install.sh`, `environment.sh`, `run_python.sh`, `run_dashboard.sh`, `run_dashboard.ps1` |

## Configuration (`configs/`, 8 JSON files)

`platform_acceptance.json` (data split, fit bounds, external screen, surrogate
seeds and limits — treated as the pre-specified plan and not edited in this
audit), `vedolizumab_digitisation.json`, `sources.json`,
`public_benchmark_manifest.json`, `dashboard_control_provenance.json`,
`chunk2_exploratory.json`, `chunk3_analysis.json`, `chunk3_source_manifest.json`.

## Data

| Path | Content | Tracked |
|---|---|---|
| `data/benchmarks/` | six aggregate CSVs: vedolizumab Japanese aggregates (22 rows) and digitised profiles (25 points), human summary endpoints, tissue literature summaries, biologic PK parameters | yes |
| `data/metadata/` | `parameter_registry.csv` (198 rows after this audit, 159 before), `systemic_models.json`, dataset registry, source manifests, verified references, retrieval log | yes |
| `data/templates/` | synthetic CSV templates for dashboard uploads | yes |
| `data/raw/` | 18 downloaded source files, about 23 MB (labels, OSP snapshot, supplements, digitisation images) | no (git-ignored) |
| `data/processed/`, `data/external_validation/` | generated / empty | no |

No patient-level data are present anywhere.

## Results (`results/`, git-ignored, about 220 files)

`baseline`, `whole`, `chunk2`, `calibration`, `bayesian`, `sensitivity`,
`identifiability`, `experiments`, `validation`, `figures` (46 files), `report`,
`discovery`, `tissue_identifiability`, `platform` (19 files + 3 metadata
sidecars), `quality`. The 12 November `results/platform/` is preserved under
`archive/results_platform_2026-11-12/`.

## Dashboard (`dashboard/app.py`, Streamlit)

**20 pages** (`PAGES`): ADME journey; Systemic-to-tissue platform; Data sources
and priorities; Project overview; Whole-body physiology; Biologic selection;
Plasma pharmacokinetics; Tissue distribution; Intestinal inflammation model; FcRn
recycling; Target-mediated disposition; Dose and schedule simulator; Population
variability; Parameter sensitivity; Bayesian uncertainty; Model comparison;
Experimental validation; Literature and parameter provenance; Data and system
status; User guide. Each is exercised in two chart modes (40 page/mode checks).

## Tests (`tests/`, 18 files)

| | Files | Tests |
|---|---|---|
| Baseline (commit `ddfafc1`) | 12 | 144 |
| After Part A | 18 | 194 |

New files: `test_units.py` (9), `test_numerics.py` (19), `test_split_leakage.py`
(3), `test_parameter_registry.py` (4), `test_provenance.py` (3),
`test_performance_regression.py` (12). No existing test was removed or weakened.
Line-and-branch coverage of the package is 83%.

## Documentation

`README.md`, `PROJECT_STATUS.md`, `DECISION_LOG.md`; `docs/` (26 files: model
mathematics, mechanisms, installation, dashboard guide, dated audits);
`docs/audit/` (this audit); `research/` (16 files: protocol, milestone, manuscript
draft, reviews, literature registries); `presentations/supervisor_2026-11-15/`
(one tracked deck; build scratch is ignored).
