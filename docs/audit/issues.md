# Audit issues — 16 November 2026

Independent correctness and engineering review of the code as found at commit
`ddfafc1`. Severity: **High** = can produce a wrong reported result; **Medium** =
can hide an error or break reproduction; **Low** = quality or documentation;
**Info** = recorded, no change made.

**No previously reported number changed.** After every fix the regenerated
`results/platform/` matched the archived 12 November files exactly in every shared
numeric field (`archive/results_platform_2026-11-12/`). No High-severity issue was
found.

## Correctness (A2)

| ID | Sev. | Issue | Fix | Test | Number changed |
|---|---|---|---|---|---|
| A2-01 | Medium | `systemic.simulate_pk` clipped negative central, peripheral and depot amounts to zero inside the right-hand side, hiding solver failures. | Clipping removed. Any state below −1e-6 raises `RuntimeError`. | `test_numerics.py::test_negative_state_raises_instead_of_clipping` | No |
| A2-02 | Medium | `simulation.engine.simulate` returned negative states without complaint; only `run_scenario` checked. | Raises if a state is below −1e-6 × max(1, largest state). | `test_bolus_engine_rejects_negative_states` | No |
| A2-03 | Low | Systemic mass-balance error was reported as a column but never enforced, and linear and saturable elimination were lumped. | Balance violations beyond 1e-6 relative raise. New columns `eliminated_linear_mg` (CL × plasma AUC) and `eliminated_saturable_mg`; SC loss was already separate. | `test_per_pathway_mass_balance` (4 models), `test_mass_balance_violation_raises` | No |
| A2-04 | Medium | The surrogate fingerprint hashed the bytes of `systemic.py` and `tissue_exposure.py`. Any comment, type hint or CRLF/LF difference made the trained surrogate "stale" and broke the dashboard page and two tests. | Behavioural fingerprint: registry content plus simulator endpoints at three probe points. | `test_provenance.py::test_simulator_fingerprint_is_stable_and_behavioural` | No |
| A2-05 | Medium | The parameter registry omitted every parameter of the systemic platform (four models), the frozen vedolizumab fit, the tissue-lab defaults and the design-noise assumptions; no row carried an evidence class. | 39 rows added; `evidence_class` column (measured / literature estimate / fitted here / assumed / hypothesis); `inflammappbpk.parameters.load_registry` validates it. | `test_parameter_registry.py` (4) | No |
| A2-06 | Low | Seeds were in the config but not written with results; platform results carried no git hash or package versions. | `provenance.write_metadata` writes `<file>.meta.json` (git commit, dirty flag, config hash, seed, versions, UTC time, synthetic flag); surrogate audit records its seeds. | `test_provenance.py` | No |
| A2-07 | Low | The surrogate validation-selection gate (p95 ≤ 0.04, max ≤ 0.12) was an unexplained literal in `train_platform_surrogate.py`, absent from the acceptance plan. | Named, commented constants, recorded in `surrogate_audit.json`. The plan file was deliberately not edited after the fact. | covered by regeneration check | No |
| A2-08 | Low | The development/external split matched `configs/platform_acceptance.json` but nothing tested it. | `development_split()` isolates the rows the fit may see. Confirmed: development = Kobayashi 150 mg (6 aggregates + 8 profile points); within-study check = Kobayashi 300 mg; external = NCT02039505 and NCT02038920 (5 + 5). | `test_split_leakage.py` (3) | No |
| A2-09 | Low | Values at interior sample times come from the DOP853 continuous interpolant, which is accurate to about 3e-6 relative here, not to the 1e-10 solver tolerance. Step-end values (segment ends, final time, integrated AUCs at the final time) are accurate to tolerance. The recorded "equivalence-family biopsy difference 1.96e-07" is this interpolation noise, not model behaviour (theory: exactly zero). | **Not changed**: stopping the solver at every sample would move recorded trajectories in the 6th–7th digit. Documented in code and tests. See open question 1. | `test_tolerance_convergence_and_stiff_solver_agreement`, `test_performance_regression.py` | No |
| A2-10 | Low | Sampling at a dose time means different things in the two engines and was only half documented: the systemic model returns the pre-dose trough at an infusion start (post-injection depot for SC); the bolus engine returns the post-dose state. | Documented in both docstrings; behaviour unchanged. | `test_sample_at_dose_time_is_unambiguous`, `test_bolus_engine_sample_at_dose_time_is_post_dose` | No |
| A2-11 | Low | `simulate_pk` silently ignores doses that start after the last sample (the bolus engine raises). `default_schedule` relies on this. | Documented and tested; an infusion still running at the last sample is delivered pro rata. | `test_dose_inserted_mid_sampling_window_and_after_horizon`, `test_infusion_running_at_last_sample_is_partially_delivered` | No |
| A2-12 | Low | `units.py` held only a pint registry; conversions were written inline (×24, ×1000). No conversion error was found in the existing code. | Explicit conversions for L/h↔L/day, 1/h→1/day, mg↔ug, pg/mL↔ng/mL, nM↔ug/mL and mg↔nmol (explicit molecular mass), mg/kg dosing. | `test_units.py` (9, hand-computed expectations) | No |
| A2-13 | Low | Measured-plasma interpolation: no extrapolation was already enforced, but boundary behaviour was undocumented. | Docstring states: times outside the sampled range raise; boundary samples use the measured value; linear interpolation between samples is an assumption. | `test_measured_plasma_boundaries_and_no_extrapolation` | No |
| A2-14 | Low | README said 19 dashboard pages, `architecture.md` 15, `dashboard_guide.md` 19. The code has 20. `PROJECT_STATUS.md` quotes 15 pages and 100 tests in its dated historical section. | Counts corrected; historical section labelled as historical. | `test_dashboard.py` asserts 20 | No |
| A2-15 | Info | Solver choice. Whole-body model: BDF, with Radau agreement and tolerance convergence already tested. Systemic model: explicit DOP853; justified because the fastest rate in any registered model or tissue candidate is below 5 per day. | Rationale documented; LSODA, BDF and Radau agreement and tolerance convergence now tested for all four models. | `test_tolerance_convergence_and_stiff_solver_agreement`, `test_registered_models_are_not_stiff_enough...` | No |
| A2-16 | Info | The whole-body model accumulates all elimination (lysosomal degradation, target-complex loss, linear and ADA clearance, SC loss) in one state. Total balance is tested; per-pathway totals are not available. | Not changed: adding states alters the BDF step sequence of recorded whole-body outputs. See open question 2. | existing balance tests | No |
| A2-17 | Info | `evaluate_systemic_platform.py` floors predictions at 1e-12 inside the fit residual. Predictions are strictly positive, so the floor never acts. | Left as is; recorded. | — | No |
| A2-18 | Info | Two different "equivalence family" figures exist: 3.44-fold (coupled platform, 15 members) and 3.25-fold (stand-alone tissue lab, 41 members, prescribed plasma decay). Both reproduce. | Documents should name which one they quote. | — | No |
| A2-19 | Info | The 10/10 external screen is ten trough endpoints from two studies that share one simulated typical curve each; the endpoints are not independent, and five UC ratios lie between 0.65 and 0.75. It is an exploratory aggregate screen, not a validation. | Wording to keep in any report. | — | No |
| A2-20 | Info | Registered literature parameter values (Rosario 2015, Vande Casteele 2019, EMA 2019, Thakre 2024) were checked for internal consistency with the registry and locators, **not** re-read against the original papers, which are not in `references/`. | Open item. | `test_systemic_model_parameters_match_registry` | No |

## Engineering (A3)

| ID | Sev. | Issue | Fix |
|---|---|---|---|
| A3-01 | Medium | The `Makefile` and shell helpers assumed `.venv/bin` and Bash; `make` is absent on the Windows development machine, so no target could run there. | `tasks.py` (standard library) implements every target; the Makefile delegates to it; shell helpers detect `.venv/Scripts`. Added `test`, `lint`, `asuc`. |
| A3-02 | Low | mypy ran in a permissive mode. | Strict flags for `units`, `paths`, `provenance`, `parameters`, `systemic`, `tissue_exposure`, `measurement_design`, `surrogate`, `simulation.engine` and the future `asuc` package. The historical whole-body, inference and visualisation modules (150 strict errors) stay on the base settings. |
| A3-03 | Low | `ruff format` was configured in pre-commit but eight files were unformatted. | Formatted (whitespace only). |
| A3-04 | Low | Public functions in the numerical core lacked type hints and unit statements. | Annotated; docstrings state units of arguments and returns. Legacy modules are not yet done. |
| A3-05 | Low | No coverage reporting. | `tasks.py test` runs pytest with branch coverage (83%); `pre-commit` gains a mypy hook. |
| A3-06 | Info | Structured configuration already uses frozen dataclasses with validation (`PKParameters`, `Dose`, `TissueParameters`, `Scenario`). | No change. |

## Environment findings (not code defects)

| ID | Finding |
|---|---|
| ENV-01 | `scripts/check_environment.py` fails its `data_tools` check: Windows Smart App Control (state: On) blocks pyarrow's `_parquet` DLL ("An Application Control policy has blocked this file"). No project code reads or writes Parquet; only this self-check does. |
| ENV-02 | `.pytest_cache` and five `results/quality/pytest-*` temporary directories are not writable or listable by the current user (left by an earlier elevated or sandboxed run). Tests pass; pytest prints a cache warning. |
| ENV-03 | Five Windows bugchecks 0x133 (DPC_WATCHDOG_VIOLATION) on 11 and 16 November, three of them during or just after `uv sync`. Cause unconfirmed. Work in this audit was committed in small steps for that reason. |
| ENV-04 | A clean environment could not be built from `uv.lock` on this machine: `uv sync` fails with `Access is denied` when renaming downloaded wheels inside its cache (consistent with ENV-01), and the machine has then blue-screened. The lockfile itself is consistent (`uv lock --check`) and the existing environment matches it. Details and ways to close the item are in `reproduction_report.md`. |

## Author decisions, 16 November 2026 (applied)

The author approved all open decisions after the Part A summary.

| Decision | Change | Effect on recorded numbers |
|---|---|---|
| A2-09 interior-sample accuracy | `systemic.py` caps the solver step at 0.25 day in segments whose samples are interpolated; the audit uses the batched ensemble | Sampled values now agree with a tight-tolerance solve to below 1e-9 relative (was about 1e-6). Fit: CL 0.162455539 → 0.162455542 L/day, Vc 3.00782120 → 3.00782131 L. Fold ranges, candidate counts, selected assays, surrogate errors and the 10/10 screen are unchanged at reported precision. Equivalence-family biopsy difference 1.96e-07 → 9.9e-14 ug/mL |
| A2-16 whole-body elimination | six cumulative per-pathway states (`eliminated.fcrn_degradation`, `.soluble_target_complex`, `.membrane_target_complex`, `.linear_clearance`, `.ada_clearance`, `.sc_loss`); their sum equals `eliminated` | Whole-body concentrations move by at most 1.2e-8 relative; finite-difference elasticities by up to 1.8e-4 and Sobol indices by up to 1.4e-5 relative (derived quantities amplify solver-level differences) |
| A2-07 validation gate | recorded in `configs/platform_acceptance.json` and read from there | none (plan hash in the frozen fit changes) |
| A2-20 literature values | not possible: the four source papers are not in `references/` | — |
| Clean install | accepted as open; not retried on this machine | — |

Two further portability defects were found while regenerating: the dashboard drug
inventory matched state names by suffix and would have double-counted the new
pathway states (pathway names chosen to avoid this; covered by
`test_visual_inventories_conserve_every_administered_dose`), and
`scripts/extract_osp_7e3.py` wrote OS-dependent path separators into tracked
metadata (now POSIX). `evaluate_systemic_platform.py` now refreshes the two
"fitted here" registry rows so the registry cannot drift from the frozen fit.

Pre-change results are kept in `archive/results_2026-11-16_pre_decisions/`.

## Open questions for the author (as put on 16 November; see decisions above)

1. **Interior-sample accuracy (A2-09).** Tighten the systemic solver so sampled
   values are accurate to tolerance (moves recorded trajectories in the 6th–7th
   digit; the 1.96e-07 biopsy difference would become about 1e-12), or leave it?
   The batched ensemble already gives 9.7e-13; the audit script was kept on the
   original path so nothing moved.
2. **Per-pathway elimination in the whole-body model (A2-16).** Add separate
   cumulative states (changes recorded whole-body outputs at solver-tolerance
   level), or leave the lumped total?
3. **Validation gate (A2-07).** Add the 0.04 / 0.12 selection gate to
   `configs/platform_acceptance.json`? That changes the plan hash stored in the
   frozen fit, so it was not done unasked.
4. **Literature values (A2-20).** Supply the four source papers if the registered
   systemic parameters should be re-checked against their tables.
