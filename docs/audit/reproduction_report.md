# Reproduction report — 16 November 2026 (Part A, final)

Branch `audit-and-asuc`. Baseline for reproduction: commit `ddfafc1` (snapshot of
the working tree as found). This version supersedes the interim report at commit
`750e431`. Nothing here is validation against patient or tissue data; all
tissue-level results are synthetic.

## Summary

| Item | Outcome |
|---|---|
| Authoritative checkout | `INFLAMMAPBPK/` confirmed; parent copy recorded as archived, untouched |
| Test count claims | 144 passing, 12 platform tests, 20 dashboard pages: **all confirmed** |
| CLI entry points and scripts | 13 of 14 run to completion; 1 environment self-check fails (Windows policy) |
| Headline results | **All reproduce exactly** (relative difference 0) |
| After the audit changes | 194 tests pass; every recorded platform number still identical |
| Clean install from lockfile | **Not achieved on this machine** (see below) — open exit-gate item |

## Authoritative checkout

`INFLAMMAPBPK/` is a git repository with remote `origin`; its newest pre-audit file
is dated 12 Nov. The parent folder `Project PBPK/` holds an older, non-git copy
(newest file 11 Nov) without the systemic platform, tissue lab, measurement
design, surrogate or five of the test files. It was not modified or deleted and is
recorded as archived in `DECISION_LOG.md`.

## Claims about tests and pages

| Claim | Result |
|---|---|
| 144 tests passing (12 Nov) | Confirmed at `ddfafc1`: 144 passed, 0 failed, 0 skipped (37 s) |
| 12 platform tests rerun (15 Nov) | Confirmed: `tests/test_systemic_platform.py` runs 12 tests (9 test functions, one of them parametrised over the 4 models) |
| 20 dashboard pages | Confirmed: `PAGES` in `dashboard/app.py` has 20 entries and `tests/test_dashboard.py` asserts 20, each in two chart modes |
| ruff, mypy | Passed at baseline (mypy non-strict, 48 files) |

Stale counts found in documents (README 19, `architecture.md` 15,
`dashboard_guide.md` 19) were corrected; see `issues.md` A2-14.

## CLI entry points and scripts

Run at the baseline commit in an isolated `git archive` export (own source on
`PYTHONPATH`, raw inputs copied, existing interpreter), so that no recorded
result was overwritten.

| Step | Exit | Time (s) |
|---|---|---|
| `python -m inflammappbpk baseline --route iv` | 0 | 2 |
| `python -m inflammappbpk baseline --route sc --hours 336` | 0 | 2 |
| `python -m inflammappbpk whole` | 0 | 2 |
| `scripts/check_environment.py` | **1** | 31 |
| `scripts/fetch_public_data.py` | 0 | 1 |
| `scripts/extract_osp_7e3.py` | 0 | 1 |
| `scripts/run_chunk3.py` (curate, calibrate, Bayesian, sensitivity, profile, experiments, report) | 0 | 123 |
| `scripts/run_reference_simulations.py` | 0 | 7 |
| `scripts/generate_figures.py` | 0 | 10 |
| `scripts/build_report.py` | 0 | 2 |
| `scripts/reproduce_systemic_platform.py` (curate, digitise, evaluate, train surrogate, audit, 12 tests) | 0 | 65 |
| `scripts/tissue_identifiability.py` | 0 | 2 |
| `scripts/research_discovery.py` | 0 | 25 |
| `scripts/audit_dashboard.py` | 0 | 14 |

`check_environment.py` fails one of its checks, `data_tools`: Windows Smart App
Control blocks pyarrow's Parquet DLL ("An Application Control policy has blocked
this file"). No project code uses Parquet; all its other checks pass.

Not run: the four `acquire_*.py` scripts (they re-download source documents that
are already present and hash-pinned), `check_clean_install.py` (see clean install
below) and the browser scripts (`browser_smoke.py`, `browser_*.cjs`), which need a
running server and Chromium.

## Numerical reproduction

All regenerated JSON and CSV result files that have a recorded counterpart (about 80) were
compared field by field (timings, timestamps and hashes excluded). **Every numeric
field matched exactly** — including the seeded Bayesian and Sobol outputs — across
`baseline`, `whole`, `chunk2`, `calibration`, `bayesian`, `sensitivity`,
`identifiability`, `experiments`, `validation`, `discovery`,
`tissue_identifiability` and `platform`. The only differences were 18 text fields
in `report/research_report.json` (file-presence flags and paths that differ in an
export).

### Headline results

| Result | Stated | Recorded value | Re-run |
|---|---|---|---|
| Vedolizumab external screen | 10/10 within 0.5–2-fold | 10/10; ratios 0.649–1.239 | identical |
| Development fit | — | CL 0.16246 L/day, Vc 3.0078 L | identical |
| Tissue equivalence family | 3.44-fold free AUC, near-identical biopsy | 3.4373-fold; max biopsy difference 1.96e-07 ug/mL | identical |
| Measurement design | 3.45→1.60-fold, 20→6 candidates, free assays days 28 and 56 | 3.4492→1.6007; 20→6; free at day 28 and day 56 | identical |
| Surrogate | p95 2.22%, max 9.49%, corners 12.44% | degree 2; 0.0222, 0.0949, 0.1244 | identical |
| Five-step audit | all pass | all pass | all pass |

Points to carry into any write-up (no number changed):

1. Two "equivalence family" figures exist: 3.44-fold from the coupled platform
   (15 members) and 3.25-fold from the stand-alone tissue lab (41 members,
   prescribed plasma decay). Both reproduce; say which is quoted.
2. The 10/10 screen is ten trough endpoints from two studies sharing one simulated
   typical curve each, so the endpoints are not independent; five UC ratios lie
   between 0.65 and 0.75. It is an exploratory aggregate screen.
3. The 1.96e-07 biopsy difference is interpolation noise of the solver's
   continuous output, not model behaviour (`issues.md` A2-09).
4. The surrogate's batch speed-up is timing-dependent (recorded 17,578×); only the
   pre-specified ≥2× gate is meaningful.

### After the audit changes

`results/platform/` was archived to `archive/results_platform_2026-11-12/` and
regenerated after each set of changes (hardening, optimisation, final state).
Each time every shared numeric field matched the archive exactly. New content is additive only: per-pathway elimination columns,
recorded seeds and `*.meta.json` run metadata.

## Clean install — not achieved on this machine

`uv.lock` is consistent with `pyproject.toml` (`uv lock --check`: 214 packages
resolved, no change). The existing environment matches the lock (`uv sync --frozen
--all-extras --dry-run` would only remove three unlocked extras — playwright,
greenlet, pip — and reinstall the project itself; `uv pip check`: compatible).

A fresh environment could not be built. Four attempts in total (two in the
earlier session, two here) from a clean source export with `uv sync --frozen
--all-extras`:

| Attempt | Outcome |
|---|---|
| 1 (earlier session) | `Access is denied` renaming a file inside the uv cache |
| 2 (earlier session, 12:05) | machine blue-screened during the sync |
| 3 (offline) | stopped at once: about 27 locked wheels, including `jaxlib`, are absent from the local cache |
| 4 (network allowed, 2 concurrent installs) | `Failed to download scipy==1.18.1 … failed to rename file … Access is denied (os error 5)`; the machine blue-screened shortly afterwards (14:10) |

Likely cause of the rename failure: Windows **Smart App Control is On** and
real-time protection is enabled; the same policy blocks pyarrow's DLL. The cause
of the blue screens is not established (see below). No further attempts were made,
because each one risks crashing the machine.

To close this item, any one of:

- run `uv sync --frozen --all-extras` followed by `python tasks.py check` on a
  different machine, in WSL2, or in CI;
- on this machine, with Smart App Control off or the project cache excluded from
  real-time scanning (a decision for the machine's owner).

## Machine instability

Windows logged five bugchecks `0x133` (DPC_WATCHDOG_VIOLATION, parameter 1 = 1):
11 Nov 00:53 and 16 Nov 11:39, 11:55, 12:05 and 14:10. Three followed or
coincided with `uv sync`. Disk reports healthy; `git fsck` is clean after each.
The minidumps need administrator rights to read, so the faulting driver is not
identified. Work was committed in small steps throughout for this reason.
