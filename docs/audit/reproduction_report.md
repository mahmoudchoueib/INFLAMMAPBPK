# Reproduction report — 16 November 2026 (Part A1, in progress)

Branch `audit-and-asuc`, baseline commit `ddfafc1` (snapshot of the working tree as found).
Nothing here is validation against patient or tissue data; all tissue results are synthetic.

## Authoritative checkout

`INFLAMMAPBPK/` (git repository, remote `origin`, newest file 12 Nov 10:53) is authoritative.
The parent folder `Project PBPK/` holds an older copy (newest file 11 Nov 00:12) that lacks
`systemic.py`, `tissue_exposure.py`, `measurement_design.py`, `surrogate.py`, the platform
scripts and five test files. It is treated as archived and was not modified or deleted.

## Environment

- Python 3.12.15, uv 0.13.3. `uv sync --frozen --all-extras --dry-run` against the existing
  `.venv`: every locked package matches; extras present but not in the lock are
  `playwright 1.65.0`, `greenlet 3.5.6`, `pip 25.0.1`. `uv pip check`: compatible.
- **A fresh clean-environment build was NOT completed.** Two attempts were made; the first
  failed on a file-rename "Access is denied" inside the project-local uv cache, and the
  machine blue-screened during the second (see "Machine instability"). Clean install is
  therefore an open exit-gate item.
- `make` is not installed on this Windows machine, and `scripts/run_python.sh`,
  `scripts/install.sh` and `scripts/environment.sh` hard-code `.venv/bin/` (POSIX layout),
  so no `make` target can run here as written. To be fixed in A3.

## Tests and static checks (existing environment)

| Claim | Result |
|---|---|
| 144 tests passing (12 Nov) | Confirmed: 144 passed, 0 failed, 0 skipped, 38.5 s |
| 12 platform tests (15 Nov) | Confirmed: `tests/test_systemic_platform.py` collects 12 |
| 20 dashboard pages | Confirmed in code: `test_dashboard.py` asserts `len(pages) == 20` |
| ruff | Passes on src, tests, scripts, dashboard |
| mypy | Passes, 48 source files (non-strict, `ignore_missing_imports`) |

Stale documentation found: README says "19-page Streamlit workspace"; `PROJECT_STATUS.md`
says "all 15 requested pages", "100 passed" and "mypy passed for 34 source files" in its
historical section. To be corrected in A2.

## Headline results

Re-run in an isolated `git archive` export of `ddfafc1` (own source on `PYTHONPATH`, raw
inputs copied read-only, existing interpreter), so no recorded result was overwritten.
Every compared number matched the recorded value exactly (relative difference 0).

| Result | Recorded | Re-run |
|---|---|---|
| Vedolizumab external screen | 10/10 within 0.5–2-fold | 10/10; ratios 0.649–1.239 |
| Fitted CL, Vc | 0.16246 L/day, 3.0078 L | identical |
| Equivalence family (coupled platform) | 3.44-fold free AUC, biopsy diff 1.96e-07 | identical |
| Measurement design | 3.45→1.60-fold, 20→6 candidates, free assay days 28 and 56 | identical |
| Surrogate (degree 2) | p95 2.22%, max 9.49%, corners 12.44% | identical |
| Five-step audit | all pass | all pass |

Points to note (no number changed):

1. Two different "equivalence family" figures exist. The 3.44-fold figure comes from the
   coupled vedolizumab platform audit (15 members). The stand-alone tissue lab
   (`results/tissue_identifiability/finding.json`, 41 members, prescribed plasma decay)
   gives 3.25-fold. Both reproduce; documents should say which one they quote.
2. The 10/10 screen is 10 trough endpoints from 2 studies sharing one simulated curve, so
   the endpoints are not independent. Five of the ten UC ratios sit at 0.65–0.75.
3. Surrogate batch speed-up is timing-dependent (recorded 17,578×, re-run 15,189×); only
   the ≥2× gate is meaningful.

## Not yet re-run

`make reproduce` stages `data`, `baseline`, `whole`, `analysis`, `figures`, `report`
(the historical whole-body milestone), every CLI entry point, and the browser audits.

## Machine instability

Windows logged four bugchecks `0x133` (DPC_WATCHDOG_VIOLATION, parameter 1 = 1): 11 Nov
00:53 and 16 Nov 11:39, 11:55, 12:05. The 11 Nov crash followed the first environment
build by minutes and the 12:05 crash occurred during `uv sync`. Disk reports healthy,
467 GB free, 23 GB RAM. `git fsck` is clean after the crashes. Cause not confirmed: the
minidumps need administrator rights to read.
