# Performance — 16 November 2026

Machine: AMD Ryzen 9 8940HX, Windows 11, Python 3.12.15, NumPy 2.5.4, SciPy 1.18.1.
Timings are medians of 3–5 repeats in one process (single-threaded), "before" at
commit `b19ece0` and "after" at `ae72514`. They are indicative; only ratios of
about 1.3 or more are meaningful on this machine.

## Where the time went

Profiling (`cProfile`) of the slowest paths showed three causes:

1. **Tissue ensemble** (dashboard measurement design, five-step audit): 26
   candidates were solved as 26 separate ODE systems, each re-integrating the same
   systemic PK.
2. **Whole-body right-hand side** (dashboard scenarios, sensitivity analysis):
   every call rebuilt and re-validated a default `Target` for each organ (about
   20,000 dataclass constructions per scenario), re-validated pore-flux arguments
   and recomputed fixed flow sums.
3. **Endpoint-only systemic runs** (surrogate training labels, fits): the
   continuous interpolant was built on every step although only segment-end
   values were used; the right-hand side allocated twice per call.

## Changes and timings

| Path | Before (s) | After (s) | Speed-up | Result equivalence |
|---|---|---|---|---|
| Tissue ensemble, 26 candidates × 673 times | 0.680 | 0.083 | 8.2× | 1e-8 relative at final time; 1e-5 at interior samples (interpolant-limited, issues A2-09) |
| Whole-body scenario, default (1 dose, 28 d) | 0.217 | 0.102 | 2.1× | right-hand side bit-identical |
| Whole-body scenario, 8 doses, 112 d | 1.284 | 0.688 | 1.9× | right-hand side bit-identical |
| Surrogate labels, 32 simulator endpoints | 0.804 | 0.528 | 1.5× | bit-identical |
| Surrogate training script, end to end | 41.4 | 31.4 | 1.3× | every output file identical |
| `simulate_pk`, vedolizumab, 673 times + tissue | 0.0240 | 0.0222 | 1.1× | 1e-12 relative |
| Tissue design screen | 0.043 | 0.038 | — | untouched |
| Assay ranking, 26 candidates | 0.042 | 0.038 | — | untouched |
| Full test suite | 37.4 (144 tests) | 32.1 (194 tests) | — | — |

What was done:

- `systemic.simulate_pk_batch` stacks all candidates' local tissue states onto one
  shared systemic solve (tissue is one-way coupled, so this is exact up to step
  selection). `measurement_design.ensemble` uses it by default; `batched=False`
  keeps the original per-candidate path.
- `WholeBody` precomputes flow sums in the original summation order, shares one
  inert `Target`, and calls `pore_flux_unchecked` for organs already validated at
  construction. Arithmetic is unchanged.
- `simulate_pk` builds the interpolant only for segments that contain a requested
  sample, and allocates its derivative once per call.

## Regression tests (`tests/test_performance_regression.py`)

The pre-optimisation algorithms are kept in the test file as references.

| Optimised path | Reference | Tolerance |
|---|---|---|
| `WholeBody.rhs` (both transport models, targets, ADA) | original right-hand side, 25 random states | exact equality |
| `simulate_pk`, four models, dense and endpoint-only grids | original integrator | 1e-12 relative |
| `ensemble` batched vs per-candidate, vedolizumab | per-candidate solves | 1e-8 relative at the final time, 1e-5 at interior samples |
| `simulate_pk_batch`, mixed IV/SC schedules | `simulate_pk` | 1e-5 relative |

## Not done, and why

- **Parallel virtual-trial loops (`joblib`)**: the remaining loops here are short
  (training labels: 31 s), process start-up on Windows is slow, and the machine has
  blue-screened under load (issues ENV-03). Parallelism is reserved for the ASUC
  virtual populations in Part B, with a capped worker count.
- **`numba`/JAX right-hand sides**: after the changes above the solver's own
  Python overhead dominates; compiling the right-hand side would give little and
  would add a compilation dependency to every result.
- **Analytical solutions for the linear systemic models**: available (three of the
  four models are linear), but they would change recorded outputs at solver
  tolerance. The ASUC module (Part B) is planned to use closed-form
  two-compartment solutions from the start, where no recorded result is at stake.
- **The audit script** stays on the per-candidate path so that the recorded
  measurement-design numbers are reproduced exactly (issues A2-09, open question 1).
- **Dashboard caching** already exists (`st.cache_data` on scenarios, platform
  simulations and ensembles) and was left as is.
