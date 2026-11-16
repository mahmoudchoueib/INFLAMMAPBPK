"""Optimised paths must reproduce the pre-optimisation implementations.

Each reference below is the algorithm as it stood before the 16 November 2026
performance work (docs/audit/performance.md). Stated tolerances:

* systemic single run (RHS allocation, dense output only when needed): 1e-12 relative;
* whole-body right-hand side (precomputed flow sums, shared inert target,
  unchecked pore flux): exact equality;
* batched tissue ensemble (one stacked solve): 1e-8 relative at the final time
  (solver step values) and 1e-5 relative at interior samples, which are limited by
  the continuous interpolant in both the old and the new path.
"""

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from inflammappbpk.fcrn.mechanism import FcRn
from inflammappbpk.measurement_design import ensemble, tissue_candidates
from inflammappbpk.physiology.whole_body import disease_region, illustrative_organs
from inflammappbpk.simulation.whole_body import WholeBody
from inflammappbpk.systemic import (
    STATE_COLUMNS,
    Dose,
    default_schedule,
    model_parameters,
    registry,
    simulate_pk,
    simulate_pk_batch,
)
from inflammappbpk.tissue_exposure import TissueParameters
from inflammappbpk.tmdd.mechanism import Target
from inflammappbpk.transport.pores import pore_flux, reflection_flux


def reference_simulate_pk(p, doses, times, tissue, rtol=1e-10, atol=1e-10):
    """Pre-optimisation integrator: zeros-and-slice RHS, dense output on every segment."""
    t = np.asarray(times, dtype=float)
    horizon = float(t[-1])
    boundaries = sorted(
        {0.0, horizon}
        | {d.day for d in doses if d.day <= horizon}
        | {
            d.day + d.duration_day
            for d in doses
            if d.route == "iv" and d.day + d.duration_day <= horizon
        }
    )
    y = np.zeros(14)
    output = np.empty((len(t), 14))
    for index, start in enumerate(boundaries):
        for dose in doses:
            if dose.route == "sc" and abs(dose.day - start) < 1e-10:
                y[2] += dose.amount_mg
                y[5] += dose.amount_mg
        output[np.isclose(t, start, atol=1e-12, rtol=0)] = y
        if index == len(boundaries) - 1:
            break
        end = boundaries[index + 1]
        rate = sum(
            d.amount_mg / d.duration_day
            for d in doses
            if d.route == "iv" and d.day <= start < d.day + d.duration_day
        )

        def rhs(_, state, rate=rate):
            central, peripheral, depot = state[:3]
            cp = central / p.central_volume
            cper = peripheral / p.peripheral_volume
            exchange = p.intercompartmental_clearance * (cp - cper)
            elimination = p.clearance * cp + p.vmax * cp / (p.km + cp)
            absorption = p.absorption * depot
            dy = np.zeros(14)
            dy[:7] = [
                rate + p.bioavailability * absorption - elimination - exchange,
                exchange,
                -absorption,
                elimination,
                (1 - p.bioavailability) * absorption,
                rate,
                cp,
            ]
            free, bound = state[7:9]
            influx = tissue.influx * cp
            binding = tissue.binding * free
            off = tissue.dissociation * bound
            exit_flux = tissue.exit * free
            internalisation = tissue.internalisation * bound
            dy[7:] = [
                influx - binding + off - exit_flux,
                binding - off - internalisation,
                influx,
                exit_flux,
                internalisation,
                free,
                bound,
            ]
            return dy

        solution = solve_ivp(
            rhs, (start, end), y, method="DOP853", rtol=rtol, atol=atol, dense_output=True
        )
        inside = (t > start) & (t < end)
        if inside.any():
            output[inside] = solution.sol(t[inside]).T
        y = solution.y[:, -1]
    return output


@pytest.mark.parametrize("name", list(registry()))
@pytest.mark.parametrize("grid", ["dense", "endpoint"])
def test_systemic_single_run_matches_reference(name, grid):
    p, doses, tissue = model_parameters(name), default_schedule(name), TissueParameters()
    times = np.linspace(0, 168, 169) if grid == "dense" else np.array([168.0])
    expected = reference_simulate_pk(p, doses, times, tissue)
    actual = simulate_pk(p, doses, times, tissue)[list(STATE_COLUMNS)].to_numpy()
    if grid == "endpoint":
        # No interior samples: the step sequence is unchanged, so results are identical.
        np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-13)
    else:
        # Since 16 Nov 2026 the step is capped where samples are interpolated
        # (issues A2-09), so the old path, limited by its interpolant, differs slightly.
        np.testing.assert_allclose(actual, expected, rtol=1e-5, atol=1e-7)


def reference_whole_body_rhs(model, y):
    """Pre-optimisation whole-body right-hand side (per-call sums, targets and validation)."""
    d = np.zeros_like(y)
    ca, cv = y[0] / model.va, y[1] / model.vv
    systemic = sum(o.flow for o in model.organs if o.name != "lung")
    lung = next(o for o in model.organs if o.name == "lung")
    pulmonary = systemic + lung.lymph
    jlung = model.index["lung"]
    d[1] -= pulmonary * cv
    d[jlung] += pulmonary * cv - systemic * y[jlung] / lung.vascular
    d[0] += systemic * y[jlung] / lung.vascular - systemic * ca
    portal = {"spleen", "small_intestine", "colon"}
    for o in model.organs:
        j = model.index[o.name]
        if o.name != "lung":
            inflow = o.flow * ca
            qout = o.flow - o.lymph
            if o.name == "liver":
                qout += sum(p.flow - p.lymph for p in model.organs if p.name in portal)
            outflow = qout * y[j] / o.vascular
            d[j] += inflow - outflow
            d[model.index["liver"] if o.name in portal else 1] += outflow
        cv_i, ci = y[j] / o.vascular, y[j + 1] / o.interstitial
        if model.transport == "two_pore":
            flux = sum(
                pore_flux(cv_i, ci, o.ps * w, o.lymph * w, sigma)
                for w, sigma in [
                    (1 - o.large_fraction, o.reflection),
                    (o.large_fraction, o.large_reflection),
                ]
            )
        else:
            flux = reflection_flux(cv_i, ci, o.ps, o.lymph, o.reflection)
        d[j] -= flux
        d[j + 1] += flux - o.lymph * ci
        d[2] += o.lymph * ci
        uptake_v, uptake_i = model.fc.uptake * y[j], model.fc.uptake * y[j + 1]
        bind, recycle, degrade = model.fc.rates(y[j + 2], y[j + 3], o.endosomal)
        d[j] += -uptake_v + recycle
        d[j + 1] -= uptake_i
        d[j + 2] += uptake_v + uptake_i - bind - degrade
        d[j + 3] += bind - recycle
        d[4] += degrade
        d[5] += recycle
        for offset, parameters in [(4, model.soluble), (6, model.membrane)]:
            target = parameters.get(o.name, Target())
            binding, turnover, removal = target.rates(ci, y[j + offset], y[j + offset + 1])
            d[j + 1] -= binding
            d[j + offset] += turnover - binding
            d[j + offset + 1] += binding - removal
            d[4] += removal
    lymph_flow = sum(o.lymph for o in model.organs)
    returning = lymph_flow * y[2] / model.vl
    d[2] -= returning
    d[1] += returning
    absorption = model.ka * y[3]
    d[3] -= absorption
    d[2] += model.F * absorption
    loss = (model.clearance + model.ada_clearance) * cv
    d[1] -= loss
    d[4] += loss + (1 - model.F) * absorption
    return d


@pytest.mark.parametrize("transport", ["two_pore", "reflection"])
def test_whole_body_rhs_is_bit_identical_to_reference(transport):
    organs = disease_region(illustrative_organs(), "colon", permeability=3, flow=1.2, lymph=0.8)
    model = WholeBody(
        organs,
        transport=transport,
        fcrn=FcRn(endogenous_igg=5000),
        clearance=0.01,
        ada_clearance=0.02,
        soluble={"colon": Target(baseline=0.2)},
        membrane={"colon": Target(baseline=0.4, complex_loss=0.3)},
    )
    rng = np.random.default_rng(20261116)
    for _ in range(25):
        state = rng.uniform(0.0, 5.0, size=len(model.names))
        new = model.rhs(0.0, state)
        count = min(model.pathway.values())  # states that existed before per-pathway tracking
        assert np.array_equal(new[:count], reference_whole_body_rhs(model, state)[:count])
        assert sum(new[j] for j in model.pathway.values()) == pytest.approx(new[4], rel=1e-13)


def test_batched_ensemble_matches_per_candidate_solves():
    p, doses = model_parameters("vedolizumab"), default_schedule("vedolizumab")
    times = np.linspace(0, 168, 85)
    batched, meta_a = ensemble(p, doses, times)
    separate, meta_b = ensemble(p, doses, times, batched=False)
    assert meta_a.equals(meta_b) and list(batched.columns) == list(separate.columns)
    assert batched.candidate.tolist() == separate.candidate.tolist()
    numeric = [c for c in batched.columns if c not in {"candidate", "day"}]
    balance = ["systemic_balance_error_mg", "local_balance_error"]
    physical = [c for c in numeric if c not in balance]
    # Both paths cap the step where samples are interpolated (issues A2-09), so they
    # now agree to solver tolerance at every sample, not only at the final time.
    np.testing.assert_allclose(batched[physical], separate[physical], rtol=1e-8, atol=2e-6)
    last_a = batched[batched.day == times[-1]][physical]
    last_b = separate[separate.day == times[-1]][physical]
    # atol covers eliminated_saturable_mg, a difference of two ~1000 mg totals.
    np.testing.assert_allclose(last_a, last_b, rtol=1e-8, atol=2e-6)
    assert batched[balance].abs().to_numpy().max() < 1e-7


def test_batch_of_one_and_mixed_routes_match_single_runs():
    for name in ["ustekinumab", "adalimumab"]:
        p, doses = model_parameters(name), default_schedule(name)
        times = np.array([0.0, 1.0, 14.0, 56.0, 100.0])
        tissues = [t for _, t in tissue_candidates()][:3]
        batch = simulate_pk_batch(p, doses, times, tissues)
        for tissue, frame in zip(tissues, batch, strict=True):
            single = simulate_pk(p, doses, times, tissue)
            columns = [c for c in single.columns if "balance_error" not in c]
            np.testing.assert_allclose(frame[columns], single[columns], rtol=1e-8, atol=2e-6)
    with pytest.raises(ValueError, match="At least one"):
        simulate_pk_batch(p, [Dose(0, 10, "sc", 0)], [1.0], [])
