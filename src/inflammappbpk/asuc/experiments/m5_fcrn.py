"""M5 (FcRn, albumin, IgG): E2 on M5, reduced calibration, albumin check, E3 on M5. Synthetic.

Pre-registered in the M5 addendum of docs/asuc/protocol.md, which was written
after the E1-E4 results for M0-M4 had been seen. The pre-registered E1-E4 runs
are not changed: this is a separate entry point. The calibration here is a
**reduced** run (2,000 draws; M3 and M4 used 12,000).
"""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from inflammappbpk.asuc.calibration import (
    _spearman_rows,
    abc_rejection,
    held_out_assessment,
    identifiability,
)
from inflammappbpk.asuc.experiments import e2_dose_dependence as e2
from inflammappbpk.asuc.experiments import e3_cutoff_portability as e3
from inflammappbpk.asuc.experiments.common import (
    INK,
    MUTED,
    SERIES,
    new_figure,
    output_dir,
    save_figure,
    write_json,
    write_summary,
    write_table,
)
from inflammappbpk.asuc.parameters import value
from inflammappbpk.asuc.vpop import (
    HYPERPARAMETERS,
    assign_salvage,
    sample_covariates,
    simulate_trial,
)
from inflammappbpk.paths import project_root

SEED_E2, SEED_ABC, SEED_ALBUMIN, SEED_E3 = 20261122, 11605, 20261124, 20261123
ABC_DRAWS = 2000
#: Pre-registered (protocol, M5 addendum).
PLAUSIBLE_KM_UM = (70.0, 280.0)
PLAUSIBLE_PMAX_MIN = 0.5
RHO_BAND = (-0.42, -0.10)
EXPONENT_BAND = (-2.31, -1.03)
PLE_PLAUSIBLE_MAX = 0.3  # L/day
PARAMETER_SETS, PATIENTS_PER_SET = 40, 250


def e2_on_m5(rng: np.random.Generator) -> tuple[pd.DataFrame, dict[str, Any]]:
    """E2 criteria (a)-(d) on 2,000 M5 parameter sets, typical patients."""
    frame = e2.evaluate("M5", rng)
    frame["true_clearance_ratio"] = frame.oracle_total_10 / frame.oracle_total_5
    low, high = PLAUSIBLE_KM_UM
    plausible = frame.fcrn_km.between(low, high) & (frame.fcrn_pmax >= PLAUSIBLE_PMAX_MIN)
    best = frame.loc[frame.clearance_ratio.idxmax()]
    summary = {
        "parameter_sets": int(len(frame)),
        "share_a_clearance_higher_at_10": float(frame.a_clearance.mean()),
        "share_b_faecal_supra_proportional": float(frame.b_faecal.mean()),
        "share_c_serum_ratio_not_lower": float(frame.c_serum_ratio.mean()),
        "share_d_plausible_levels": float(frame.d_plausible.mean()),
        "share_all_four": float(frame.all_four.mean()),
        "can_reproduce_all_four": bool(frame.all_four.any()),
        "clearance_ratio_p05_median_p95": [
            float(frame.clearance_ratio.quantile(q)) for q in (0.05, 0.5, 0.95)
        ],
        "largest_clearance_ratio": float(best.clearance_ratio),
        "largest_clearance_ratio_set": {
            name: float(best[name]) for name in ("fcrn_km", "fcrn_pmax", "alb_synth", "rt0")
        },
        "largest_true_clearance_ratio": float(frame.true_clearance_ratio.max()),
        "sets_with_plausible_fcrn": int(plausible.sum()),
        "largest_clearance_ratio_with_plausible_fcrn": float(
            frame.loc[plausible, "clearance_ratio"].max()
        ),
        "fcrn_saturation_with_plausible_capacity": "refuted"
        if not (plausible & frame.a_clearance).any()
        else "not refuted",
    }
    return frame, summary


def albumin_check(accepted: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """Per accepted set: rho(early estimate, albumin), albumin exponent of true clearance."""
    chosen = accepted.sort_values("distance").head(PARAMETER_SETS)
    sets = len(chosen)
    n = sets * PATIENTS_PER_SET
    hyper = {name: np.repeat(chosen[name].to_numpy(), PATIENTS_PER_SET) for name in HYPERPARAMETERS}
    covariates = sample_covariates(n, rng)
    salvage = assign_salvage(n, rng)
    dose = np.where(rng.uniform(size=n) < 91 / 135, 5.0, 10.0)  # trial allocation 91 : 44
    trial = simulate_trial("M5", hyper, covariates, dose, rng, salvage_mg_kg=salvage)
    shape = (sets, PATIENTS_PER_SET)
    early = trial.estimates()["early"].reshape(shape)
    true_cl = trial.truth.oracle_clearance(0.0, 7.0)["total"].reshape(shape)
    albumin = covariates.albumin.reshape(shape)
    ple = np.asarray(trial.parameters.cl_ple).reshape(shape)
    igg = np.asarray(trial.parameters.igg).reshape(shape) / 1000.0
    slopes = [np.polyfit(np.log(a), np.log(c), 1)[0] for a, c in zip(albumin, true_cl, strict=True)]
    return pd.DataFrame(
        {
            "set": np.arange(sets),
            "distance": chosen.distance.to_numpy(),
            "fcrn_km": chosen.fcrn_km.to_numpy(),
            "fcrn_pmax": chosen.fcrn_pmax.to_numpy(),
            "alb_synth": chosen.alb_synth.to_numpy(),
            "rho_early_estimate_albumin": _spearman_rows(early, albumin),
            "rho_true_clearance_albumin": _spearman_rows(true_cl, albumin),
            "albumin_exponent_true_clearance": slopes,
            "cl_ple_median": np.median(ple, axis=1),
            "cl_ple_p90": np.percentile(ple, 90, axis=1),
            "share_with_protein_loss": (ple > 0).mean(axis=1),
            "igg_median_umol_l": np.median(igg, axis=1),
            "early_estimate_median": np.nanmedian(early, axis=1),
        }
    )


def _verdict(table: pd.DataFrame) -> dict[str, Any]:
    rho = float(table.rho_early_estimate_albumin.median())
    slope = float(table.albumin_exponent_true_clearance.median())
    a1 = RHO_BAND[0] <= rho <= RHO_BAND[1]
    a2 = EXPONENT_BAND[0] <= slope <= EXPONENT_BAND[1]
    verdict = "reproduces" if a1 and a2 else "direction only" if rho < 0 and slope < 0 else "fails"
    return {
        "sets": int(len(table)),
        "median_rho_early_estimate_albumin": rho,
        "rho_p05_p95": [float(table.rho_early_estimate_albumin.quantile(q)) for q in (0.05, 0.95)],
        "median_albumin_exponent": slope,
        "exponent_p05_p95": [
            float(table.albumin_exponent_true_clearance.quantile(q)) for q in (0.05, 0.95)
        ],
        "A1_rho_in_band": a1,
        "A2_exponent_in_band": a2,
        "verdict": verdict,
    }


def _figure(e2_frame: pd.DataFrame, albumin: pd.DataFrame, out: Any) -> None:
    figure, axes = new_figure(11.0, 3.9, ncols=3)
    points = axes[0].scatter(
        e2_frame.fcrn_km,
        e2_frame.clearance_ratio,
        c=e2_frame.fcrn_pmax,
        cmap="Blues",
        vmin=0.3,
        vmax=1.0,
        s=6,
        linewidths=0,
    )
    figure.colorbar(points, ax=axes[0], label="FcRn p_max", shrink=0.8)
    axes[0].axhline(e2.CLEARANCE_RATIO_MIN, color=MUTED, lw=1, ls="--")
    axes[0].axhline(0.69 / 0.57, color=INK, lw=1, ls=":")
    axes[0].annotate(
        "published 1.21",
        (40, 0.69 / 0.57),
        xytext=(0, -11),
        textcoords="offset points",
        fontsize=7,
        color=INK,
    )
    axes[0].annotate(
        "criterion 1.10",
        (40, e2.CLEARANCE_RATIO_MIN),
        xytext=(0, -11),
        textcoords="offset points",
        fontsize=7,
        color=MUTED,
    )
    axes[0].axvline(value("ASUC_FCRN_KM"), color=MUTED, lw=1, ls=":")
    axes[0].set_xscale("log")
    axes[0].set_xticks([50, 100, 200, 500], ["50", "100", "200", "500"])
    axes[0].minorticks_off()
    axes[0].set_ylim(0.85, 1.25)
    axes[0].set_xlabel("FcRn Km (µM; Kim 2007: 140)")
    axes[0].set_ylabel("Estimated early clearance, 10 : 5 mg/kg")
    axes[0].set_title("E2 on M5, 2,000 sets", fontsize=9, color=MUTED, loc="left")
    panels = [
        ("rho_early_estimate_albumin", RHO_BAND, -0.27, "Spearman ρ, early estimate vs albumin"),
        ("albumin_exponent_true_clearance", EXPONENT_BAND, -1.54, "Albumin exponent of true CL"),
    ]
    for axis, color, (column, band, published, label) in zip(
        axes[1:], SERIES, panels, strict=False
    ):
        axis.axvspan(*band, color=SERIES[2], alpha=0.12, lw=0)
        axis.hist(albumin[column], bins=15, color=color, alpha=0.85)
        axis.axvline(published, color=INK, lw=1, ls="--")
        axis.annotate(
            f"published {published:g}",
            (published, 1.0),
            xycoords=("data", "axes fraction"),
            xytext=(3, -12),
            textcoords="offset points",
            fontsize=7,
            color=INK,
        )
        axis.set_xlabel(label)
        axis.set_ylabel("Accepted M5 sets")
        axis.set_title("shaded: pre-registered band", fontsize=8, color=MUTED, loc="left")
    save_figure(figure, out / "m5_fcrn", "M5: FcRn saturation, dose and albumin")


def run() -> dict[str, Any]:
    """Run the M5 experiments; write results/asuc/m5 (and calibration/accepted_M5.csv)."""
    out = output_dir("m5")
    config = {
        "e2_draws": e2.DRAWS,
        "abc_draws_reduced": ABC_DRAWS,
        "plausible_km_umol_l": PLAUSIBLE_KM_UM,
        "plausible_pmax_min": PLAUSIBLE_PMAX_MIN,
        "rho_band": RHO_BAND,
        "exponent_band": EXPONENT_BAND,
        "parameter_sets": PARAMETER_SETS,
        "patients_per_set": PATIENTS_PER_SET,
    }
    seeds = {"e2": SEED_E2, "abc": SEED_ABC, "albumin": SEED_ALBUMIN, "e3": SEED_E3}
    e2_frame, e2_summary = e2_on_m5(np.random.default_rng(SEED_E2))
    write_table(out / "e2_parameter_sets.csv", e2_frame, config=config, seed=SEED_E2)

    frame = abc_rejection("M5", ABC_DRAWS, SEED_ABC)
    accepted = frame[frame.accepted]
    write_table(out / "abc_M5_reduced.csv", frame, config=config, seed=SEED_ABC)
    calibration = project_root() / "results/asuc/calibration"
    calibration.mkdir(parents=True, exist_ok=True)
    write_table(calibration / "accepted_M5.csv", accepted, config=config, seed=SEED_ABC)
    held = held_out_assessment(frame)
    ident = identifiability(frame)
    write_table(out / "held_out_M5.csv", held, config=config, seed=SEED_ABC)
    write_table(out / "identifiability_M5.csv", ident, config=config, seed=SEED_ABC)

    albumin = albumin_check(accepted, np.random.default_rng(SEED_ALBUMIN))
    write_table(out / "albumin_check.csv", albumin, config=config, seed=SEED_ALBUMIN)
    plausible_loss = albumin[albumin.cl_ple_median <= PLE_PLAUSIBLE_MAX]

    rng = np.random.default_rng(SEED_E3)
    rows = [e3._scenario("M5", 0.0, factor, rng) for factor in (1.0, value("ASUC_BAT_FEMALE"))]
    e3_table = pd.DataFrame(rows)
    write_table(out / "e3_scenarios.csv", e3_table, config=config, seed=SEED_E3)
    kappas = e3_table.kappa_predose_vs_on_treatment_trial_mix

    summary: dict[str, Any] = {
        "experiment": "M5 (FcRn, albumin, IgG): added after the E1-E4 results were seen",
        "e2_on_m5": e2_summary,
        "reduced_calibration": {
            "label": "REDUCED: 2,000 draws (M3/M4 used 12,000)",
            "draws": int(len(frame)),
            "accepted": int(len(accepted)),
            "tolerance_reached": float(accepted.distance.max()),
            "best_distance": float(frame.distance.min()),
            "held_out": held.to_dict("records"),
            "held_out_predicted": int(held.predicted.sum()),
            "identifiability": ident.to_dict("records"),
            "truth_diagnostics_p05_median_p95": {
                name: [float(accepted[name].quantile(q)) for q in (0.05, 0.5, 0.95)]
                for name in (
                    "true_cl_median",
                    "true_faecal_share_median",
                    "est_early_5_median",
                    "est_early_10_median",
                    "est_early_ratio_10_over_5",
                    "faecal_day1_5_median",
                    "faecal_day1_10_median",
                )
            },
        },
        "albumin_check": {
            "all_sets": _verdict(albumin),
            "sets_with_plausible_protein_loss": _verdict(plausible_loss)
            if len(plausible_loss)
            else None,
            "sets_flagged_implausible_loss": int(len(albumin) - len(plausible_loss)),
            "cl_ple_median_over_sets_l_per_day": float(albumin.cl_ple_median.median()),
            "share_patients_with_protein_loss_median": float(
                albumin.share_with_protein_loss.median()
            ),
            "igg_median_umol_l": float(albumin.igg_median_umol_l.median()),
            "alpha1_antitrypsin_clearance_crohn_l_per_day": value("ASUC_A1AT_CL_CD"),
        },
        "e3_on_m5": {
            "kappa": [float(k) for k in kappas],
            "changes_e3_verdict": bool((kappas >= e3.KAPPA_REFUTED).any()),
            "scenarios": rows,
        },
    }
    write_json(out / "summary.json", summary, config=config, seed=seeds)
    _figure(e2_frame, albumin, out)

    a, alb = summary["e2_on_m5"], summary["albumin_check"]["all_sets"]
    cal = summary["reduced_calibration"]
    lines = [
        "Added after the E1-E4 results were seen; pre-registered in the M5 addendum.",
        "",
        f"- E2 on M5 ({a['parameter_sets']} sets): (a) {100 * a['share_a_clearance_higher_at_10']:.1f}%, "
        f"(b) {100 * a['share_b_faecal_supra_proportional']:.1f}%, "
        f"(c) {100 * a['share_c_serum_ratio_not_lower']:.1f}%, "
        f"(d) {100 * a['share_d_plausible_levels']:.1f}%, all four {100 * a['share_all_four']:.2f}%; "
        f"largest clearance ratio {a['largest_clearance_ratio']:.3f}; FcRn saturation with "
        f"plausible capacity: **{a['fcrn_saturation_with_plausible_capacity']}**.",
        f"- Reduced calibration (REDUCED, {cal['draws']} draws): {cal['accepted']} accepted, "
        f"tolerance {cal['tolerance_reached']:.2f}; held-out predicted "
        f"{cal['held_out_predicted']} of {len(cal['held_out'])}.",
        f"- Albumin check: median rho {alb['median_rho_early_estimate_albumin']:.2f} "
        f"(published -0.27), median exponent {alb['median_albumin_exponent']:.2f} "
        f"(Fasanmade -1.54): **{alb['verdict']}**.",
        f"- E3 on M5: kappa {', '.join(f'{k:.2f}' for k in kappas)}; changes the E3 verdict: "
        f"**{summary['e3_on_m5']['changes_e3_verdict']}**.",
    ]
    write_summary(out / "summary.md", "M5 - FcRn, albumin and IgG", lines)
    return summary


if __name__ == "__main__":
    result = run()
    print(result["e2_on_m5"]["fcrn_saturation_with_plausible_capacity"])
    print(result["albumin_check"]["all_sets"]["verdict"])
