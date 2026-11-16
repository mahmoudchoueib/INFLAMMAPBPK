"""Shared units and explicit boundary conversions.

Two internal conventions exist and must not be mixed without a conversion here:

* whole-body / baseline / minimal models: amounts nmol, volumes L, time h;
* systemic platform, tissue lab and ASUC module: amounts mg, volumes L, time day
  (so mg/L is numerically ug/mL).

Mass-to-molar conversion always requires an explicit molecular mass; no default
molecular mass is provided here.
"""

from __future__ import annotations

from typing import Final

from pint import UnitRegistry

ureg: Final = UnitRegistry()
Q_: Final = ureg.Quantity

HOURS_PER_DAY: Final = 24.0


def convert(value: float, source: str, target: str) -> float:
    """Convert ``value`` from unit ``source`` to unit ``target`` (pint unit strings).

    Raises ``pint.DimensionalityError`` if the units are not commensurable.
    """
    return float(Q_(value, source).to(target).magnitude)


def clearance_l_per_h_to_l_per_day(clearance_l_h: float) -> float:
    """Clearance or flow, L/h -> L/day."""
    return convert(clearance_l_h, "L/hour", "L/day")


def clearance_l_per_day_to_l_per_h(clearance_l_day: float) -> float:
    """Clearance or flow, L/day -> L/h."""
    return convert(clearance_l_day, "L/day", "L/hour")


def rate_per_h_to_per_day(rate_per_h: float) -> float:
    """First-order rate constant, 1/h -> 1/day."""
    return convert(rate_per_h, "1/hour", "1/day")


def mg_to_ug(mass_mg: float) -> float:
    """Mass, mg -> ug."""
    return convert(mass_mg, "mg", "ug")


def ug_to_mg(mass_ug: float) -> float:
    """Mass, ug -> mg."""
    return convert(mass_ug, "ug", "mg")


def pg_per_ml_to_ng_per_ml(concentration_pg_ml: float) -> float:
    """Mass concentration, pg/mL -> ng/mL."""
    return convert(concentration_pg_ml, "pg/mL", "ng/mL")


def ng_per_ml_to_pg_per_ml(concentration_ng_ml: float) -> float:
    """Mass concentration, ng/mL -> pg/mL."""
    return convert(concentration_ng_ml, "ng/mL", "pg/mL")


def _check_mass(molecular_mass_g_mol: float) -> None:
    if not molecular_mass_g_mol > 0 or molecular_mass_g_mol == float("inf"):
        raise ValueError("Molecular mass (g/mol) must be positive and finite")


def nm_to_ug_per_ml(concentration_nm: float, molecular_mass_g_mol: float) -> float:
    """Molar -> mass concentration: nmol/L -> ug/mL for the given molecular mass (g/mol)."""
    _check_mass(molecular_mass_g_mol)
    return float(
        (Q_(concentration_nm, "nmol/L") * Q_(molecular_mass_g_mol, "g/mol")).to("ug/mL").magnitude
    )


def ug_per_ml_to_nm(concentration_ug_ml: float, molecular_mass_g_mol: float) -> float:
    """Mass -> molar concentration: ug/mL -> nmol/L for the given molecular mass (g/mol)."""
    _check_mass(molecular_mass_g_mol)
    return float(
        (Q_(concentration_ug_ml, "ug/mL") / Q_(molecular_mass_g_mol, "g/mol"))
        .to("nmol/L")
        .magnitude
    )


def pg_per_ml_to_nm(concentration_pg_ml: float, molecular_mass_g_mol: float) -> float:
    """Mass -> molar concentration: pg/mL -> nmol/L for the given molecular mass (g/mol)."""
    _check_mass(molecular_mass_g_mol)
    return float(
        (Q_(concentration_pg_ml, "pg/mL") / Q_(molecular_mass_g_mol, "g/mol"))
        .to("nmol/L")
        .magnitude
    )


def mg_to_nmol(mass_mg: float, molecular_mass_g_mol: float) -> float:
    """Mass -> amount: mg -> nmol for the given molecular mass (g/mol)."""
    _check_mass(molecular_mass_g_mol)
    return float((Q_(mass_mg, "mg") / Q_(molecular_mass_g_mol, "g/mol")).to("nmol").magnitude)


def nmol_to_mg(amount_nmol: float, molecular_mass_g_mol: float) -> float:
    """Amount -> mass: nmol -> mg for the given molecular mass (g/mol)."""
    _check_mass(molecular_mass_g_mol)
    return float((Q_(amount_nmol, "nmol") * Q_(molecular_mass_g_mol, "g/mol")).to("mg").magnitude)


def dose_mg_per_kg_to_mg(dose_mg_kg: float, weight_kg: float) -> float:
    """Weight-normalised dose (mg/kg) x body weight (kg) -> absolute dose (mg)."""
    if not weight_kg > 0:
        raise ValueError("Body weight (kg) must be positive")
    return float((Q_(dose_mg_kg, "mg/kg") * Q_(weight_kg, "kg")).to("mg").magnitude)
