"""One test per boundary conversion; expected values are hand-computed, not round-trips only."""

import pytest
from pint.errors import DimensionalityError

from inflammappbpk import units


def test_clearance_l_per_h_and_l_per_day():
    # 0.1668 L/h is 4.0032 L/day: the PREDICT-UC Q ambiguity is a 24-fold difference.
    assert units.clearance_l_per_h_to_l_per_day(0.1668) == pytest.approx(4.0032, rel=1e-12)
    assert units.clearance_l_per_day_to_l_per_h(7.14) == pytest.approx(0.2975, rel=1e-12)
    assert units.clearance_l_per_day_to_l_per_h(
        units.clearance_l_per_h_to_l_per_day(0.015)
    ) == pytest.approx(0.015, rel=1e-12)


def test_rate_constant_per_hour_to_per_day():
    assert units.rate_per_h_to_per_day(0.01) == pytest.approx(0.24, rel=1e-12)


def test_mg_and_ug():
    assert units.mg_to_ug(0.3) == pytest.approx(300.0, rel=1e-12)
    assert units.ug_to_mg(250.0) == pytest.approx(0.25, rel=1e-12)


def test_pg_per_ml_and_ng_per_ml():
    assert units.pg_per_ml_to_ng_per_ml(19.8) == pytest.approx(0.0198, rel=1e-12)
    assert units.ng_per_ml_to_pg_per_ml(0.5) == pytest.approx(500.0, rel=1e-12)


def test_nm_and_ug_per_ml_need_molecular_mass():
    # 150 kDa IgG: 1 ug/mL = 1e-3 g/L / 150000 g/mol = 6.667 nmol/L.
    assert units.ug_per_ml_to_nm(1.0, 150_000.0) == pytest.approx(1e3 / 150.0, rel=1e-12)
    assert units.nm_to_ug_per_ml(13.6, 150_000.0) == pytest.approx(2.04, rel=1e-12)
    assert units.nm_to_ug_per_ml(units.ug_per_ml_to_nm(56.0, 149_100.0), 149_100.0) == (
        pytest.approx(56.0, rel=1e-12)
    )
    for bad in [0.0, -1.0, float("inf"), float("nan")]:
        with pytest.raises(ValueError, match="Molecular mass"):
            units.ug_per_ml_to_nm(1.0, bad)


def test_pg_per_ml_to_nm_for_a_small_cytokine():
    # 17.4 pg/mL of a 17.4 kDa monomer is 1e-3 nmol/L (1 pM).
    assert units.pg_per_ml_to_nm(17.4, 17_400.0) == pytest.approx(1e-3, rel=1e-12)


def test_mg_and_nmol():
    assert units.mg_to_nmol(150.0, 150_000.0) == pytest.approx(1000.0, rel=1e-12)
    assert units.nmol_to_mg(100.0, 150_000.0) == pytest.approx(15.0, rel=1e-12)


def test_weight_normalised_dose():
    assert units.dose_mg_per_kg_to_mg(5.0, 75.0) == pytest.approx(375.0, rel=1e-12)
    with pytest.raises(ValueError, match="weight"):
        units.dose_mg_per_kg_to_mg(5.0, 0.0)


def test_incommensurable_units_are_rejected():
    with pytest.raises(DimensionalityError):
        units.convert(1.0, "L/day", "mg")
    with pytest.raises(DimensionalityError):
        units.convert(1.0, "ug/mL", "nmol/L")
