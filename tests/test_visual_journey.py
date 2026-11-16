"""Scientific display checks: no drug creation or recycling/target double counting."""

import numpy as np
import pytest

from inflammappbpk.research_platform import Scenario, run_scenario
from inflammappbpk.visualisation.journey import POOL_NAMES, inventory


def test_equivalent_numeric_scenarios_have_same_identity():
    assert (
        Scenario(weight_kg=70, soluble_target=0).fingerprint()
        == Scenario(weight_kg=70.0, soluble_target=0.0).fingerprint()
    )


def test_heatmap_and_inventory_static_exports():
    from inflammappbpk.visualisation.journey import balance_figure, tissue_heatmap
    from inflammappbpk.visualisation.static import chart_png

    result = run_scenario(Scenario())
    for figure in [tissue_heatmap(result), balance_figure(result, 30)]:
        payload = chart_png(figure)
        assert payload.startswith(b"\x89PNG\r\n\x1a\n")
        assert len(payload) > 10000


@pytest.mark.parametrize("route,bioavailability", [("iv", 0.64), ("sc", 0), ("sc", 0.64)])
def test_visual_inventories_conserve_every_administered_dose(route, bioavailability):
    result = run_scenario(
        Scenario(
            route=route,
            bioavailability=bioavailability,
            dose_count=2,
            soluble_target=0.5,
            membrane_target=0.3,
        )
    )
    pools = inventory(result)
    curves = result["curves"]
    np.testing.assert_allclose(
        pools[POOL_NAMES].sum(axis=1), curves.administered_nmol, rtol=1e-7, atol=1e-6
    )
    np.testing.assert_allclose(
        pools[POOL_NAMES[:-1]].sum(axis=1), curves.drug_remaining_nmol, rtol=1e-7, atol=1e-6
    )
    assert pools[POOL_NAMES].min().min() >= -1e-7
    if route == "iv":
        assert pools["SC depot"].eq(0).all()
    if bioavailability == 0 and route == "sc":
        np.testing.assert_allclose(curves.plasma_nmol_L, 0, atol=1e-9)
