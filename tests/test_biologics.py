import numpy as np
import plotly.express as px
import pytest
from streamlit.testing.v1 import AppTest

from inflammappbpk.molecules.catalogue import biologic_catalogue, terminal_profiles
from inflammappbpk.paths import project_root
from inflammappbpk.visualisation.static import chart_png


def test_terminal_reference_half_life_and_provenance():
    table = biologic_catalogue()
    assert len(table) == 9
    assert not table.pk_source.isna().any()
    for row in table.itertuples():
        frame = terminal_profiles([row.biologic], row.half_life_days)
        assert frame[row.biologic].iloc[0] == 100
        assert frame[row.biologic].iloc[-1] == pytest.approx(50)
        assert np.all(np.diff(frame[row.biologic]) < 0)
    with pytest.raises(ValueError):
        terminal_profiles(["invented medicine"])


def test_webgl_reference_chart_exports_as_png():
    names = biologic_catalogue().biologic.tolist()
    frame = terminal_profiles(names)
    figure = px.line(frame, x="time_day", y=names)
    assert figure.data[0].type == "scattergl"
    assert chart_png(figure).startswith(b"\x89PNG")


def test_indication_filter_and_empty_selection():
    app = AppTest.from_file(str(project_root() / "dashboard/app.py"), default_timeout=40).run()
    app.radio(key="page").set_value("Biologic selection").run()
    app.get("segmented_control")[0].set_value("Both UC and Crohn’s").run()
    assert not app.exception
    names = app.dataframe[0].value.biologic.tolist()
    assert "golimumab" not in names
    assert "certolizumab pegol" not in names
    assert "vedolizumab" in names
    app.multiselect(key="biologic_comparison").set_value([]).run()
    assert not app.exception
    assert any("at least one" in item.value for item in app.info)
