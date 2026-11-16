"""Attributed biologic evidence and a deliberately limited terminal-phase model."""

import numpy as np
import pandas as pd

from inflammappbpk.paths import data_root


def biologic_catalogue():
    table = pd.read_csv(data_root() / "metadata/biologic_catalogue.csv")
    if table.biologic.duplicated().any() or not (
        np.isfinite(table.half_life_days).all() and (table.half_life_days > 0).all()
    ):
        raise ValueError("Invalid biologic catalogue identity or half-life")
    return table


def terminal_profiles(names, days=84):
    """C(t)/C(0) = exp(-ln(2)t/t_half); no absorption, dose, tissue or efficacy model."""
    if not np.isfinite(days) or not 0 < days <= 365:
        raise ValueError("Reference horizon must be in (0, 365] days")
    catalogue = biologic_catalogue().set_index("biologic")
    unknown = set(names) - set(catalogue.index)
    if unknown:
        raise ValueError(f"Unknown biologics: {sorted(unknown)}")
    time = np.linspace(0, days, 337)
    return pd.DataFrame(
        {
            "time_day": time,
            **{
                name: 100 * np.exp(-np.log(2) * time / catalogue.loc[name, "half_life_days"])
                for name in names
            },
        }
    )
