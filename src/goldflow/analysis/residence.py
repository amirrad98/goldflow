"""Partition repeated bed inventories without mistaking replacement for residence."""

import numpy as np
import pandas as pd


def zone_turnover(before, after, pickups, mass_kg, zones: int) -> pd.DataFrame:
    """Compare two snapshots indexed by permanent ID.

    Use one-based zone numbers at rest after travel and 0 for all other states.
    Pickups are the increments of the cumulative remobilization counters.
    A parcel that moved again can return to its previous zone, even to the
    original coordinate. It is then counted as reworked, never continuous.
    """
    a, b, moves = map(np.asarray, (before, after, pickups))
    weight = np.asarray(mass_kg, float)
    if (
        not isinstance(zones, (int, np.integer))
        or zones < 1
        or weight.ndim != 1
        or not np.all(np.isfinite(weight) & (weight > 0))
        or any(
            x.dtype.kind not in "iu" or x.shape != weight.shape or (x < 0).any()
            for x in (a, b, moves)
        )
        or (a > zones).any()
        or (b > zones).any()
    ):
        raise ValueError(
            "Use aligned parcel vectors with valid zones, pickups and positive weights"
        )
    start, end = a > 0, b > 0
    if np.any(start & (a != b) & (moves == 0)):
        raise ValueError("A resident cannot leave its zone without a pickup")
    masks = {
        "initial": (a, start),
        "continuous": (a, start & (moves == 0)),
        "reworked": (a, start & (a == b) & (moves > 0)),
        "departed": (a, start & (a != b)),
        "arrived": (b, end & (a != b)),
        "final": (b, end),
    }
    data = {"zone": np.arange(1, zones + 1)}
    for name, (indices, mask) in masks.items():
        here = indices[mask].astype(np.intp)
        data[name + "_n"] = np.bincount(here, minlength=zones + 1)[1:]
        data[name + "_kg"] = np.bincount(here, weights=weight[mask], minlength=zones + 1)[1:]
    return pd.DataFrame(data)
