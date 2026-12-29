"""Same mass or count can conceal either a new arrival or a reworked parcel."""

import numpy as np
import pytest

from goldflow.analysis.residence import zone_turnover


def test_continuity_is_different_from_equal_inventory():
    # Zone 1 loses a parcel to the outlet and receives one from zone 2.
    # Another moves twice but ends in its starting zone.
    table = zone_turnover([1, 1, 1, 2, 0], [1, 1, 0, 1, 2], [0, 2, 1, 1, 0], [1, 2, 3, 3, 4], 3)
    np.testing.assert_array_equal(table.initial_n, [3, 1, 0])
    np.testing.assert_array_equal(table.final_n, [3, 1, 0])
    np.testing.assert_allclose(table.continuous_kg, [1, 0, 0])
    np.testing.assert_allclose(table.reworked_kg, [2, 0, 0])
    np.testing.assert_allclose(table.arrived_kg, [3, 4, 0])
    np.testing.assert_allclose(table.departed_kg, [3, 3, 0])
    np.testing.assert_allclose(
        table.initial_kg + table.arrived_kg - table.departed_kg, table.final_kg
    )
    np.testing.assert_allclose(
        table.continuous_kg + table.reworked_kg + table.arrived_kg, table.final_kg
    )


@pytest.mark.parametrize(
    "end,changes,weight", [(0, 0, 1.0), (3, 1, 1.0), (1, -1, 1.0), (1, 1, float("nan"))]
)
def test_reject_inconsistent_inventory(end, changes, weight):
    with pytest.raises(ValueError):
        zone_turnover([1], [end], [changes], [weight], 2)
