"""Dated survey scenarios can be checked without a water solver or raw imagery."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from goldflow.cycles import renewal_steps

STUDY = Path(__file__).resolve().parents[2] / "studies" / "wingdam"
SCRIPTS = STUDY / "survey_update"


def test_survey_classes_use_exact_release_conversion(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    paired = import_module("paired")
    diameters = np.array([1.0, 0.12, 0.5, 0.12])
    configured, classes = paired.group_sizes(diameters, diameters * 0.001)
    np.testing.assert_array_equal(configured, [0.12, 0.5, 1.0])
    np.testing.assert_array_equal(classes, [2, 0, 1, 0])
    with pytest.raises(ValueError, match="diameter"):
        paired.group_sizes(diameters, [1.05 * 0.001])


@pytest.mark.parametrize(
    "year,first,peak,flags,refresh",
    [
        (1938, "1938-05-04", 22.5, 0, (40, 75)),
        (1939, "1939-04-27", 49.3, 6, (37, 72)),
        (1940, "1940-06-24", 10.4, 0, (36, 71)),
    ],
)
def test_separate_complete_windows(monkeypatch, year, first, peak, flags, refresh):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    seasons = import_module("seasons")
    exp = seasons.aligned(year)
    assert (exp.days.flag != "").sum() == flags and exp.days.q_m3_s.iloc[19] == peak
    assert exp.days.q_m3_s.max() == peak
    assert pd.DatetimeIndex(exp.days.date).equals(pd.date_range(first, periods=35))
    assert exp.anchor == 1 and exp.config.blocks == 3
    assert tuple(step + 1 for step in renewal_steps(exp)) == refresh
    assert not exp.bed.pockets and exp.bed.texture is not None
    with pytest.raises(ValueError, match="unique highest"):
        seasons.aligned(1941)


def test_september_comparators(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    low = import_module("lowflow")
    month, qs = low.september()
    assert len(month) == 30 and month.flag.eq("Estimated").sum() == 7
    np.testing.assert_array_equal(qs, [0.51, 0.379, 0.609, 0.464])
    assert qs[-1] == month[month.flag == ""].q_m3_s.median()
    # Good outlet closure by itself does not guarantee stationary interior water.
    check = pd.DataFrame(
        {
            "q_m3_s": [0.51] * 3,
            "t_s": [1800, 1920, 2040],
            "outflow_m3_s": [0.51] * 3,
            "error_m3": [0.0] * 3,
            "l1_volume_fraction": [0.008] * 3,
        }
    )
    check["source_m3"] = check.q_m3_s * check.t_s
    assert low.converged(check, 0.51)
    check.loc[0, "l1_volume_fraction"] = 0.0101
    assert not low.converged(check, 0.51)
