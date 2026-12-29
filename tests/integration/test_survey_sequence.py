"""Matched windows, structural uncertainty, and historical span geometry without a solver."""

from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPTS = ROOT / "studies/wingdam/survey_update"


@pytest.fixture
def sequence(monkeypatch):
    monkeypatch.syspath_prepend(str(SCRIPTS))
    return import_module("sequence")


def test_ordered_flow_fields_are_complete_and_not_substituted(sequence):
    seasons = import_module("seasons")
    base = set(seasons.aligned(1939).days.q_m3_s)
    published = pd.read_csv(SCRIPTS.parent / "derived/daily.csv")
    expected = set()
    for year in (1938, 1939, 1940):
        common, _ = sequence.source(year)
        table = published[
            published.date.between(str(common.config.start_date), str(common.config.end_date))
        ]
        np.testing.assert_array_equal(common.days.q_m3_s, table.q_m3_s)
        expected.update(table.q_m3_s)
        for k, (surface, _) in sequence.CROSSED.items():
            a, cells = sequence.source(year, k)
            pd.testing.assert_frame_equal(a.days, common.days)
            assert a.config.station == "08KE004" and a.base.project.mode == "real"
            assert cells.name.startswith("relief") == (surface == "profile")
            assert a.config.hydraulic_file.name.startswith("relief") == (surface == "profile")
    assert len(expected) == 79
    assert set(seasons.additional(relief=True)) == expected - base


def test_crossed_materials_separate_entry_and_scour(sequence):
    coarse, blocked, mobile = [
        sequence.source(1938, "terrain_" + kind)[0].bed for kind in sequence.CONTACTS
    ]
    assert not coarse.pockets and not blocked.pockets and not mobile.pockets
    assert coarse.texture != blocked.texture and blocked.texture == mobile.texture
    np.testing.assert_array_equal(coarse.host_d50_m, blocked.host_d50_m)
    assert (np.asarray(mobile.host_d50_m) < np.asarray(coarse.host_d50_m)).all()
    for kind in sequence.CONTACTS:
        assert (
            sequence.source(1940, "terrain_" + kind)[0].bed
            == sequence.source(1940, "profile_" + kind)[0].bed
        )


def test_reduced_access_changes_only_the_entry_multiplier(sequence):
    original, _ = sequence.source(1938, "terrain_combined")
    targets = set()
    for percent in sequence.ACCESS_STEPS:
        sim = sequence.restrict_access(original, percent)
        assert sim.config.open_fraction == sim.bed.open_fraction == percent / 100
        assert sim.bed.model_copy(update={"open_fraction": 1.0}) == original.bed
        assert sim.config.model_copy(update={"open_fraction": 1.0}) == original.config
        assert sim.days is original.days
        for surface in sequence.BEDS:
            targets.add(
                sequence.directory("chronological", "linear", surface + "_combined", percent)
            )
    assert len(targets) == 8 and all(p.parent == sequence.ACCESS for p in targets)
    assert original.bed.open_fraction == 1
    with pytest.raises(ValueError, match="open gravel"):
        sequence.restrict_access(original, 110)
    with pytest.raises(ValueError, match="coarse gravel"):
        sequence.directory("chronological", "linear", "profile_mobile", 50)


def test_two_renewal_survival(sequence):
    law = import_module("sequence_physics").stay_covered
    depth = np.array([0.05, 0.10, 0.20])
    scale = np.array([0.1, 0, 0.2])
    np.testing.assert_allclose(law(depth, scale), [1 - np.exp(-0.5), 1, 1 - np.exp(-1)])
    p = law(np.full(2, 0.10), np.array([0.05, 0.1])).prod()
    assert p == pytest.approx((1 - np.exp(-2)) * (1 - np.exp(-1)))


def test_intersection_is_a_share_of_each_case_not_raw_counts(sequence):
    pytest.importorskip("geopandas")
    module = import_module("crossed")

    def positions(coords):
        return pd.DataFrame({"x_m": coords, "y_m": np.ones(len(coords))})

    groups = {k: positions([1, 2, 11, 21]) for k in module.CROSSED}
    groups["profile_mobile"] = positions([1, 1, 1, 21, 21, 21, 21, 21])
    table = module.compare(groups, np.zeros(2), 10)
    np.testing.assert_array_equal(table.represented, [6, 5, 6])
    np.testing.assert_allclose(table.common_pct, [37.5, 0, 25.0])
    assert table.common_pct.sum() == pytest.approx(62.5)
    groups["profile_mobile"] = positions([])
    with pytest.raises(ValueError, match="No survivors"):
        module.compare(groups, np.zeros(2), 10)


def test_conditional_survival_can_reverse_the_count_order(sequence):
    pytest.importorskip("geopandas")
    crossed = import_module("crossed")
    before = np.array([[6, 2], [4, 0]])
    after = np.array([[3, 2], [3, 0]])
    samples = np.array([[2, 0], [1, 1], [0, 2]])
    r = crossed.conditional_contrast(before, after, samples)
    assert r["survival_upstream_pct"] == 60 and r["survival_downstream_pct"] == 100
    assert r["paired_resamples"] == 2 and r["survival_pp_up_minus_down"] == -40
    np.testing.assert_allclose([r["survival_pp_mc025"], r["survival_pp_mc975"]], [-49.75, -40.25])
    with pytest.raises(ValueError, match="initial cohort"):
        crossed.conditional_contrast(after, before, samples)


def test_mapped_width_is_separate_from_observed_water(sequence):
    pytest.importorskip("geopandas")
    from shapely import length

    viewer = import_module("section_view")
    t, lines = viewer.stations()
    np.testing.assert_allclose(length(lines), 140.0, atol=1e-7)
    np.testing.assert_allclose(t.groupby("zone").bank_span_m.median(), [20.65, 13.50])
    np.testing.assert_allclose(t.groupby("zone").optical_span_m.median(), [13.75, 8.75])
    assert t.loc[t.section.le(6), "optical_span_m"].isna().all()


def test_disconnected_span_does_not_fill_an_island(sequence):
    pytest.importorskip("geopandas")
    viewer = import_module("section_view")
    axes = pd.DataFrame(
        {"zone": [8], "section": [1], "bank_span_m": [6.0], "midpoint_offset_m": [1.0]}
    )
    cuts = [(np.arange(4), np.array([-4, -1, 1, 3]), np.array([-1, 1, 3, 6]))]
    profile = np.array([1, 1, 0, 1.0])
    model = {"area": (np.zeros(4), {1.0: ("daily", profile)})}
    row = viewer.metrics(axes, cuts, model).iloc[0]
    # Wet intervals [-4,1] and [3,6]. The historic interval is [-2,4].
    assert row.continuous_width_m == 5 and row.total_width_m == 8
    assert row.common_m == 4 and row.jaccard_pct == pytest.approx(40)


def test_single_release_preserves_existing_outputs(sequence, tmp_path):
    sample = tmp_path / "my_work.csv"
    sample.write_text("saved")
    with pytest.raises(ValueError, match="empty output"):
        sequence.simulate("chronological", "linear", single=tmp_path)
    assert sample.read_text() == "saved"
