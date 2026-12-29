"""Trace the Wingdam discharge, contact and mass ledgers through all three blocks."""

from dataclasses import replace
from importlib import import_module
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from goldflow.core.models import State
from goldflow.cycles import DAY, hydraulics, load_experiment, read_days, replay, window_stress
from goldflow.hydrology import solve
from goldflow.particles import critical_shear

ROOT = Path(__file__).resolve().parents[2]
STUDY = ROOT / "studies" / "wingdam"


@pytest.fixture(scope="module")
def experiment():
    return load_experiment(STUDY / "cycles.yaml")


def test_survey_profile_and_replay(experiment):
    a = load_experiment(STUDY / "survey_update/replay.yaml")
    assert a.base.project.mode == "real" and not a.bed.pockets
    assert a.base == experiment.base and a.days.equals(experiment.days)
    assert a.bed.texture is not None and experiment.bed.texture is None
    fields = hydraulics(experiment)
    data = np.asarray(a.bed.texture.fractions)
    assert data.shape == (len(a.network.start), 2) and np.ptp(data[:, 0]) > 0.1
    np.testing.assert_allclose(data.sum(axis=1), 1.0)
    # Use the bundled hydraulic table to isolate the effect of the surface profile.
    old = replay(experiment, flows=fields)
    new = replay(a, flows=fields)
    np.testing.assert_array_equal(old.trace.particles.diameter_m, new.trace.particles.diameter_m)
    assert not np.array_equal(old.trace.cover_m, new.trace.cover_m)
    assert new.daily().mass_error_kg.abs().max() < 1e-11
    assert new.trace.entries[-1].sum() > 0 and new.trace.captures.sum() == 0


def test_station_flags_and_chronology(experiment, tmp_path):
    cfg = experiment.config
    d = experiment.days
    assert len(d) == 35 and d.station.unique().tolist() == ["08KE004"]
    np.testing.assert_array_equal(d.q_m3_s.iloc[[2, 19, 28]], [21.3, 49.3, 22.4])
    assert d.q_m3_s.nunique() == 29
    assert d.q_m3_s.sum() * DAY == pytest.approx(61628256)
    assert (d.flag != "").sum() == 6
    assert (d.flag.iloc[[2, 19, 28]] == "").all()
    for broken in [d.drop(3), pd.concat([d, d.iloc[:1]]), d.assign(q_m3_s=-1)]:
        file = tmp_path / "partial.csv"
        broken.to_csv(file, index=False)
        with pytest.raises(ValueError):
            read_days(cfg.model_copy(update={"daily_file": file}))


def test_dated_viscosity_schedule(experiment, tmp_path):
    path = STUDY / "survey_update/temperature/forcing.csv"
    cfg = experiment.config.model_copy(update={"viscosity_file": path})
    days = read_days(cfg)
    assert len(days) == 35 and days.nu_m2_s.between(1.3e-6, 1.8e-6).all()
    result = replay(replace(experiment, config=cfg, days=days))
    np.testing.assert_allclose(result.daily().nu_m2_s, np.tile(days.nu_m2_s, 3))
    assert result.daily().mass_error_kg.abs().max() < 1e-11
    assert not np.array_equal(result.trace.distance_m, replay(experiment).trace.distance_m)
    data = pd.read_csv(path)
    for invalid in [
        data.drop(5),
        pd.concat([data, data.iloc[:1]]),
        data.assign(nu_m2_s=0),
        data.assign(viscosity_evidence=" "),
        data.drop(columns="date"),
    ]:
        bad = tmp_path / "invalid.csv"
        invalid.to_csv(bad, index=False)
        with pytest.raises(ValueError, match="viscosity"):
            read_days(cfg.model_copy(update={"viscosity_file": bad}))


def test_field_support_and_grading(experiment, monkeypatch):
    monkeypatch.syspath_prepend(str(ROOT))
    profile = import_module("studies.wingdam.scripts.bed_profile")
    sites = pd.read_csv(STUDY / "bed_evidence/channel_samples.csv").sort_values("station_m")
    assert list(sites.sample_id) == [48298, 59503, 59504, 59505, 59506, 59507]
    assert sites.bedrock_exposed.eq("No").all() and not experiment.bed.pockets
    assert sites.alternate_inside_width.sum() == 5
    coarse, mineral = profile.medians(sites)
    np.testing.assert_allclose(coarse[:3], [0.064, 0.07610925, 0.09050967], rtol=1e-6)
    np.testing.assert_allclose(mineral[:3], [0.016, 0.04031747, 0.032], rtol=1e-6)
    rebuilt = profile.profile()
    np.testing.assert_allclose(rebuilt.host_d50_m, experiment.bed.host_d50_m)
    assert rebuilt.extended.any() and not rebuilt.extended.all()
    assert np.allclose(window_stress(experiment.network, np.ones((3, 193)), 150), 1.0)


def test_required_hydraulic_discharge(experiment, tmp_path):
    file = tmp_path / "missing.csv"
    tab = pd.read_csv(experiment.config.hydraulic_file)
    tab[tab.discharge_m3_s != 21.3].to_csv(file, index=False)
    broken = replace(
        experiment, config=experiment.config.model_copy(update={"hydraulic_file": file})
    )
    with pytest.raises(ValueError, match="Missing hydraulic field"):
        hydraulics(broken)
    wrong = hydraulics(experiment, solve)
    wrong[0] = wrong[1]
    with pytest.raises(ValueError, match="does not match"):
        replay(experiment, flows=wrong)


def test_recorded_series_and_persistence(experiment):
    r = replay(experiment)
    e = r.exp
    tab = r.daily()
    t = r.trace
    assert len(tab) == 105 and t.states.shape == (105, 5000)
    assert tab.block.tolist() == np.repeat([1, 2, 3], 35).tolist()
    assert tab.loc[0:34, "q_m3_s"].to_list() == tab.loc[35:69, "q_m3_s"].to_list()
    assert tab.mass_error_kg.abs().max() < 1e-11
    assert tab.unreleased_n.iloc[1:].eq(0).all()
    assert t.rock.sum() == t.captures.sum() == 0
    assert t.entries[-1].sum() > 0 and t.exposures[-1].sum() > 0
    assert tab.persistent_n.iloc[1:].is_monotonic_decreasing
    assert tab.exited_n.is_monotonic_increasing
    np.testing.assert_array_equal(t.burials - t.exposures, t.cover_m > 0)
    np.testing.assert_allclose(t.distance_m, e.stations[t.reach] + t.offset_m, atol=2e-8)
    np.testing.assert_allclose(t.distance_m[t.states == State.EXITED], e.stations[-1])
    assert ((t.states == State.EXITED)[:-1] <= (t.states == State.EXITED)[1:]).all()
    for end in [34, 69, 104]:
        # Separate oracle uses the unchanged positions plus event counts.
        stationary = (t.states == State.TRAPPED) | (t.states == State.DEPOSITED)
        expect = (
            stationary[1 : end + 1].all(axis=0)
            & (t.distance_m[1] > 0)
            & (t.distance_m[1] == t.distance_m[end])
            & (t.depositions[1] == t.depositions[end])
        )
        np.testing.assert_array_equal(t.persisted(1, end), expect)
        assert r.reach_table()[f"same_b{(end + 1) // 35}_n"].sum() == expect.sum()
        assert tab.persistent_kg.iloc[end] == pytest.approx(expect.sum() * 0.0002, abs=1e-14)
    assert (
        0 < tab.persistent_n.iloc[-1] < tab.persistent_n.iloc[34] < tab.persistent_n.iloc[1] < 5000
    )
    with pytest.raises(ValueError):
        t.persisted(2, 1)
    again = replay(e)
    np.testing.assert_array_equal(t.cover_m, again.trace.cover_m)
    np.testing.assert_array_equal(t.distance_m, again.trace.distance_m)


def test_duration_and_negative_controls(experiment):
    rectangular = load_experiment(STUDY / "rectangular.yaml")
    assert rectangular.config.hydraulic_file is None
    run = replay(rectangular)
    assert run.daily().persistent_n.iloc[[34, 69, 104]].tolist() == [1528, 1120, 857]
    assert run.daily().exposures.iloc[[35, 70]].eq(0).all()
    assert run.daily().initial_placements.sum() == run.daily().first_pickups.sum() == 504
    locked = replay(experiment, refresh_steps=())
    # No deeper episode can follow in a repeated block when both the site
    # quantile and the forcing remain identical, except for rare surface rests.
    t = locked.trace
    covered = (t.cover_m[34] > 0) & t.persisted(1, 34)
    assert covered.any() and t.persisted(34, 104)[covered].all()
    assert np.isclose(critical_shear(0.003, 19320), 29.44230787)
    assert run.trace.times_s[-1] == 105 * DAY


def test_archived_flow_requires_matching_projection_and_reach_inputs(experiment, tmp_path):
    """Contract checks need no large mesh or solver installation."""
    import hashlib

    from goldflow.mesh_cycles import read_cells

    line = np.vstack((experiment.network.start, experiment.network.end[-1]))
    q = np.unique(experiment.days.q_m3_s)
    n = len(experiment.network.slope)
    field = np.ones((len(q), n))
    source = experiment.config.hydraulic_file
    path = tmp_path / "mesh.npz"
    inputs = {
        "xy": line - line[0],
        "origin": line[0],
        "r": np.arange(n),
        "cells": np.tile([0, 1, 2], (n, 1)),
        "s": experiment.stations[:-1] + experiment.network.length_m / 2,
        "length": experiment.stations[-1],
        "crs": experiment.crs,
        "q": q,
        "active": field.astype(bool),
        "h": field,
        "hu": field,
        "hv": field,
        "tau": field,
        "reach_fields_sha256": hashlib.sha256(
            source.read_bytes().replace(b"\r\n", b"\n")
        ).hexdigest(),
    }
    np.savez(path, **inputs)
    np.testing.assert_array_equal(read_cells(experiment, path)["q"], q)
    for bad in [
        {"crs": "EPSG:4326"},
        {"origin": [0, 0]},
        {"q": q[1:]},
        {"tau": -field},
        {"s": inputs["s"][::-1]},
        {"reach_fields_sha256": "unrelated file"},
        {"active": field[:, 0]},
    ]:
        np.savez(path, **(inputs | bad))
        with pytest.raises(ValueError):
            read_cells(experiment, path)
    np.savez(path, q=q)
    with pytest.raises(ValueError, match="archive keys"):
        read_cells(experiment, path)
    with pytest.raises(ValueError, match="matching reach"):
        read_cells(
            replace(
                experiment, config=experiment.config.model_copy(update={"hydraulic_file": None})
            ),
            path,
        )
