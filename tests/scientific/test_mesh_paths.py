"""Analytic checks of the supplementary triangle tracker, independent of ANUGA."""

from dataclasses import replace

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal

from goldflow.core.config import ParticleConfig
from goldflow.core.models import DrainageNetwork, State
from goldflow.hydrology.streamlines import Triangles
from goldflow.hydrology.unstructured import bottom_stress
from goldflow.particles.mesh import Navigator, prepare_step, track
from goldflow.particles.storage import BedParameters

ALONG = np.array([0.6, 0.8])
CROSS = np.array([-0.8, 0.6])
ORIGIN = np.array([510000.0, 5310000.0])
H, U, WIDTH, LENGTH = 0.8, 2.0, 3.0, 4.0
Q = H * U * WIDTH
N = 0.035
TAU = 1000 * 9.81 * N**2 * U**2 / H ** (1 / 3)


def channel():
    """Two rows of unequal width, rotated away from the axes. Include one pad at each end."""
    xy = np.array([x * ALONG + y * CROSS for x in range(-1, 6) for y in (0, 1, WIDTH)])
    cells = []
    for x in range(6):
        for i in (3 * x, 3 * x + 1):
            cells.extend([[i, i + 3, i + 4], [i, i + 4, i + 1]])
    station = xy[cells].mean(axis=1) @ ALONG
    mesh = Triangles(xy, np.array(cells), station < 0, station > LENGTH)
    h = np.full(len(cells), H)
    return mesh, np.ones(len(h), bool), h, *(U * ALONG[:, None] * h)


def test_exact_discharge_and_injection():
    mesh, active, h, hu, hv = channel()
    field = mesh.project(active, h, hu, hv, Q)
    expected = H * U * (mesh.normal @ ALONG)
    assert_array_equal(field.active, mesh.inside)
    assert_allclose(field.flux[mesh.inside], expected[mesh.inside], atol=1e-13)
    assert_allclose(field.unit[mesh.inside] - ALONG, 0, atol=1e-13)
    assert_allclose(field.diagnostics["face_relative_l2"], 0, atol=1e-13)
    # Each inlet face spans a different width and carries that share of Q.
    assert_allclose(np.sort(-field.flux.ravel()[field.inlet]), [Q / 3, 2 * Q / 3])
    ids = np.arange(6000)
    nav = Navigator(mesh, len(ids))
    nav.set_flow(field, 10)
    cells = nav.inject(ids, np.random.default_rng(10))
    assert field.active[cells].all()
    assert_allclose(nav.pos @ ALONG, 0, atol=1e-13)
    y = nav.pos @ CROSS
    assert np.all((y >= 0) & (y <= WIDTH))
    assert abs(np.mean(y < 1) - 1 / 3) < 0.025


def test_unbalanced_momentum_is_corrected_across_every_face():
    mesh, active, h, hu, hv = channel()
    hu[8:14] *= 1.4
    hv[14:16] *= 0.7
    field = mesh.project(active, h, hu, hv, Q)
    assert field.diagnostics["vector_relative_l2"] > 0.01
    assert_allclose(field.flux.sum(axis=1), 0, atol=1e-12)
    for cell in np.flatnonzero(mesh.inside):
        for face, neighbour in enumerate(mesh.next[cell]):
            value = field.flux[cell, face]
            if neighbour == -1:
                assert abs(value) < 1e-12
            elif mesh.inside[neighbour]:
                opposite = field.flux[neighbour, mesh.next[neighbour] == cell]
                assert_allclose(opposite, [-value], atol=1e-12)
    for end, amount in ((mesh.up, -Q), (mesh.down, Q)):
        assert_allclose(field.flux[(mesh.next >= 0) & end[mesh.next]].sum(), amount)


def test_optional_stress_filter_is_bounded_conservative_and_ignores_dry_cells():
    mesh, *_ = channel()
    wet = mesh.inside.copy()
    wet[8] = False
    tau = np.where(wet, 1.0 + np.arange(len(wet)), np.nan)
    shared = mesh.share_stress(tau, wet)
    assert_allclose(shared[~wet], 0)
    assert_allclose(mesh.area @ shared, mesh.area[wet] @ tau[wet])
    assert shared[wet].min() >= tau[wet].min()
    assert shared[wet].max() <= tau[wet].max()
    assert not np.allclose(shared[wet], tau[wet])
    assert_allclose(mesh.share_stress(np.full_like(tau, TAU), wet), wet * TAU)
    with pytest.raises(ValueError, match="stress"):
        mesh.share_stress(tau, mesh.inside)


def run_flume(velocities, durations, release=0, narrow_steps=(), host_stress=None):
    mesh, active, h, hu, hv = channel()
    start = ORIGIN + CROSS * WIDTH / 2
    net = DrainageNetwork(
        start[None, :],
        (start + LENGTH * ALONG)[None, :],
        np.array([-1]),
        np.array([TAU / (1000 * 9.81 * H)]),
        np.array([WIDTH]),
        np.array([N]),
        np.ones(1),
        np.zeros(1),
    )
    config = ParticleConfig(
        count=40, diameters_mm=[0.1], settling_m_s=0.04, release_window_s=release
    )
    steps = []
    for k, velocity in enumerate(velocities):
        wet = mesh.centres @ CROSS > 1 if k in narrow_steps else active
        width = WIDTH - 1 if k in narrow_steps else WIDTH
        x, y = wet * hu * velocity / U, wet * hv * velocity / U
        stress = bottom_stress(h * wet, x, y, N)
        assert_allclose(stress, wet * TAU * (velocity / U) ** 2)
        step = prepare_step(mesh, wet, h * wet, x, y, stress, width * H * velocity, config)
        assert_allclose(step.shear_pa, stress * mesh.inside)
        # Disable random landings to isolate flight kinematics. Immobile grains still stop.
        step.table = replace(step.table, stop=np.zeros_like(step.table.stop))
        steps.append(step)
    bed = BedParameters(
        host_d50_m=0.064, open_fraction=0, layers=1, exchange=host_stress is not None
    )
    if host_stress is None:
        host_stress = np.zeros(len(steps))
    return track(
        mesh,
        ORIGIN,
        np.zeros(len(h), int),
        net,
        steps,
        durations,
        config,
        bed,
        17,
        scour_shear_pa=np.asarray(host_stress)[:, None],
        examples_per_size=config.count,
    )


def test_motion_through_multiple_faces_and_exact_outlet():
    run = run_flume([U, U], [1.2, 4.0])
    trace = run.trace
    speed = U / (1 + 0.1 * 0.04 / (0.4 * np.sqrt(TAU / 1000)))
    assert_array_equal(trace.states[0], State.SUSPENDED)
    assert_array_equal(trace.states[1], State.EXITED)
    assert_allclose(trace.distance_m[0], 1.2 * speed)
    assert_allclose(trace.distance_m[1], LENGTH)
    assert_allclose(trace.particles.motion_s, LENGTH / speed)
    assert_allclose((run.xy - ORIGIN) @ ALONG, trace.distance_m, atol=2e-9)
    assert_allclose((run.xy[1] - run.xy[0]) @ CROSS, 0, atol=2e-9)
    s = run.segments
    assert len(s) > 4 * len(trace.particles.mass_kg)
    assert_allclose(
        np.linalg.norm(s[:, 5:7] - s[:, 3:5], axis=1), speed * (s[:, 2] - s[:, 1]), atol=2e-9
    )
    assert_allclose(
        np.bincount(s[:, 0].astype(int), weights=s[:, 2] - s[:, 1]), trace.particles.motion_s
    )


def test_subcritical_pickup_delayed_release_and_seed():
    a = run_flume([0.01, 0.01, U], [1, 2, 1000], release=2)
    b = run_flume([0.01, 0.01, U], [1, 2, 1000], release=2)
    absent = a.trace.release_s >= 1
    assert absent.any() and not absent.all()
    assert_array_equal(a.cell[0] == -1, absent)
    assert np.isnan(a.xy[0, absent]).all()
    assert_array_equal(a.trace.states[1], State.DEPOSITED)
    assert_array_equal(a.trace.distance_m[:2], 0)
    assert_array_equal(a.trace.states[2], State.EXITED)
    assert_array_equal(a.trace.remobilizations[2], 1)
    assert_array_equal(a.segments, b.segments)


def test_drying_strands_only_grains_in_the_dry_strip_until_rewetting():
    run = run_flume([U, U, U], [0.75, 4, 1000], narrow_steps=[1])
    stranded = (run.xy[0] - ORIGIN) @ CROSS < 1
    assert stranded.any() and not stranded.all()
    assert_array_equal(run.xy[0, stranded], run.xy[1, stranded])
    assert_array_equal(run.trace.states[1, stranded], State.DEPOSITED)
    assert_array_equal(run.trace.states[1, ~stranded], State.EXITED)
    assert_array_equal(run.trace.states[2], State.EXITED)
    assert_array_equal(run.trace.remobilizations[2], stranded)
    assert_allclose(run.trace.distance_m[2], LENGTH)


def test_dry_sites_keep_cover_until_they_reconnect():
    # Vary reach-scale scour independently of the local pickup stress. All
    # grains land on the second step, then fill buries them in wet gravel.
    run = run_flume(
        [U, 0.01, 0.01, 0.01, 0.01, 0.01, U],
        [0.75, 1, 1, 1, 1, 1, 1000],
        narrow_steps=[3, 4],
        host_stress=[0, 60, 0, 100, 90, 100, 100],
    )
    t = run.trace
    dry = (run.xy[0] - ORIGIN) @ CROSS < 1
    assert dry.any() and not dry.all()
    assert np.all(t.cover_m[2] > 0)
    for day in (3, 4):
        assert_array_equal(t.cover_m[day, dry], t.cover_m[2, dry])
        assert_array_equal(t.exposures[day], ~dry)
        assert_array_equal(t.cover_m[day, ~dry], 0)
    assert_array_equal(t.cover_m[5], 0)
    assert_array_equal(t.exposures[5], 1)
    assert_array_equal(t.states[-1], State.EXITED)


def test_reversed_face_requires_mobility_in_the_receiving_cell():
    mesh, active, h, hu, hv = channel()
    flow = mesh.project(active, h, hu, hv, Q)
    # First three grains rest on the shared x=2 face. The fourth is inside.
    ids = np.arange(4)
    x = mesh.centres @ ALONG
    lower = mesh.centres @ CROSS < 1
    cell = np.flatnonzero(lower & (x > 2) & (x < 2.5)).item()
    cells = np.full(len(ids), cell)
    nav = Navigator(mesh, len(ids))
    nav.pos[:] = 2 * ALONG + 0.5 * CROSS
    nav.pos[3] += 0.1 * ALONG
    grain = np.array([0, 1, 1, 0])
    speed = np.ones((2, len(h)))
    speed[0, x < 2] = 0
    rates = np.array([0.3, 0.3, 0.0, 0.3])
    nav.set_flow(flow, 1)
    nav.limit_restart(ids, cells, grain, rates, speed)
    assert_array_equal(rates, [0.3, 0.3, 0, 0.3])
    # Reverse the local current. A blocked zero-length hop is not a pickup.
    nav.set_flow(replace(flow, flux=-flow.flux, unit=-flow.unit), 2)
    nav.limit_restart(ids, cells, grain, rates, speed)
    assert_array_equal(rates, [0, 0.3, 0, 0.3])


def test_reject_blockage_bad_fields_and_inverted_triangles():
    mesh, active, h, hu, hv = channel()
    with pytest.raises(ValueError, match="counter-clockwise"):
        Triangles(mesh.v[0], np.array([[0, 2, 1]]), [False], [False])
    with pytest.raises(ValueError, match="depth"):
        mesh.project(active, -h, hu, hv, Q)
    with pytest.raises(ValueError, match="forward"):
        mesh.project(active, h, -hu, -hv, Q)
    with pytest.raises(ValueError, match="stress"):
        prepare_step(mesh, active, h, hu, hv, -h, Q, ParticleConfig())
    active[8:12] = False
    with pytest.raises(ValueError, match="corridor"):
        mesh.project(active, h, hu, hv, Q)


def test_continuous_stress_is_bounded_identical_at_shared_nodes_and_conservative():
    mesh, active, h, hu, hv = channel()
    wet = active & mesh.inside
    tau = np.where(wet, 3 + mesh.centres @ ALONG, np.nan)
    v = mesh.vertex_stress(tau, wet)
    assert_array_equal(v[~wet], 0)
    assert v[wet].min() >= np.nanmin(tau) - 1e-12
    assert v[wet].max() <= np.nanmax(tau) + 1e-12
    assert_allclose(mesh.area @ v.mean(axis=1), mesh.area[wet] @ tau[wet])
    step = prepare_step(
        mesh, active, h, hu, hv, tau, Q, ParticleConfig(count=10), linear_stress=True
    )
    for i in np.unique(mesh.cells[wet]):
        cell, corners = np.where(wet[:, None] & (mesh.cells == i))
        actual = step.linear.stress_at(mesh.v[cell, corners], cell)
        assert_allclose(actual, np.average(tau[cell], weights=mesh.area[cell]), atol=1e-12)
    with pytest.raises(ValueError, match="stress"):
        mesh.vertex_stress(tau, active)
    with pytest.raises(ValueError, match="one stress"):
        prepare_step(
            mesh,
            active,
            h,
            hu,
            hv,
            tau,
            Q,
            ParticleConfig(count=10),
            smooth_stress=True,
            linear_stress=True,
        )


def test_internal_threshold_stops_grains_then_higher_shear_remobilizes():
    """The switch lies inside the cell, and the next equal flow cannot restart it."""
    from goldflow.particles import critical_shear

    mesh, active, h, hu, hv = channel()
    inlet = ORIGIN + CROSS * WIDTH / 2
    net = DrainageNetwork(
        inlet[None, :],
        (inlet + ALONG * LENGTH)[None, :],
        np.array([-1]),
        np.array([0.01]),
        np.array([WIDTH]),
        np.array([N]),
        np.ones(1),
        np.zeros(1),
    )
    p = ParticleConfig(count=40, diameters_mm=[0.1], release_window_s=0)
    bed = BedParameters(
        host_d50_m=0.064, open_fraction=0, layers=1, exchange=False, contact_factor=1e-12
    )
    crit = critical_shear(0.0001, p.density_kg_m3)
    first = np.where(mesh.centres @ ALONG < 2, 1.6, 0.2) * crit
    flow = prepare_step(mesh, active, h, hu, hv, first, Q, p, linear_stress=True)
    flood = prepare_step(
        mesh, active, h, hu, hv, np.full_like(h, 10 * crit), Q, p, linear_stress=True
    )
    run = track(
        mesh,
        ORIGIN,
        np.zeros_like(h, int),
        net,
        [flow, flow, flood],
        [86400] * 3,
        p,
        bed,
        235,
        scour_shear_pa=np.zeros((3, 1)),
    )
    t = run.trace
    assert_array_equal(t.states[:2], State.DEPOSITED)
    assert_array_equal(t.states[2], State.EXITED)
    assert_array_equal(t.depositions, 1)
    assert_array_equal(t.remobilizations[:2], 0)
    assert_array_equal(t.remobilizations[2], 1)
    assert_allclose(t.distance_m[2], LENGTH)
    pos = run.xy[0] - ORIGIN
    assert_allclose(flow.linear.stress_at(pos, run.cell[0]), crit, atol=1e-8)
    a = mesh.v[run.cell[0]] - pos[:, None, :]
    assert (np.einsum("ijk,ijk->ij", a, mesh.normal[run.cell[0]]) > 1e-8).all()


def test_slot_survey_projects_wgs84_and_rejects_ambiguous_or_unusable_data(tmp_path):
    import json

    from pyproj import Transformer
    from shapely.geometry import box, mapping

    from goldflow.particles.slots import SlotSurvey

    item = {
        "opening_fraction": 1,
        "aperture_m": 0.05,
        "depth_m": 0.01,
        "shear_fraction": 0.4,
        "mantle_m": 0,
        "evidence": "Analytical unit test only",
    }
    file = tmp_path / "test.geojson"
    to_world = Transformer.from_crs("EPSG:32615", "EPSG:4326", always_xy=True)
    lon, lat = to_world.transform(*ORIGIN)
    geom = box(lon - 0.0001, lat - 0.0001, lon + 0.0001, lat + 0.0001)
    feature = {"type": "Feature", "properties": item, "geometry": mapping(geom)}
    file.write_text(json.dumps({"type": "FeatureCollection", "features": [feature]}))
    survey = SlotSurvey.read(file, "EPSG:32615")
    assert_array_equal(survey.lookup([ORIGIN, ORIGIN + 100]), [1, 0])
    mesh = channel()[0]
    survey.check_domain(mesh, ORIGIN, "EPSG:32615")
    with pytest.raises(ValueError, match="CRS"):
        survey.check_domain(mesh, ORIGIN, "EPSG:32614")
    with pytest.raises(ValueError, match="intersects"):
        survey.check_domain(mesh, ORIGIN + 100, "EPSG:32615")
    with pytest.raises(ValueError, match="projected"):
        SlotSurvey.read(file, "EPSG:4326")
    with pytest.raises(ValueError, match="Overlapping"):
        SlotSurvey([box(1, 1, 5, 5), box(2, 2, 6, 6)], [item, item], "EPSG:32615")
    with pytest.raises(ValueError, match="evidence"):
        SlotSurvey([box(1, 1, 5, 5)], [{**item, "evidence": " "}], "EPSG:32615")
    both = SlotSurvey([box(1, 1, 2, 2), box(2, 1, 3, 2)], [item, item], "EPSG:32615")
    with pytest.raises(ValueError, match="Ambiguous"):
        both.lookup([[2, 1.5]])


def test_slot_survey_rejects_malformed_geojson_as_input_errors(tmp_path):
    import json

    from goldflow.particles.slots import SlotSurvey

    file = tmp_path / "malformed.geojson"
    fc = {"type": "FeatureCollection"}
    item = {"type": "Feature", "geometry": {"type": "Polygon"}}
    for record in (
        [],
        fc,
        {**fc, "features": [], "crs": {"type": "name"}},
        {**fc, "features": [None]},
        {**fc, "features": [item]},
        {**fc, "features": [{**item, "properties": {}}]},
    ):
        file.write_text(json.dumps(record))
        with pytest.raises(ValueError):
            SlotSurvey.read(file, "EPSG:32615")


@pytest.mark.parametrize("linear", [False, True])
def test_mapped_lip_resists_pickup_only_inside_its_footprint(linear):
    """Identical wet triangles, but only the surveyed part of a triangle offers shelter."""
    from shapely.geometry import Polygon

    from goldflow.particles import critical_shear
    from goldflow.particles.slots import SlotSurvey

    mesh, active, h, hu, hv = channel()
    inlet = ORIGIN + CROSS * WIDTH / 2
    net = DrainageNetwork(
        inlet[None, :],
        (inlet + ALONG * LENGTH)[None, :],
        np.array([-1]),
        np.array([0.01]),
        np.array([WIDTH]),
        np.array([N]),
        np.ones(1),
        np.zeros(1),
    )
    p = ParticleConfig(count=200, diameters_mm=[0.1], release_window_s=0)
    bed = BedParameters(
        host_d50_m=0.064, open_fraction=0, layers=1, exchange=False, contact_factor=1e-12
    )
    survey = SlotSurvey(
        [
            Polygon(
                [ORIGIN + x * ALONG + y * CROSS for x, y in ((0, 0), (4, 0), (4, 1.65), (0, 1.65))]
            )
        ],
        [
            {
                "opening_fraction": 1,
                "aperture_m": 0.05,
                "depth_m": 0.01,
                "shear_fraction": 0.1,
                "mantle_m": 0,
                "evidence": "Hypothetical patch in test flume",
            }
        ],
        "EPSG:32615",
    )
    level = critical_shear(0.0001, p.density_kg_m3)
    steps = [
        prepare_step(
            mesh, active, h, hu, hv, np.full_like(h, k * level), Q, p, linear_stress=linear
        )
        for k in (5, 0.5, 5, 20)
    ]
    run = track(
        mesh,
        ORIGIN,
        np.zeros_like(h, int),
        net,
        steps,
        [0.8, 200, 3600, 3600],
        p,
        bed,
        54,
        scour_shear_pa=np.zeros((4, 1)),
        slot_survey=survey,
        mesh_crs="EPSG:32615",
    )
    t = run.trace
    inside = survey.lookup(run.xy[1]) > 0
    assert inside.sum() > 30 and (~inside).sum() > 30
    assert t.rock[1].sum() >= inside.sum() - 4
    assert not t.rock[1, ~inside].any()
    assert_array_equal(t.rock[1], t.rock[2])
    assert_array_equal(t.states[2, ~t.rock[2]], State.EXITED)
    assert_array_equal(t.states[3], State.EXITED)
    assert_array_equal(t.captures - t.escapes, t.rock)
    assert_array_equal(t.remobilizations[-1], 1)
    assert_allclose(t.distance_m[-1], LENGTH, atol=1e-9)
