"""Check the standalone survey viewer against unrounded scientific exports in local Chrome."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from playwright.sync_api import sync_playwright

STUDY = Path(__file__).resolve().parents[1]
root = STUDY.parents[1] / "outputs/wingdam_surveys/runs"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("html", nargs="?", type=Path, default=root.parent / "Survey.html")
args = parser.parse_args()
source = args.html.resolve()
folder = STUDY / "tmp/fielddata"
folder.mkdir(parents=True, exist_ok=True)


def shoot(name, full=False):
    p.wait_for_timeout(150)
    p.evaluate("window.scrollTo(0,0)")
    assert p.evaluate("document.body.scrollWidth<=innerWidth"), (
        name,
        p.evaluate("[document.body.scrollWidth,innerWidth]"),
    )
    p.screenshot(path=folder / (name + ".png"), full_page=full)


def click_view(name):
    p.click('.tabs button[data-view="' + name + '"]')


def change(selector, k):
    p.locator(selector).evaluate("(el,k)=>{el.value=k;el.dispatchEvent(new Event('input'))}", k)


with sync_playwright() as pw:
    browser = pw.chromium.launch(channel="chrome", headless=True, args=["--disable-gpu"])
    p = browser.new_page(viewport={"width": 1370, "height": 970})
    errors = []
    p.on("pageerror", lambda e: errors.append(str(e)))
    p.on("console", lambda m: errors.append(m.text) if m.type == "error" else None)
    p.goto(source.as_uri())
    p.wait_for_timeout(280)
    assert not errors, errors
    p.wait_for_function("document.documentElement.dataset.ready==='true'", timeout=30000)
    print("maps", p.locator("#maps").inner_text(), flush=True)
    shoot("atlas", True)
    assert p.locator("#sizes button").count() == 6
    assert p.is_visible("#zone8 .halfstats")
    p.uncheck("#showHalves")
    assert not p.is_visible("#zone8 .halfstats") and not p.is_visible("#halfGuide")
    p.check("#showHalves")
    assert p.is_visible("#zone18 .halfstats")
    span = p.evaluate("G.length") / 20
    preview = p.evaluate("DATA.preview")
    if not preview:
        assert p.evaluate("key()") == "chronological_linear"
    for case in (
        ["combined"]
        if preview
        else ["combined", "relief", "aligned1938", "aligned1940", "chronological"]
    ):
        p.select_option("#surface", case)
        for method in ["linear", "reach", "cell"]:
            p.select_option("#method", method)
            f = (root if case != "chronological" else root.parent / "sequence") / case / method
            with np.load(f / "residents.npz") as d:
                pop = pd.DataFrame(dict(d))
            for i, mm in enumerate([None, 0.05, 0.1, 0.5, 1, 3]):
                p.locator("#sizes button").nth(i).click()
                residents = pop if i == 0 else pop[pop.diameter_mm == mm]
                for day in [2, 3, 17, 20, 35, 70, 105]:
                    change("#day", day)
                    assert p.locator("#stamp").inner_text().startswith("Day " + str(day))
                    got = p.evaluate("Array.from({length:20},(_,i)=>number(i+1))")
                    expect = (
                        residents[
                            (residents.first_restart_day == 0) | (residents.first_restart_day > day)
                        ]
                        .groupby("zone")
                        .size()
                        .reindex(range(1, 21), fill_value=0)
                        .tolist()
                    )
                    assert got == expect, (method, case, day, mm, got, expect)
                    assert p.evaluate("qindex()") >= 0
                    if day in (2, 35, 70, 105):
                        counts = p.evaluate("focus.map(z=>halfCounts(z))")
                        for z, bins in zip((8, 18), counts, strict=True):
                            stops = residents[residents.zone.eq(z)]
                            upstream = stops.station_m.lt((z - 0.5) * span)
                            for side, group in zip(bins, (upstream, ~upstream), strict=True):
                                restart = stops.first_restart_day[group]
                                assert side["start"] == len(restart)
                                assert side["held"] == (restart.eq(0) | restart.gt(day)).sum()
    if not preview:
        joined = pd.read_csv(root.parent / "flow/aligned_gauge.csv", keep_default_na=False)
        p.select_option("#method", "linear")
        p.locator("#sizes button").first.click()
        for day in (2, 35, 36, 55, 70, 71, 90, 105):
            change("#day", day)
            data = joined.iloc[day - 1]
            assert p.evaluate("G.q[windowScene()][qindex()]") == data.q_m3_s
            assert data.date in p.inner_text("#date") and "repeated" not in p.inner_text("#date")
        shared = pd.read_csv(root.parent / "sequence/intersection.csv").set_index("zone")
        for z in (8, 18):
            assert p.evaluate(f"commonToAll({z})") == shared.at[z, "in_all_five"]
        assert p.is_visible("#keyFewer")
        shoot("mixedYears", True)
        assert p.is_visible("#crossControls")
        split = pd.read_csv(root.parent / "crossed/halves.csv").query("shift_m==0")
        for terrain in ["terrain", "profile"]:
            p.select_option("#bedShape", terrain)
            for gravel in ["combined", "fines", "mobile"]:
                p.select_option("#bedContact", gravel)
                slug = terrain + "_" + gravel
                change("#day", 105)
                for r in split[split.treatment == slug].itertuples():
                    stats = p.evaluate(f"halfCounts({r.zone})")
                    assert [k["held"] for k in stats] == [r.held_upstream_n, r.held_downstream_n]
                    assert [k["start"] for k in stats] == [r.day2_upstream_n, r.day2_downstream_n]
                    for i, share in enumerate([r.upstream_pct, r.downstream_pct]):
                        cell = f"#zone{r.zone} .halfstats tbody tr:nth-child({i + 1}) td:last-child"
                        assert p.inner_text(cell) == f"{share:.1f}%"
                if terrain == "terrain" and gravel == "combined":
                    continue
                f = root.parent / "crossed" / slug
                with np.load(f / "residents.npz") as d:
                    sample = pd.DataFrame(dict(d))
                assert p.evaluate("key()") == slug + "_linear"
                assert not p.is_visible("#keyFewer")
                # Compare all 104 days, 20 zones and 5 size classes to the member records.
                raw = p.evaluate("Array.from(counts[key()])")
                hist = np.zeros((20, 5, 104), dtype=int)
                last = sample.first_restart_day.replace(0, 106) - 1
                size = np.searchsorted([0.05, 0.1, 0.5, 1, 3], sample.diameter_mm)
                np.add.at(hist, (sample.zone - 1, size, last - 2), 1)
                np.testing.assert_array_equal(
                    raw, hist[:, :, ::-1].cumsum(axis=2)[:, :, ::-1].ravel()
                )
                for day in [2, 20, 35, 36, 55, 70, 71, 90, 105]:
                    change("#day", day)
                    assert p.evaluate("G.q[windowScene()][qindex()]") == joined.iloc[day - 1].q_m3_s
                    assert p.evaluate("profileRun()") == (terrain == "profile")
                    np.testing.assert_array_equal(
                        p.evaluate("[number(8), number(18)]"),
                        hist[[7, 17], :, day - 2 :].sum(axis=(1, 2)),
                    )
        shoot("crossBed", True)
        assert not p.is_visible("#gate")
        p.select_option("#bedContact", "combined")
        for terrain in ("terrain", "profile"):
            p.select_option("#bedShape", terrain)
            for access in ("0", "25", "50", "75"):
                p.select_option("#gate", access)
                slug = terrain + "_" + access
                assert p.evaluate("key()") == slug + "_linear"
                with np.load(root.parent / "access" / slug / "residents.npz") as d:
                    sample = pd.DataFrame(dict(d))
                last = sample.first_restart_day.replace(0, 106) - 1
                size = np.searchsorted([0.05, 0.1, 0.5, 1, 3], sample.diameter_mm)
                hist = np.zeros((20, 5, 104), dtype=int)
                np.add.at(hist, (sample.zone - 1, size, last - 2), 1)
                np.testing.assert_array_equal(
                    p.evaluate("Array.from(counts[key()])"),
                    hist[:, :, ::-1].cumsum(axis=2)[:, :, ::-1].ravel(),
                )
                for day in (2, 35, 70, 105):
                    change("#day", day)
                    assert "NaN" not in p.inner_text("#maps")
                    for z in (8, 18):
                        group = sample[sample.zone.eq(z)]
                        stop = group.first_restart_day.eq(0) | group.first_restart_day.gt(day)
                        bins = p.evaluate(f"halfCounts({z})")
                        assert sum(k["start"] for k in bins) == len(group)
                        assert sum(k["held"] for k in bins) == stop.sum()
        p.select_option("#gate", "25")
        shoot("lowAccess", True)
        p.select_option("#bedContact", "mobile")
        assert p.evaluate("key()") == "profile_mobile_linear" and not p.is_visible("#gate")
        for px in [330, 390, 752, 884, 1040]:
            p.set_viewport_size({"width": px, "height": 910})
            assert p.evaluate("document.body.scrollWidth<=innerWidth")
            assert p.evaluate(
                "Array.from(document.querySelectorAll('.halfstats')).every(t=>t.scrollWidth<=t.parentElement.clientWidth+1)"
            )
            if px == 390:
                shoot("mobileCross", True)
        p.set_viewport_size({"width": 1370, "height": 970})
        for fragment, expected_key in [
            ("access", "terrain_25_linear"),
            ("sequence", "chronological_linear"),
            ("beds", "profile_mobile_linear"),
        ]:
            p.goto(source.as_uri() + "#" + fragment)
            p.wait_for_function("key()==='" + expected_key + "'")
            assert p.evaluate("state.day") == 105
        p.select_option("#bedShape", "terrain")
        p.select_option("#bedContact", "combined")
    p.select_option("#surface", "combined")
    p.select_option("#method", "linear")
    p.locator("#sizes button").first.click()
    p.click("#play")
    p.wait_for_timeout(570)
    p.click("#play")
    assert 2 < int(p.input_value("#day")) < 105
    p.click('button[data-layer="shear"]')
    p.click("#showLost")
    change("#day", 20)
    shoot("atlasCrest")
    p.locator("#zone8 canvas").press("ArrowRight")
    assert "ID" in p.inner_text("#zone8 .mapnote")
    p.click("button[data-metric='ratio']")
    p.locator("#rankBars").press("ArrowRight")
    click_view("paths")
    p.click("#action")
    p.wait_for_timeout(630)
    p.click("#action")
    assert int(p.input_value("#progress")) > 0
    change("#progress", 4825)
    shoot("atlasMotion")
    p.click("#rewind")
    assert p.input_value("#progress") == "0"
    opts = p.locator("#pathSelect option").evaluate_all("opts=>opts.map(o=>o.value)")
    assert len(opts) == 20
    for value in opts:
        p.select_option("#pathSelect", value)
        change("#progress", 10000)
        assert p.inner_text("#trackTitle") == "End of movement"
        assert p.evaluate("Math.abs(journey.track.duration-journey.track.total)") < 1e-4
        assert p.evaluate("Math.abs(journey.track.distance-journey.track.dist.at(-1))") < 0.03
    click_view("checks")
    shoot("atlasCases")
    for m in ["cell", "linear", "reach"]:
        p.select_option("#scenarioMethod", m)
        for d in ["105", "28"]:
            p.select_option("#compareWindow", d)
            n = p.locator("#caseTable tbody tr").count()
            if not preview:
                assert n == 26 + (m == "reach") + 2 * (d == "28"), (m, d, n)
    if not preview:
        expected = pd.read_csv(root.parent / "june1987/arrival.csv")
        expected = expected[expected.zone.isin([8, 18])]
        assert p.locator("#arrivalTable tbody tr").count() == 6
        for day in [37, 72, 107]:
            p.select_option("#arrivalEnd", str(day))
            actual = p.evaluate("DATA.arrival")
            pd.testing.assert_frame_equal(
                pd.DataFrame(actual),
                expected[list(actual[0])].reset_index(drop=True),
                check_dtype=False,
            )
            for i in range(6):
                row = p.locator("#arrivalTable tbody tr").nth(i)
                for j in range(2):
                    cell = row.locator("td").nth(2 + 2 * j)
                    val = float(cell.inner_text().split("/")[0].replace(",", ""))
                    assert abs(val - actual[2 * i + j]["d" + str(day)]) <= 0.00500001
        shoot("releases", True)
    if p.evaluate("!!DATA.sections"):
        click_view("sections")
        shoot("sections", True)
        x = p.evaluate("DATA.sections")
        assert len(x["profiles"]) == 24 and len(x["flows"]) == 84
        assert p.locator("#sliceSite option").count() == 24
        assert p.locator("#sliceFlow option").count() == 84
        expected = pd.read_csv(root.parent / "observations/bank_sections.csv").set_index(
            ["zone", "section", "surface", "q_m3_s"]
        )
        for i, profile in enumerate(x["profiles"]):
            for bed in ["area", "relief"]:
                full = expected.loc[
                    [(profile["zone"], profile["section"], bed, f["q"]) for f in x["flows"]]
                ]
                for col, tab in [
                    ("overlap", "jaccard_pct"),
                    ("max", "max_depth_m"),
                    ("total", "total_width_m"),
                    ("continuous", "continuous_width_m"),
                ]:
                    np.testing.assert_allclose(
                        profile[bed][col], full[tab].fillna(0), rtol=0, atol=1e-6
                    )
            assert (profile["section"] < 7) == (profile["optical_span_m"] is None)
            np.testing.assert_allclose(profile["bank_span_m"], full.bank_span_m)
            p.select_option("#sliceSite", str(i))
            assert "Section " + str(int(profile["section"])) in p.inner_text("#sliceName")
        p.click("#slicePeak")
        assert "49.30" in p.locator("#sliceFlow option:checked").inner_text()
        p.select_option("#sliceBed", "relief")
        p.locator("#slicePlot").press("ArrowRight")
        assert "Offset 0.5 m" in p.inner_text("#sliceInfo")
        shoot("sectionHigh", True)
        p.click("#sliceZoom")
        assert p.get_attribute("#sliceZoom", "aria-pressed") == "true"
        shoot("sectionZoom", True)
        p.click("#slicePeak")
        assert "0.510" in p.locator("#sliceFlow option:checked").inner_text()
        for width in [390, 884, 330, 752, 1040]:
            p.set_viewport_size({"width": width, "height": 875})
            if width == 390:
                shoot("narrowsections", True)
            else:
                assert p.evaluate("document.body.scrollWidth<=innerWidth"), width
        p.set_viewport_size({"width": 1370, "height": 970})
        print("24 profiles and 4,032 model/width combinations passed", flush=True)
    click_view("field")
    if not preview:
        assert p.locator("#plates button").count() == 19
    for b in p.locator("#plates button").all():
        b.click()
        p.wait_for_function(
            "document.querySelector('#evidencePlate').complete && document.querySelector('#evidencePlate').naturalWidth>50"
        )
    if not preview:
        for plate in ["Quarters", "Beds", "Access", "Scales", "Banks", "Evidence"]:
            p.goto(source.as_uri() + "#field-" + plate.lower())
            p.wait_for_function(
                "key=>document.querySelector('#plates [aria-pressed=true]').dataset.plate===key && !document.querySelector('#field').hidden",
                arg=plate,
            )
    shoot("atlasEvidence")
    for width in [390, 884, 330, 752, 1040]:
        p.set_viewport_size({"width": width, "height": 875})
        for name in ["replay", "checks", "field", "paths"]:
            click_view(name)
            if width == 390:
                shoot("narrow" + name, True)
            else:
                assert p.evaluate("document.body.scrollWidth<=innerWidth"), (
                    width,
                    name,
                    p.evaluate("document.body.scrollWidth"),
                )
    assert not errors, errors
    print("all counts and controls passed")
    browser.close()
