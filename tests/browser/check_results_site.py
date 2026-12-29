"""Check the portable website against completed local reports. Requires Playwright and Chrome.

python tests/browser/check_results_site.py --site dist/website/index.html --results dist/results
"""

import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from playwright.sync_api import sync_playwright


def check(site, results, screenshots):
    screenshots.mkdir(parents=True, exist_ok=True)
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel="chrome", headless=True)
        context = browser.new_context(viewport={"width": 1440, "height": 1000})
        page = context.new_page()
        errors, network = [], []
        page.on("pageerror", lambda error: errors.append(str(error)))
        page.on("request", lambda req: network.append((req.method, req.url)))
        page.goto(site.resolve().as_uri())
        context.set_offline(True)
        page.screenshot(path=str(screenshots / "library-desktop.png"))
        page.locator("#folder").set_input_files(str(results.resolve()))
        page.wait_for_function("views.length > 0")
        imported = page.evaluate("views.map(v => ({...v}))")
        frame = page.frame_locator("#report")
        verified = []
        for i, view in enumerate(imported):
            page.locator(".view-card").nth(i).click()
            page.wait_for_function(
                "path => document.querySelector('#active-path').textContent === path",
                arg=view["path"],
            )
            page.wait_for_function(
                "document.querySelector('#notice').textContent.startsWith('Viewing local')"
            )
            frame.locator("canvas").first.wait_for()
            page.locator("#expand").click()
            if view["viewer"] == "survey":
                frame.locator("html[data-ready=true]").wait_for()
                counts = frame.locator("html").evaluate("() => [number(8), number(18)]")
                for tab in ("sections", "checks", "paths", "field", "replay"):
                    frame.locator(f'.tabs button[data-view="{tab}"]').click()
                    assert frame.locator("#" + tab).is_visible(), tab
                frame.locator("#day").fill("35")
                frame.locator("#day").dispatch_event("input")
                assert "Day 35" in frame.locator("#stamp").inner_text()
                assert all(n > 0 for n in counts)
            elif view["viewer"] == "persistence":
                for tab in ("water", "unc", "rock", "stay"):
                    frame.locator(f'button[data-tab="{tab}"]').click()
            elif view["viewer"] == "paths":
                frame.locator("#single").click()
                assert frame.locator("#examples").is_visible()
                frame.locator("#go").click()
                frame.locator("#go").click()
            elif view["viewer"] == "experiment":
                companion = str(Path(view["path"]).with_name("section.html"))
                if page.evaluate("path => assets.has(path)", companion):
                    frame.locator("#section").click()
                    page.wait_for_function(
                        "document.querySelector('#active-title').textContent === 'section.html'"
                    )
                    frame.locator(".plotly-graph-div").wait_for()
            assert not page.locator("#notice.error").count(), page.locator("#notice").inner_text()
            page.locator("#expand").click()
            verified.append(view["path"])

        # Original completed HTML remains a supported import format.
        original = results.parent.parent / "outputs/wingdam_surveys/Survey.html"
        if original.is_file():
            page.locator("#files").set_input_files(str(original.resolve()))
            page.wait_for_function("views.length === 1")
            page.locator(".view-card").click()
            frame.locator("html[data-ready=true]").wait_for()

        # An incomplete handoff must clear previous data and explain the missing file.
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "goldflow-results.json").write_text(
                json.dumps(
                    {
                        "format": "goldflow-results",
                        "version": 1,
                        "assets": [],
                        "views": [
                            {"viewer": "survey", "path": "Survey.html", "payload": "absent.gz"}
                        ],
                    }
                )
            )
            page.locator("#folder").set_input_files(str(root))
            page.wait_for_function(
                "document.querySelector('#notice').textContent.includes('Missing result file')"
            )
            assert not page.locator("#workspace").is_visible()
            assert not page.locator(".view-card:not(:disabled)").count()

        page.evaluate("clearFiles()")
        page.set_viewport_size({"width": 390, "height": 844})
        page.evaluate("window.scrollTo(0, 0)")
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        page.screenshot(path=str(screenshots / "library-mobile.png"))
        assert not errors, errors
        assert not [r for r in network if r[1].startswith(("http:", "https:"))], network
        browser.close()
        return verified


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--site", type=Path, required=True)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--screenshots", type=Path, default=Path("output/playwright"))
    args = parser.parse_args()
    print(
        json.dumps(
            {"verified": check(args.site, args.results, args.screenshots), "offline": True},
            indent=2,
        )
    )
