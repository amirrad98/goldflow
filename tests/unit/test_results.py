"""Presentation exports preserve values without depending on scientific input archives."""

import gzip
import json
from pathlib import Path

import pytest

from goldflow.results import build_site, catalogue, compiled_viewers, extract_payload, pack_results

ROOT = Path(__file__).resolve().parents[2]


def payload(spec):
    return {**{key: [] for key in spec["required"]}, "label": 'A </script> & $& "quoted" result'}


def report(spec, data):
    raw = json.dumps(data).replace("<", r"\u003c")
    if spec["variable"]:
        return f"<html><script>const {spec['variable']} = {raw}; let x = 1;</script></html>"
    return f'<html><script id="payload" type="application/json">{raw}</script></html>'


@pytest.mark.parametrize("spec", catalogue(), ids=lambda s: s["id"])
def test_extract_every_viewer_without_executing_scripts(spec):
    data = payload(spec)
    assert extract_payload(report(spec, data), spec) == data
    with pytest.raises((ValueError, json.JSONDecodeError)):
        extract_payload(report(spec, {}), spec)


def test_bundle_roundtrip_and_companion_scope(tmp_path):
    source = tmp_path / "outputs"
    run = source / "experiment"
    run.mkdir(parents=True)
    spec = catalogue()[-1]
    data = payload(spec)
    (run / "viewer.html").write_text(report(spec, data))
    (run / "section.html").write_text("<html>Cross-section</html>")
    (run / "report.pdf").write_bytes(b"PDF")
    (run / "trajectories.npz").write_bytes(b"unneeded scientific archive")
    (run / "raw.tif").write_bytes(b"unneeded terrain")
    output = tmp_path / "bundle"
    manifest = pack_results(source, output)
    view = manifest["views"][0]
    assert json.loads(gzip.decompress((output / view["payload"]).read_bytes())) == data
    assert {p.relative_to(output).as_posix() for p in output.rglob("*") if p.is_file()} == {
        "goldflow-results.json",
        "experiment/viewer.json.gz",
        "experiment/section.html",
    }
    assert manifest["assets"][0]["path"] == "experiment/section.html"
    extra = tmp_path / "with-attachments"
    pack_results(source, extra, attachments=True)
    assert (extra / "experiment/report.pdf").is_file()
    assert not (extra / "experiment/trajectories.npz").exists()
    assert not (extra / "experiment/raw.tif").exists()
    with pytest.raises(ValueError, match="empty destination"):
        pack_results(source, output)
    assert (output / view["payload"]).is_file()


def test_reject_incomplete_or_unsafe_bundle_inputs(tmp_path):
    source = tmp_path / "outputs"
    source.mkdir()
    output = tmp_path / "bundle"
    with pytest.raises(ValueError, match="No completed"):
        pack_results(source, output)
    (source / "Survey.html").write_text("<html>unfinished</html>")
    with pytest.raises(ValueError, match="No display payload"):
        pack_results(source, output)
    assert not output.exists()
    with pytest.raises(ValueError, match="separate"):
        pack_results(source, source / "bundle")
    (source / "Survey.html").unlink()
    other = tmp_path / "external.html"
    other.write_text(report(catalogue()[0], payload(catalogue()[0])))
    (source / "Survey.html").symlink_to(other)
    with pytest.raises(ValueError, match="outside"):
        pack_results(source, output)


def test_website_uses_canonical_templates_and_contains_no_result_payload(tmp_path):
    viewers = compiled_viewers(ROOT)
    assert len(viewers) == 5
    for spec in viewers:
        assert spec["html"].count(spec["marker"]) == 1
        for marker in spec["scripts"]:
            assert marker not in spec["html"]
    index = build_site(ROOT, tmp_path / "site")
    html = index.read_text()
    assert "Choose results folder" in html
    assert "/*CATALOG*/" not in html and "/*APP*/" not in html
    assert index.stat().st_size < 500_000
    assert {p.name for p in index.parent.iterdir()} == {"index.html", ".nojekyll"}
