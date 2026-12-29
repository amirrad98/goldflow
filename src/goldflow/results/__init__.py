"""Separate report presentation data from the source-controlled viewer. Standard library only."""

import gzip
import hashlib
import json
import re
import shutil
from html.parser import HTMLParser
from pathlib import Path

HERE = Path(__file__).parent
FORMAT = "goldflow-results"
VERSION = 1


def catalogue():
    return json.loads((HERE / "viewers.json").read_text(encoding="utf-8"))


class ReportHTML(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=False)
        self.scripts = []
        self.links = []
        self.current = None

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if tag == "script":
            self.current = [attrs.get("id"), ""]
        if tag == "a" and attrs.get("href"):
            self.links.append(attrs["href"])

    def handle_data(self, data):
        if self.current is not None:
            self.current[1] += data

    def handle_endtag(self, tag):
        if tag == "script" and self.current is not None:
            self.scripts.append(self.current)
            self.current = None


def validate_payload(data, spec):
    if not isinstance(data, dict) or any(k not in data for k in spec["required"]):
        raise ValueError(f"Incomplete {spec['filename']} display data")
    return data


def extract_payload(html, spec):
    """Read JSON only; never evaluate scripts from an imported result."""
    parser = ReportHTML()
    parser.feed(html)
    for identity, script in parser.scripts:
        if spec["variable"] is None:
            if identity != "payload":
                continue
            data = json.loads(script)
        else:
            match = re.search(r"\bconst\s+" + spec["variable"] + r"\s*=\s*", script)
            if match is None:
                continue
            data, _ = json.JSONDecoder().raw_decode(script[match.end() :].lstrip())
        validate_payload(data, spec)
        # Reject non-finite numbers, including the nonstandard NaN accepted by json.loads.
        json.dumps(data, allow_nan=False)
        return data
    raise ValueError(f"No display payload found in {spec['filename']}")


def compiled_viewers(source):
    """Reuse the canonical templates and scripts, rather than a second implementation."""
    source = Path(source).resolve()
    viewers = catalogue()
    for spec in viewers:
        html = (source / spec["template"]).read_text(encoding="utf-8")
        for marker, path in spec["scripts"].items():
            if marker not in html:
                raise ValueError(f"Missing {marker} in {spec['template']}")
            html = html.replace(marker, (source / path).read_text(encoding="utf-8"))
        if html.count(spec["marker"]) != 1:
            raise ValueError(f"Expected one data marker in {spec['template']}")
        spec["html"] = html
    return viewers


def empty_destination(output):
    output = Path(output).resolve()
    if output.exists() and (not output.is_dir() or any(output.iterdir())):
        raise ValueError(f"Choose an empty destination: {output}")
    output.mkdir(parents=True, exist_ok=True)
    return output


def build_site(source, output):
    """Build one portable HTML file, with all viewer code and no result payloads."""
    viewers = compiled_viewers(source)
    web = HERE / "web"
    html = (web / "index.html").read_text(encoding="utf-8")
    html = html.replace("/*STYLE*/", (web / "style.css").read_text(encoding="utf-8"))
    html = html.replace(
        "/*CATALOG*/", json.dumps(viewers, ensure_ascii=False).replace("<", r"\u003c")
    )
    html = html.replace("/*APP*/", (web / "app.js").read_text(encoding="utf-8"))
    output = empty_destination(output)
    (output / "index.html").write_text(html, encoding="utf-8")
    (output / ".nojekyll").touch()
    return output / "index.html"


def pack_results(source, output, attachments=False):
    """Extract existing display payloads without opening raw data or running any model.

    section.html is a self-contained Plotly companion. Other report attachments are opt-in.
    Original HTML is accepted by the website too; packing primarily reduces sharing size.
    """
    source, output = Path(source).resolve(), Path(output).resolve()
    if not source.is_dir():
        raise ValueError(f"Results directory does not exist: {source}")
    if source == output or source in output.parents or output in source.parents:
        raise ValueError("Keep the bundle destination separate from its input directory")
    specs = {s["filename"]: s for s in catalogue()}
    reports = sorted(p for p in source.rglob("*.html") if p.name in specs)
    if not reports:
        raise ValueError("No completed GoldFlow HTML reports found in the input directory")
    output = empty_destination(output)
    manifest = {"format": FORMAT, "version": VERSION, "views": [], "assets": []}
    companions = set()
    try:
        for path in reports:
            if not path.resolve().is_relative_to(source):
                raise ValueError(f"Report points outside results directory: {path}")
            spec = specs[path.name]
            html = path.read_text(encoding="utf-8")
            data = extract_payload(html, spec)
            relative = path.relative_to(source)
            payload = relative.with_suffix(".json.gz")
            dest = output / payload
            dest.parent.mkdir(parents=True, exist_ok=True)
            raw = json.dumps(data, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
            dest.write_bytes(gzip.compress(raw.encode("utf-8"), mtime=0))
            manifest["views"].append(
                {
                    "viewer": spec["id"],
                    "path": relative.as_posix(),
                    "payload": payload.as_posix(),
                    "title": spec["title"],
                    "source_sha256": hashlib.sha256(html.encode("utf-8")).hexdigest(),
                }
            )
            section = path.parent / "section.html"
            if section.is_file():
                companions.add(section)
            if attachments:
                companions.update(
                    p
                    for p in path.parent.iterdir()
                    if p.suffix.lower() in {".png", ".jpg", ".pdf", ".mp4", ".kmz", ".gpkg"}
                )
                parser = ReportHTML()
                parser.feed(html)
                for link in parser.links:
                    candidate = path.parent / link.split("#")[0]
                    if candidate.suffix.lower() in {".csv", ".geojson"}:
                        companions.add(candidate)
        for path in sorted(companions):
            if not path.is_file() or not path.resolve().is_relative_to(source):
                continue
            relative = path.relative_to(source)
            dest = output / relative
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, dest)
            manifest["assets"].append({"path": relative.as_posix(), "file": relative.as_posix()})
        (output / "goldflow-results.json").write_text(
            json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
        )
    except Exception:
        # The destination was empty on entry; never leave a misleading half-bundle.
        shutil.rmtree(output)
        raise
    return manifest
