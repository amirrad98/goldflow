"""Verify study source files, optionally retrieving absent files into a local cache."""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import tempfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def digest(path):
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def payload_digest(path):
    """Feature response hash ignoring transport metadata and response time."""
    data = json.loads(path.read_text())
    for key in ("timeStamp", "links"):
        data.pop(key, None)
    features = data.get("features", [])
    # ECCC can return the exact same daily records in different orders.
    # Retain duplicate rows, coordinates, flags and the full measurement payload.
    if features and all(
        "DISCHARGE" in f["properties"]
        and "STATION_NUMBER" in f["properties"]
        and "DATE" in f["properties"]
        for f in features
    ):
        features.sort(key=lambda f: (f["properties"]["STATION_NUMBER"], f["properties"]["DATE"]))
    # This WFS view emits new request-specific IDs each time. Keep the stable
    # BEDROCK_UNIT_ID and every recorded property and polygon coordinate.
    for feature in features:
        if "BEDROCK_UNIT_ID" in feature["properties"] and str(feature.get("id", "")).startswith(
            "WHSE_MINERAL_TENURE.GEOL_BEDROCK_UNIT_POLY_SVW.fid-"
        ):
            del feature["id"]
    payload = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(payload).hexdigest()


def matches(entry, path):
    if digest(path) == entry["sha256"]:
        return True
    if "payload_sha256" in entry:
        try:
            if payload_digest(path) == entry["payload_sha256"]:
                print(path.name, "matches recorded payload, response metadata differ")
                return True
        except (UnicodeError, ValueError):
            pass
    return False


def fetch(entry, dest):
    if not entry["url"].startswith("https://"):
        raise ValueError("Use HTTPS source URLs")
    print(f"Fetching {dest.name} ({entry['bytes'] / 1e6:.1f} MB)", flush=True)
    request = urllib.request.Request(
        entry["url"], headers={"User-Agent": "GoldFlow/0.1.0 (Wingdam study)"}
    )
    # Stage first so an interrupted download cannot become a valid cached observation.
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp) / dest.name
        # Use the system HTTPS client and certificate store if available.
        curl = shutil.which("curl")
        if curl:
            subprocess.run(
                [
                    curl,
                    "--disable",
                    "--fail",
                    "--location",
                    "--silent",
                    "--show-error",
                    "--proto",
                    "=https",
                    "--proto-redir",
                    "=https",
                    "--retry",
                    "2",
                    "--max-time",
                    "600",
                    "--output",
                    str(stage),
                    "--",
                    entry["url"],
                ],
                check=True,
            )
        else:
            with urllib.request.urlopen(request, timeout=600) as src, stage.open("wb") as target:
                shutil.copyfileobj(src, target)
        if not matches(entry, stage):
            changed = dest.with_name(dest.name + ".changed")
            if not changed.exists():
                stage.rename(changed)
            raise ValueError(
                f"{dest.name} differs from the archived version. Review the .changed file before reprocessing."
            )
        stage.rename(dest)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--download",
        action="store_true",
        help="Retrieve missing source files, including large point clouds",
    )
    parser.add_argument(
        "--all", action="store_true", help="Include ancillary material and catalogue searches"
    )
    parser.add_argument(
        "--derived", action="store_true", help="Verify prepared inputs only, offline"
    )
    args = parser.parse_args()
    manifest = json.loads((ROOT / "sources.json").read_text())
    if args.derived and args.download:
        parser.error("--derived is offline")
    folder = ROOT / ("derived" if args.derived else "raw")
    items = manifest["derived" if args.derived else "sources"]
    if args.download:
        folder.mkdir(exist_ok=True)
    failures = []
    count = 0
    for entry in items:
        if not args.derived and not args.all and entry["use"] != "preparation":
            continue
        name = entry["file"]
        if Path(name).name != name:
            raise ValueError("Expected base filename")
        path = folder / name
        if args.download and not path.exists():
            try:
                fetch(entry, path)
            except (OSError, ValueError, subprocess.CalledProcessError) as exc:
                print(exc)
                failures.append(name)
                continue
        if not path.is_file() or not matches(entry, path):
            failures.append(name)
        else:
            count += 1
    print(f"Verified {count} files in {folder.name}")
    if failures:
        raise SystemExit("Missing or changed files: " + ", ".join(failures))


if __name__ == "__main__":
    main()
