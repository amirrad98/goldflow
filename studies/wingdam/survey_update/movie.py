"""Encode an offline narrated-by-captions walkthrough from Survey.html. Requires Chrome."""

import argparse
import subprocess
from base64 import b64decode
from pathlib import Path

from imageio_ffmpeg import get_ffmpeg_exe
from playwright.sync_api import sync_playwright

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[2] / "outputs/wingdam_surveys"
FPS = 20


def timeline():
    yield "intro", 0, 110
    for i in range(241):
        yield "travel", i / 240, 1 if i < 240 else 32
    for d in range(2, 106):
        yield "time", d, {2: 56, 20: 22, 35: 20, 55: 20, 70: 20, 90: 20, 105: 82}.get(d, 4)
    yield "end", 0, 158
    for d in range(2, 106):
        yield "calendar", d, {2: 66, 20: 20, 35: 20, 55: 30, 70: 16, 90: 20, 105: 68}.get(d, 3)
    yield "five", 0, 166
    yield "gravel", 0, 199
    yield "halves", 0, 203
    yield "access", 0, 202
    yield "banks", 0, 186


def encode(page, frames):
    path = OUT / "Replay.mp4"
    ffmpeg = get_ffmpeg_exe()
    args = [
        ffmpeg,
        "-loglevel",
        "error",
        "-y",
        "-f",
        "image2pipe",
        "-framerate",
        str(FPS),
        "-vcodec",
        "mjpeg",
        "-threads",
        "1",
        "-i",
        "pipe:0",
        "-an",
        "-c:v",
        "libx264",
        "-threads",
        "2",
        "-crf",
        "16",
        "-preset",
        "fast",
        "-pix_fmt",
        "yuv420p",
        "-movflags",
        "+faststart",
        str(path),
    ]
    with subprocess.Popen(args, stdin=subprocess.PIPE) as proc:
        n = 0
        for scene, step, copies in timeline():
            image = frames(scene, step)
            for _ in range(copies):
                proc.stdin.write(image)
            n += copies
            if scene in ("intro", "end", "five", "gravel", "halves", "access", "banks") or (
                scene in ("time", "calendar") and step % 35 == 0
            ):
                print(scene, step, n, flush=True)
        proc.stdin.close()
        if proc.wait() != 0:
            raise RuntimeError("Movie encoding failed")
    # Decode the complete file and verify the expected number of frames.
    res = subprocess.run(
        [
            ffmpeg,
            "-v",
            "error",
            "-threads",
            "2",
            "-i",
            str(path),
            "-progress",
            "pipe:1",
            "-f",
            "null",
            "-",
        ],
        text=True,
        capture_output=True,
        check=True,
    )
    assert not res.stderr
    lines = [int(a.split("=")[1]) for a in res.stdout.splitlines() if a.startswith("frame=")]
    assert lines[-1] == n
    print(n, "frames,", n / FPS, "s,", path.stat().st_size, "bytes")


def build(samples, channel):
    with sync_playwright() as pw:
        browser = pw.chromium.launch(channel=channel, headless=True, args=["--disable-gpu"])
        page = browser.new_page(viewport={"width": 1500, "height": 1020}, device_scale_factor=1.5)
        errors = []
        page.on("pageerror", lambda e: errors.append(str(e)))
        page.goto((OUT / "Survey.html").as_uri() + "#replay")
        page.wait_for_function("document.documentElement.dataset.ready==='true'", timeout=30000)
        page.evaluate("window.makeBoard=(" + (HERE / "movie.js").read_text() + ")()")

        def capture(scene, t, png=False):
            return b64decode(page.evaluate("args=>window.makeBoard(...args)", [scene, t, png]))

        if samples:
            folder = HERE.parent / "tmp/fielddata"
            folder.mkdir(parents=True, exist_ok=True)
            for scene, step in [
                ("intro", 0),
                ("travel", 0.3),
                ("travel", 1),
                ("time", 2),
                ("time", 20),
                ("time", 105),
                ("end", 0),
                ("calendar", 2),
                ("calendar", 55),
                ("calendar", 105),
                ("five", 0),
                ("gravel", 0),
                ("halves", 0),
                ("access", 0),
                ("banks", 0),
            ]:
                (folder / f"clip-{scene}-{step}.png").write_bytes(capture(scene, step, True))
        else:
            assert not page.evaluate("DATA.preview")
            assert page.evaluate("Object.keys(DATA.flow).length") == 6
            encode(page, capture)
        assert not errors, errors
        browser.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samples", action="store_true")
    p.add_argument("--channel", default="chrome")
    args = p.parse_args()
    build(args.samples, args.channel)
