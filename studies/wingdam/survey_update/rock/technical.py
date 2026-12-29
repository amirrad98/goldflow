"""Check apparent water spans in two published maps. No hydraulic fields are altered."""

import argparse
import io
import json
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from pyproj import Transformer
from scipy.ndimage import binary_closing, label, map_coordinates, median_filter
from shapely import LineString

if __package__:
    from .extract import HERE, STUDY, verify
else:
    from extract import HERE, STUDY, verify

TO_SOURCE = Transformer.from_crs(3157, 26910, always_xy=True)
CSV = HERE / "technical.csv"
FIGURES = {8: ("aris39999.pdf", 171), 18: ("aris35196.pdf", 27)}
# Strict, main and loose bounds per plate, in the order R, G-R and B-R.
LIMITS = {
    8: [
        [(90, 130), (-3, 7), (1, 14)],
        [(80, 140), (-5, 9), (0, 16)],
        [(75, 150), (-7, 11), (-1, 18)],
    ],
    18: [
        [(135, 185), (5, 19), (-7, 15)],
        [(125, 195), (3, 21), (-10, 18)],
        [(115, 205), (1, 23), (-13, 21)],
    ],
}


def source_page(folder, zone):
    name, page = FIGURES[zone]
    manifest = json.loads((HERE / "technical_sources.json").read_text())
    pdf = folder / name
    verify(pdf, manifest["maps"][name]["sha256"])
    options = (
        ["-r", "150"]
        if zone == 8
        else ["-r", "300", "-x", "3060", "-y", "1480", "-W", "1860", "-H", "1470"]
    )
    png = subprocess.check_output(
        ["pdftoppm", "-f", str(page), "-l", str(page), *options, "-singlefile", "-png", str(pdf)]
    )
    image = np.asarray(Image.open(io.BytesIO(png)).convert("RGB"))
    if image.shape != ((1275, 1650, 3) if zone == 8 else (1470, 1860, 3)):
        raise ValueError("Unexpected map rendering. Check the PDF and Poppler version.")
    return image


def registration():
    # Map centres of the plotted drill collars, in zero-based pixels, x right, y down.
    ids = ["WD20-04", "WD20-05", *(f"WD21-{i}" for i in range(14, 20))]
    logs = pd.read_csv(HERE / "drill_casing.csv", index_col="id").loc[ids]
    xy = logs[["east_26910", "north_26910"]].to_numpy()
    pixels = np.array(
        [
            [1002, 617],
            [1119, 753],
            [706, 543],
            [654, 622],
            [576, 663],
            [1042, 705],
            [953, 824],
            [897, 733],
        ]
    )
    anchor = np.array([569600, 5878000])
    design = np.column_stack([xy - anchor, np.ones(len(xy))])
    affine = np.linalg.lstsq(design, pixels, rcond=None)[0]
    residual = (pixels - design @ affine) @ np.linalg.inv(affine[:2])
    rms = np.sqrt(np.mean(np.sum(residual**2, axis=1)))
    print(f"Zone 08 collar fit RMS {rms:.2f} m")

    # ARIS 35196 inset, 200 m grid, referenced to 569000E and 5877600N.
    xs = np.array([457, 1048, 1638])
    ys = np.array([422, 1013])
    east, north = np.array([-200, 0, 200]), np.array([0, -200])
    a, b = np.polyfit(east, xs, 1)
    c, d = np.polyfit(north, ys, 1)
    grid = np.array([[a, 0], [0, c], [b, d]])
    dot = np.array([569000, 5877600])
    rx, ry = (xs - b) / a - east, (ys - d) / c - north
    print(f"Zone 18 grid fit RMS {np.sqrt(np.mean(rx**2) + np.mean(ry**2)):.2f} m")
    # Use the crossing only as a check. No adjustment to the grid.
    bridge = dot + (np.array([1335, 465]) - grid[-1]) @ np.linalg.inv(grid[:2])
    estimate = np.asarray(TO_SOURCE.transform(*bridge, direction="INVERSE"))
    roads = pd.read_csv(HERE.parent / "terrain/crossings.csv")
    downstream = roads.loc[roads.station_m > 2000, ["e_m", "n_m"]].to_numpy()
    error = np.linalg.norm(downstream - estimate, axis=1)
    if rms > 1 or len(error) != 2 or np.max(error) > 12:
        raise ValueError("Recheck registration against the plotted collars and bridge")
    print(f"Zone 18 bridge check, TRIM and DRA offsets in metres {error.round(2)}")
    return {8: (anchor, affine), 18: (dot, grid)}


def transects(zone):
    data = pd.read_csv(STUDY / "derived/network.csv")
    route = LineString([*zip(data.x0, data.y0, strict=True), (data.x1.iloc[-1], data.y1.iloc[-1])])

    def point(s):
        return np.array(route.interpolate(s).coords[0])

    # Upstream halves intersect either the frame (08) or a buried-channel overlay (18).
    for section in range(7, 13):
        s = ((zone - 1) + (section - 0.5) / 12) / 20 * route.length
        center = point(s)
        direction = point(s + 15) - point(s - 15)
        dx, dy = direction / np.linalg.norm(direction)
        u = np.array([-dy, dx])
        names = [
            "zone",
            "section",
            "station_m",
            "x_m",
            "y_m",
            "ux",
            "uy",
            "x0_m",
            "y0_m",
            "x1_m",
            "y1_m",
        ]
        row = [zone, section, s, *center, *u, *(center - 70 * u), *(center + 70 * u)]
        yield dict(zip(names, row, strict=True))


def profile(row, transform, image, along):
    # Median of five parallel profiles covers a two-metre strip of the channel.
    p = np.array([row["x_m"], row["y_m"]])
    u = np.array([row["ux"], row["uy"]])
    tangent = np.array([u[1], -u[0]])
    positions = np.arange(-18, 18.01, 0.25)
    neighbours = np.arange(-1, 1.01, 0.5) + along
    xy = p + neighbours[:, None, None] * tangent + positions[None, :, None] * u
    source = np.column_stack(TO_SOURCE.transform(*xy.reshape(-1, 2).T, errcheck=True))
    anchor, matrix = transform
    pixels = ((source - anchor) @ matrix[:2] + matrix[2]).reshape(xy.shape)
    samples = np.stack(
        [
            map_coordinates(channel, np.moveaxis(pixels[:, :, ::-1], -1, 0), order=1, output=float)
            for channel in np.moveaxis(image, 2, 0)
        ],
        axis=-1,
    )
    red, green, blue = median_filter(np.median(samples, axis=0), size=(3, 1)).T
    return positions, [np.round(v, 6) for v in (red, green - red, blue - red)]


def component(result, limits):
    d, channels = result
    mask = np.logical_and.reduce(
        [(v >= lo) & (v <= hi) for v, (lo, hi) in zip(channels[: len(limits)], limits, strict=True)]
    )
    # Join gaps of up to one metre from small highlights or image compression.
    components, _ = label(binary_closing(mask, structure=np.ones(5)))
    center = components[len(d) // 2]
    if not center:
        raise ValueError("The mapped line falls outside the selected colour band")
    found = d[components == center]
    return found.min() - 0.125, found.max() + 0.125


def read_spans(row, transform, image):
    limits = LIMITS[row["zone"]]
    result = profile(row, transform, image, 0)
    left, right = component(result, limits[1])

    def length(pair):
        return pair[1] - pair[0]

    def shift(amount):
        # The upstream test intersects the frame or enters the overprint.
        if row["section"] == 7 and amount < 0:
            return np.nan
        return length(component(profile(row, transform, image, amount), limits[1]))

    return {
        "optical_span_m": right - left,
        "start_offset_m": left,
        "end_offset_m": right,
        "strict_m": length(component(result, limits[0])),
        "loose_m": length(component(result, limits[2])),
        "upstream4_m": shift(-4),
        "downstream4_m": shift(4),
    }


def build(folder=None):
    archived = pd.read_csv(CSV).set_index(["zone", "section"]) if folder is None else None
    rows = []
    for zone, transform in registration().items():
        image = source_page(folder, zone) if folder else None
        for row in transects(zone):
            if image is None:
                values = archived.loc[(zone, row["section"])]
                names = "optical_span_m start_offset_m end_offset_m strict_m loose_m upstream4_m downstream4_m"
                row.update(values[names.split()].to_dict())
            else:
                row.update(read_spans(row, transform, image))
            row["metres_per_pixel"] = 1 / np.sqrt(abs(np.linalg.det(transform[1][:2])))
            row["source"], row["pdf_page"] = FIGURES[zone]
            rows.append(row)
    out = pd.DataFrame(rows)
    if not (
        (out.start_offset_m < 0)
        & (out.end_offset_m > 0)
        & (out.strict_m <= out.optical_span_m)
        & (out.optical_span_m <= out.loose_m)
    ).all():
        raise ValueError("Invalid image spans")
    np.testing.assert_allclose(out.optical_span_m, out.end_offset_m - out.start_offset_m)
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Folder containing the two source PDF files")
    parser.add_argument("--output", type=Path, help="Write the new CSV here instead of comparing")
    args = parser.parse_args()
    if args.output and not args.archive:
        parser.error("Rebuilding the table requires the original maps")
    result = build(args.archive)
    if args.output:
        result.to_csv(args.output, index=False, float_format="%.9f")
    else:
        pd.testing.assert_frame_equal(result, pd.read_csv(CSV), rtol=0, atol=1e-7)
    print(result.groupby("zone").optical_span_m.agg(["size", "min", "median", "max"]))
    print("Visible water-colour spans only. Neither image has a measured water level.")


if __name__ == "__main__":
    main()
