"""Create the complete offline review and its standalone figures from archived calculations."""

import argparse
from contextlib import contextmanager

import numpy as np
import pandas as pd
import plates as p
from matplotlib.backends.backend_pdf import PdfPages
from plates import HERE, INK, OUT, PAPER, RUST, TEAL, TEXT, chart, footer, panel, save, write

ARIS = "https://apps.nrs.gov.bc.ca/pub/aris/"
ACAT = "https://a100.gov.bc.ca/pub/acat/documents/r7460/"
REFERENCES = [
    (
        "Six stream sites and the rock logs",
        "BC assessment 40787  ·  2021 data and workbook",
        ARIS + "Detail/40787",
    ),
    (
        "Orientations, drill logs and aerial image",
        "BC assessment 39999  ·  Logs and map on page 171",
        ARIS + "Detail/39999",
    ),
    (
        "Depth and gravel upstream",
        "BC habitat inventory  ·  Site 5, 8 September 1995",
        ACAT
        + "FishHabitatInventoryofSwiftRvrWatershed1995-CA964_1153506896825_373a51358c6047808e2bebf423781f28.pdf#page=19",
    ),
    (
        "Nearby cover estimates",
        "BC assessment 00292  ·  1959, pages 8 and 19",
        ARIS + "Report/00292.pdf/#page=8",
    ),
    (
        "Seismic section through Zone 18",
        "BC assessment 36142  ·  2015, pages 60 and 65",
        ARIS + "Report/36142.pdf/#page=65",
    ),
    (
        "Historical sections and silt account",
        "BC Property File 014812  ·  Pages 7, 88 and 95",
        "https://propertyfile.gov.bc.ca/reports/PF014812.pdf#page=88",
    ),
    (
        "Aerial image at Zone 18",
        "BC assessment 35196  ·  2014 image, page 27",
        ARIS + "Report/35196.pdf/#page=27",
    ),
    (
        "Airborne laser terrain",
        "GeoBC  ·  8 June 2024, project OP24BMRS001",
        "https://catalogue.data.gov.bc.ca/dataset/d08b2795-d192-4377-8056-eccef50296e6",
    ),
    (
        "Historical discharge",
        "Water Survey of Canada  ·  08KE004, 1938–40",
        "https://wateroffice.ec.gc.ca/report/data_availability_e.html?parameter_type=Flow&station=08KE004&type=historical",
    ),
    (
        "Two local flow and temperature readings",
        "Environment Canada  ·  Godin (1988), table 2",
        "https://publications.gc.ca/collections/collection_2020/eccc/en40/En40-936-1988-eng.pdf#page=7",
    ),
]


def evidence():
    bar = pd.read_csv(HERE / "gravel/observations.csv")
    line = pd.read_csv(HERE / "rock/zone_evidence.csv")
    loc = pd.read_csv(HERE / "gravel/placements.csv").query("site==5 and placement=='card'").iloc[0]
    fig = chart(
        "One gravel sample in Zone 08 and one on each side of 18",
        "Downstream distance along the 2,881 m model channel. Shading marks the two 144 m zones. Only the 2021 sites have numbered labels.",
        "01 A     /     Field observations",
    )
    ax = p.axes(fig, [0.061, 0.627, 0.877, 0.153], axis=None)
    ax.set_xlim(-25, 2906)
    ax.set_ylim(-1, 1)
    ax.set_yticks([])
    ax.set_xticks(
        [0, 500, 1000, 1500, 2000, 2500, 2881],
        ["0", "500", "1,000", "1,500", "2,000", "2,500", "2,881 m"],
    )
    ax.spines["bottom"].set_visible(False)
    ax.axhline(0, color="#94afa8", lw=2)
    for x in line.itertuples():
        color = p.COL[x.zone]
        ax.axvspan(x.from_m, x.to_m, color=color, alpha=0.12)
        ax.text(
            (x.from_m + x.to_m) / 2,
            0.71,
            f"Zone {x.zone:02d}",
            ha="center",
            va="center",
            weight="bold",
            color=color,
        )
    for j, r in enumerate(bar.itertuples()):
        color = TEAL if r.sample_id == 59503 else (RUST if r.sample_id in (59506, 59507) else TEXT)
        ax.scatter(r.station_m, 0, s=72, color=color, edgecolor=PAPER, zorder=2.5)
        above = j in [0, 3, 5]
        ax.text(
            r.station_m,
            0.38 if above else -0.42,
            str(r.sample_id),
            ha="center",
            va="center",
            color=color,
            fontsize=10.2,
            weight="bold",
        )
    ax.scatter(loc.station_m, 0, marker="D", s=55, color=p.GOLD, zorder=2.5, edgecolor=PAPER)
    ax.text(loc.station_m, -0.43, "1995 site", color=INK, ha="center", va="center", fontsize=10)
    write(fig, 0.045, 0.537, "Reported material at three bars", 15, INK, "bold")
    fields = ["cobble", "pebble", "sand", "silt_clay", "organics"]
    labels = ["Cobbles", "Pebbles", "Sand", "Silt and clay", "Organics"]
    colors = ["#175e53", "#6ea490", "#e4b451", "#dc8864", "#566574"]
    a = fig.add_axes([0.125, 0.289, 0.412, 0.190])
    a.set_xlim(0, 100)
    a.set_ylim(-0.5, 2.5)
    a.set_axis_off()
    for i, k in enumerate([59503, 59506, 59507]):
        row = bar.set_index("sample_id").loc[k]
        a.text(-2, 2 - i, str(k), ha="right", va="center", weight="bold", color=INK)
        left = 0
        for m, field in enumerate(fields):
            width = row[field + "_pct"]
            a.barh(2 - i, width, left=left, height=0.74, color=colors[m], edgecolor=PAPER)
            a.text(
                left + width / 2,
                2 - i,
                f"{width:.0f}%",
                ha="center",
                va="center",
                weight="bold",
                fontsize=9.5,
                color="white" if m in [0, 4] else "#112e2b",
            )
            left += width
        np.testing.assert_allclose(left, 100)
    for i, (name, x) in enumerate(zip(labels, [0.05, 0.148, 0.25, 0.323, 0.446], strict=True)):
        write(fig, x, 0.253, "■", 13, colors[i])
        write(fig, x + 0.016, 0.253, name, 10.3)
    write(fig, 0.045, 0.187, "The two flanking bars are 166 m upstream and 52 m downstream", 10.7)
    write(
        fig,
        0.045,
        0.153,
        "of Zone 18. Their boulder descriptions differ. Neither gives a count.",
        10.7,
    )
    panel(fig, (0.573, 0.136, 0.374, 0.419))
    write(fig, 0.59, 0.512, "Where are the rock measurements?", 13.4, INK, "bold")
    for x, text in [(0.78, "Zone 08"), (0.87, "Zone 18")]:
        write(fig, x, 0.458, text, 10.4, TEAL if x == 0.78 else RUST, "bold")
    for y, name, col in [
        (0.412, "Nearest orientation", "orientation_distance_m"),
        (0.36, "ARIS 39999 collar", "collar_distance_m"),
    ]:
        write(fig, 0.59, y, name, 10.6, INK)
        for j, r in enumerate(line.itertuples()):
            write(fig, 0.78 + 0.09 * j, y, f"{getattr(r, col):.0f} m", 10.8, INK, "bold")
    for j, s in enumerate(
        [
            "44 fracture and joint readings at 41 locations.",
            "None mapped an opening in the wetted channel.",
            "A fault trace passes near Zone 18. Its map cannot",
            "tell us whether water can reach a crack.",
        ]
    ):
        write(fig, 0.59, 0.293 - 0.037 * j, s, 10.5)
    footer(
        fig,
        [
            "BC assessments 39999 and 40787   /   The six sites report no exposed bedrock at the sampling points. They favour areas where sediment collects.",
            "The percentages are field descriptions. They have no stated sampling basis. The model uses them to test possible gravel contacts.",
        ],
    )
    save(fig, "Evidence")


def sources():
    fig = chart(
        "What would change the interpretation?",
        "Each teal title opens a source. The study folder includes transcriptions, coordinates, checksums, alternative map fits and model settings.",
        "08     /     Sources and limits",
    )
    for i, (name, label, url) in enumerate(REFERENCES):
        x = 0.045 + 0.465 * (i // 5)
        y = 0.762 - 0.086 * (i % 5)
        write(fig, x, y, name + "  ↗", 12.25, TEAL, "bold", url=url)
        write(fig, x, y - 0.034, label, 10.6)
    write(
        fig,
        0.045,
        0.335,
        "Apparent high-water banks  ↗",
        12.25,
        TEAL,
        "bold",
        url="https://catalogue.data.gov.bc.ca/dataset/trim-water-lines",
    )
    write(
        fig,
        0.336,
        0.335,
        "BC TRIM Water Lines   ·   July 1996 photography   ·   Derived spans only",
        10.6,
    )
    panel(fig, (0.053, 0.135, 0.894, 0.16))
    write(fig, 0.065, 0.267, "The most useful next measurements", 12.5, INK, "bold")
    for i, s in enumerate(
        [
            "Survey bed and water elevations together with discharge in both zones. Repeat the same sections after high flow to measure scour and fill.",
            "Count surface and subsurface grains on bars and in the active channel, especially inside Zone 18. Record fine sediment between clasts.",
            "Where rock is exposed, map aperture, orientation, infill and cover. Independent tracer recoveries would test motion and retention.",
        ]
    ):
        write(fig, 0.065, 0.227 - 0.036 * i, s, 10.45)
    footer(
        fig,
        [
            "GoldFlow 0.3   /   NAD83(CSRS) UTM zone 10N, EPSG 3157   /   Modelled retention cannot establish a deposit, a grade or a recoverable mass.",
            "Historical images and sections have no paired stage. No modern underwater bed survey or measured open fracture in these two zones was verified.",
        ],
    )
    save(fig, "Sources")


@contextmanager
def publication(path):
    metadata = {
        "Title": "Lightning Creek · Zones 08 and 18",
        "Author": "GoldFlow",
        "Subject": "Survey evidence and sensitivity of three-cycle gravel retention",
        "CreationDate": None,
        "ModDate": None,
    }
    p.mpl.rcParams["pdf.fonttype"] = 42
    with PdfPages(path, metadata=metadata) as book:
        p.BOOK = book
        try:
            yield
        finally:
            p.BOOK = None


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources-only", action="store_true")
    partial = parser.parse_args().sources_only
    dest = p.STUDY / "tmp/fielddata/pages.pdf" if partial else OUT / "Survey.pdf"
    with publication(dest):
        if not partial:
            p.map_summary("calendar")
        evidence()
        if not partial:
            p.crossing()
            p.map_summary()
            p.comparison(False)
            p.events()
            p.map_summary("histories")
            p.beds()
            p.quarters()
            p.cover()
            p.access()
            p.scales()
            p.water()
            p.banks()
            p.grains()
            p.agreement()
            p.starting_flow()
        sources()
    print(dest.name, dest.stat().st_size)
