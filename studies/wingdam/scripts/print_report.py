"""Optional two-page printable companion to the archived 2026 study. Requires reportlab."""

from __future__ import annotations

import argparse
import json
from base64 import b64decode
from io import BytesIO
from pathlib import Path

import pandas as pd
from brief import DATA, DEFAULT, relief
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import ImageReader, simpleSplit
from reportlab.pdfgen.canvas import Canvas

INK = "#173B34"
STEEL = "#46665E"
RULE = "#CCDAD4"
CHALK = "#F1F6F1"
RUST = "#AC471F"
GOLD = "#D96932"
OCEAN = "#234656"
GREEN = "#17836E"
STATES = ["#D4C7B2", GOLD, GREEN, OCEAN]
W, H = 612, 792


def report(folder):
    pdf = Canvas(str(folder / "Lightning_Creek.pdf"), pagesize=(W, H), pageCompression=1)
    pdf.setTitle("Lightning Creek at Wingdam | GoldFlow transport study")
    pdf.setAuthor("GoldFlow")

    def text(x, y, s, size=10, color=INK, font="Helvetica", right=False):
        pdf.setFillColor(HexColor(color))
        pdf.setFont(font, size)
        (pdf.drawRightString if right else pdf.drawString)(x, H - y, s)

    def strong(x, y, s, size=10, color=INK, right=False):
        text(x, y, s, size, color, "Helvetica-Bold", right)

    def block(x, y, s, w=250, size=10.25, dy=14.3, color=STEEL):
        for line in simpleSplit(s, "Helvetica", size, w):
            text(x, y, line, size, color)
            y += dy
        return y

    def rect(x, y, w, h, fill):
        pdf.setFillColor(HexColor(fill))
        pdf.rect(x, H - y - h, w, h, stroke=0, fill=1)

    def line(x, y, x1, y1, color=RULE, thickness=0.7):
        pdf.setStrokeColor(HexColor(color))
        pdf.setLineWidth(thickness)
        pdf.line(x, H - y, x1, H - y1)

    def header(n, label):
        strong(42, 35, "GoldFlow", 14)
        text(123, 35, label, 9.4, STEEL)
        strong(570, 35, "WINGDAM    /    BRITISH COLUMBIA", 9, STEEL, True)
        line(42, 47, 570, 47)
        line(42, 750, 570, 750)
        text(
            42,
            765,
            "Scenario study   /   Historical flows over modern terrain   /   28 December 2026",
            8.5,
            STEEL,
        )
        strong(570, 765, f"{n}   /   2", 9, STEEL, True)

    def link(x, y, t, url):
        text(x, y, t, 9, GREEN, "Helvetica-Bold")
        length = pdf.stringWidth(t, "Helvetica-Bold", 9)
        line(x, y + 1.5, x + length, y + 1.5, GREEN, 0.4)
        pdf.linkURL(url, (x, H - y - 4, x + length, H - y + 10), relative=0, thickness=0)
        return x + length + 13

    tab = pd.read_csv(folder / "transport_budget.csv")
    bounds, jpeg = relief()
    channel = pd.read_csv(DATA / "network.csv")
    rows = pd.read_csv(folder / "by_reach.csv").query("scenario=='p50'").reset_index(drop=True)
    gauge = json.loads((DATA / "gauge.json").read_text())
    header(1, "Transport results")
    text(42, 86, "Lightning Creek at Wingdam", 30, INK, "Times-Bold")
    text(
        42,
        106,
        "2.88 km of channel    /    193 reaches    /    5,000 parcels per run    /    Four steady flows",
        10.5,
        STEEL,
    )
    x0, y0, w = 42, 125, 224
    sc = w / (bounds[2] - bounds[0])
    h = sc * (bounds[3] - bounds[1])
    pdf.drawImage(ImageReader(BytesIO(b64decode(jpeg))), x0, H - y0 - h, width=w, height=h)
    X = lambda v: x0 + (v - bounds[0]) * sc
    Y = lambda v: y0 + (bounds[3] - v) * sc
    pdf.setLineCap(1)
    for color, width in [("#FFFFFF", 5), ("#16596B", 3), (GOLD, 4.8)]:
        for i, r in channel.iterrows():
            if color == GOLD and not rows.after_motion_count[i]:
                continue
            line(X(r.x0), Y(r.y0), X(r.x1), Y(r.y1), color, width)

    def point(x, y):
        pdf.setFillColor(HexColor(INK))
        pdf.setStrokeColor(HexColor("#FFFFFF"))
        pdf.setLineWidth(1)
        pdf.circle(x, H - y, 3, fill=1, stroke=1)

    first, last = channel.iloc[0], channel.iloc[-1]
    for a, b in [(first.x0, first.y0), (last.x1, last.y1), (gauge["x"], gauge["y"])]:
        point(X(a), Y(b))
    strong(228, 148, "Inlet", 9)
    strong(56, 425, "Outlet", 9)
    strong(203, 265, "08KE004", 8, INK)
    strong(54, 144, "N", 9)
    line(57, 150, 57, 163, INK, 1.3)
    line(54, 153, 57, 149, INK, 1.2)
    line(60, 153, 57, 149, INK, 1.2)
    line(55, 451, 55 + sc * 500, 451, INK, 1.6)
    strong(55, 446, "500 m", 8.5)
    strong(177, 451, "1 m GeoBC LiDAR", 8, STEEL)
    strong(42, 480, "P50  /  3.37 m³/s at 60 minutes", 10)
    rect(42, 491, 8, 8, GOLD)
    block(
        56,
        498,
        "Orange marks reaches with parcels that moved and came to rest. It excludes stationary grains at the inlet.",
        208,
        9,
        12,
    )
    strong(286, 135, "THE MEDIAN RECORDED FLOW", 9, STEEL)
    text(286, 180, "1.56%", 43, RUST, "Times-Roman")
    strong(286, 201, "stopped after travelling downstream", 13)
    block(
        286,
        221,
        "At one hour, 78 of 5,000 parcels had moved and were resting. Every one of those 78 passed the outlet by minute 85 when the same flow continued.",
        280,
        10.5,
        14,
    )
    line(286, 268, 570, 268)
    strong(286, 288, "The release point matters", 12)
    block(
        286,
        307,
        "All 1,000 parcels in the 3 mm class remained at the inlet. Including those grains raises the apparent resting share from 1.56% to 21.56%.",
        280,
        10.5,
        14,
    )
    strong(286, 363, "Mean path by grain size", 12)
    text(570, 363, "Outlet at 2,881 m", 9, STEEL, right=True)
    grains = pd.read_csv(folder / "by_diameter.csv").query("scenario=='p50'")
    for j, r in enumerate(grains.itertuples()):
        y = 386 + j * 19
        text(286, y, f"{r.mm:g} mm", 9.6)
        rect(338, y - 7, 177, 7, CHALK)
        rect(338, y - 7, 177 * r.mean_m / channel.length_m.sum(), 7, GREEN)
        text(570, y, f"{r.mean_m:,.0f} m", 9.6, INK, right=True)
    block(
        286,
        482,
        "Distances include grains that never moved. The model follows each grain until the outlet or the end of the run.",
        280,
        9.4,
        12.3,
    )
    line(42, 538, 570, 538)
    strong(42, 558, "Mass balance after one hour", 14)
    text(570, 558, "1 nominal kg per experiment", 9.6, STEEL, right=True)
    cols = [42, 139, 219, 303, 383, 468, 561]
    for i, t in enumerate(
        ["Flow", "m³/s", "Never moved", "Rested*", "Moving", "Exited", "Exited at 4 h"]
    ):
        strong(cols[i], 578, t, 9, STEEL, bool(i))
    final = (
        pd.read_csv(folder / "retention_through_time.csv")
        .query("seed==42026 and t_seconds==14400")
        .set_index("scenario")
    )
    for j, r in enumerate(tab.itertuples()):
        y = 599 + j * 20
        if j == 1:
            rect(38, y - 14, 536, 19, CHALK)
        values = [["P10", "P50", "P90", "Maximum"][j], f"{r.q:.2f}"] + [
            f"{v:.2%}"
            for v in [
                r.never_moved,
                r.rest_after_motion,
                r.in_motion,
                r.exited,
                final.loc[r.scenario, "exited"],
            ]
        ]
        for i, t in enumerate(values):
            text(
                cols[i],
                y,
                t,
                10,
                RUST if i == 3 else INK,
                "Helvetica-Bold" if j == 1 else "Helvetica",
                right=bool(i),
            )
    text(
        42,
        679,
        "* Rested after travelling. Exited means passed the model boundary. The last column continues the same release.",
        9,
        STEEL,
    )
    rect(42, 695, 528, 42, "#FBF2E6")
    strong(54, 712, "Temporary stops on a fixed bed", 10, RUST)
    text(
        54,
        727,
        "This uncalibrated model assumes a hypothetical supply. It cannot estimate natural gold grades or reserves.",
        9.5,
        INK,
    )
    pdf.showPage()
    header(2, "Inputs and uncertainty")
    text(42, 86, "What the observations support", 28, INK, "Times-Bold")
    block(
        42,
        107,
        "The Water Survey of Canada gauge at Wingdam is discontinued. Its 337 recorded days cover three partial seasons, including 35 estimated values. These flows give scenarios for the 2024 terrain.",
        525,
        10.6,
        14,
    )
    strong(42, 154, "Historical daily mean flow", 12)
    text(570, 154, "08KE004   /   m³/s   /   common vertical scale", 9.4, STEEL, right=True)
    daily = pd.read_csv(DATA / "daily.csv")
    for i, (_, g) in enumerate(daily.groupby(daily.date.str[:4])):
        xx = 65 + i * 174
        for t in [0, 25, 50]:
            yy = 258 - 1.54 * t
            line(xx, yy, xx + 150, yy, RULE)
            if i == 0:
                text(xx - 8, yy + 3, str(t), 8, STEEL, right=True)
        prev = None
        for j, r in enumerate(g.itertuples()):
            xy = (xx + j / (len(g) - 1) * 150, 258 - 1.54 * r.q_m3_s)
            if prev:
                line(*prev, *xy, GREEN, 1.35)
            prev = xy
        strong(xx, 175, ["May-Oct 1938", "Apr-May 1939", "Jun-Aug 1940"][i], 9.4)
        text(xx, 272, f"{len(g)} days", 8.8, STEEL)
        text(xx + 150, 272, f"Max. {g.q_m3_s.max():g} m³/s", 8.8, STEEL, right=True)
    block(
        42,
        295,
        "Each panel spans its own observation window. The 49.30 m³/s case is the highest recorded daily mean, on 16 May 1939. The short record cannot establish present-day flow, annual percentiles or flood frequency.",
        525,
        9.7,
        13,
    )
    line(42, 324, 570, 324)
    strong(42, 346, "Channel and particle assumptions", 12)
    block(
        42,
        365,
        "The 1 m LiDAR surface and laser return counts guide the path within a provincial stream corridor. The 36.8 m drop is smoothed. Topographic LiDAR cannot resolve the submerged bed.",
        248,
        10.3,
        14,
    )
    block(
        42,
        438,
        "Widths of 12-29 m are terrain proxies. We applied a constant discharge to rectangular reaches with Manning n of 0.045 and no lateral inflows, backwater or changing bed.",
        248,
        10.3,
        14,
    )
    block(
        42,
        510,
        "The inlet pulse lasts five minutes. Five sizes have equal mass shares, a density of 19,320 kg/m³ and a settling multiplier of 0.8. The model uses a critical shear threshold and random stops and restarts. The baseline has no added burial traps.",
        248,
        10.3,
        14,
    )
    strong(318, 346, "Sensitivity to roughness and supply", 12)
    block(
        318,
        365,
        "At the median flow, the following shares rested after travel at one hour. Each value averages eight seeds.",
        251,
        10.3,
        14,
    )
    s = pd.read_csv(folder / "sensitivity_summary.csv").query("scenario=='p50'").set_index("test")
    for j, (k, label) in enumerate(
        [
            ("baseline", "Base case"),
            ("n035", "n = 0.035"),
            ("n055", "n = 0.055"),
            ("sources", "20 release sites"),
            ("traps05", "Trap score 0.05"),
        ]
    ):
        y = 422 + j * 17
        v = s.loc[k, "rest_after_motion_mean"]
        text(318, y, label, 9.2)
        rect(403, y - 7, 118, 7, CHALK)
        rect(403, y - 7, 118 * v / 0.15, 7, GOLD if k == "baseline" else GREEN)
        text(570, y, f"{v:.2%}", 9.4, INK, right=True)
    block(
        318,
        510,
        "The 100 m band with most resting mass shifted by 500 m between the two alternative roughness values. Across the 32 baseline continuations, all 4,290 parcels resting after travel at one hour crossed the outlet within four hours.",
        250,
        10.3,
        14,
    )
    line(42, 588, 570, 588)
    strong(42, 609, "Subsurface evidence and next field checks", 12)
    block(
        42,
        627,
        "We kept mapped units, five drill logs, field stations and three magnetic surveys separate from the transport calculation. Uncertain collar elevations and contact depths prevent a reliable bedrock surface. The most useful checks are present-day bathymetry, measured velocity and discharge, bed roughness, and independent tracer or sediment recoveries.",
        526,
        10.2,
        13.4,
    )
    strong(42, 698, "SOURCES AND DATA", 8.5, STEEL)
    x = 42
    for title, url in [
        (
            "GeoBC LiDAR",
            "https://catalogue.data.gov.bc.ca/dataset/d08b2795-d192-4377-8056-eccef50296e6",
        ),
        (
            "Freshwater Atlas",
            "https://catalogue.data.gov.bc.ca/dataset/92344413-8035-4c08-b996-65a9b3f62fca",
        ),
        (
            "Bedrock geology",
            "https://catalogue.data.gov.bc.ca/dataset/ef8476ed-b02d-4f5c-b778-0d44c9126144",
        ),
        (
            "WSC 08KE004",
            "https://wateroffice.ec.gc.ca/station_metadata/reference_index_e.html?stnNum=08KE004",
        ),
    ]:
        x = link(x, 714, title, url)
    text(42, 732, "BCGS assessment records", 9, STEEL)
    x = 158
    for report_no in [35071, 36142, 32764, 32493, 39999, 42501, 42607]:
        x = link(x, 732, str(report_no), f"https://apps.nrs.gov.bc.ca/pub/aris/Detail/{report_no}")
    pdf.showPage()
    pdf.save()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=DEFAULT)
    report(parser.parse_args().output.resolve())
