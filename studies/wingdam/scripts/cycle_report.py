"""Generate the print version directly from verified simulation tables."""

import argparse
import os
from base64 import b64decode
from datetime import UTC, datetime
from io import BytesIO
from pathlib import Path

import numpy as np
import pandas as pd
from brief import relief
from reportlab.lib.colors import HexColor
from reportlab.lib.utils import ImageReader, simpleSplit
from reportlab.pdfgen.canvas import Canvas
from shapely import LineString
from shapely.ops import substring
from zones_figure import anchors

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT.parents[1] / "outputs" / "wingdam_cycles"
H = 792
W = 612
INK = "#12343a"
QUIET = "#425f63"
MINT = "#e7f2ed"
TEAL = "#087568"
ORANGE = "#b65121"
RULE = "#cad8d2"
PAPER = "#f9faf6"
COLORS = ["#d6e8dc", "#88c6b6", "#3aa090", "#0d7166", "#003b3d"]


class Pages:
    def __init__(self, folder):
        self.folder = folder
        # Consistent publication date for this study, with an override for later builds.
        os.environ.setdefault(
            "SOURCE_DATE_EPOCH", str(int(datetime(2026, 12, 28, tzinfo=UTC).timestamp()))
        )
        self.pdf = Canvas(
            str(folder / "Persistence.pdf"), pagesize=(W, H), pageCompression=1, invariant=1
        )
        self.pdf.setTitle("Lightning Creek at Wingdam | GoldFlow flood persistence")
        self.pdf.setAuthor("GoldFlow")
        self.pdf.setCreator("GoldFlow 0.2.0")
        self.pdf.setSubject("Comparison of simulated residence under recorded and repeated flows")

        def tab(name):
            return pd.read_csv(folder / (name + ".csv"))

        self.d = tab("daily").set_index("day")
        self.z = tab("zones").sort_values("zone")
        self.sizes = tab("sizes")
        self.cases = tab("sensitivity").set_index("scenario")
        self.trials = tab("trials")
        self.q = tab("flow/main_audit")
        self.direct = tab("paths/trials")
        self.pages = 9
        self.col = self.z.sort_values("mean_d105_n", ascending=False).iloc[0]
        self.network = pd.read_csv(ROOT / "derived/network.csv")
        self.line = LineString(
            np.vstack((self.network[["x0", "y0"]], self.network[["x1", "y1"]].to_numpy()[-1]))
        )
        self.sites = pd.read_csv(ROOT / "bed_evidence/channel_samples.csv")
        self.bounds, jpg = relief()
        self.labels = anchors(self.line, self.bounds, self.sites[["x", "y"]].to_numpy())
        self.spatial = tab("stability").query("day == 105").set_index(["scenario", "zone"])
        self.image = ImageReader(BytesIO(b64decode(jpg)))

    def txt(self, x, y, words, pt=10, c=INK, bold=False, right=False, font=None):
        pdf = self.pdf
        pdf.setFillColor(HexColor(c))
        name = font or ("Helvetica-Bold" if bold else "Helvetica")
        pdf.setFont(name, pt)
        (pdf.drawRightString if right else pdf.drawString)(x, H - y, str(words))

    def paragraph(self, x, y, words, width=538, size=10, lead=14, c=QUIET):
        for line in simpleSplit(words, "Helvetica", size, width):
            self.txt(x, y, line, size, c)
            y += lead
        return y

    def box(self, x, y, w, h, colour=RULE):
        self.pdf.setFillColor(HexColor(colour))
        self.pdf.rect(x, H - y - h, w, h, stroke=0, fill=1)

    def page(self, num, kicker, title):
        self.box(0, 0, W, H, PAPER)
        self.box(0, 0, W, 4, TEAL)
        self.txt(36, 31, "GOLDFLOW    /    LIGHTNING CREEK", 9, TEAL, True)
        self.txt(576, 31, kicker.upper(), 9, QUIET, True, True)
        self.txt(35, 69, title, 25, INK, font="Times-Bold")
        self.box(36, 751, 540, 0.65)
        self.txt(
            36,
            769,
            "GoldFlow   /   Wingdam, BC     ·     Uncalibrated transport experiment",
            8.5,
            QUIET,
        )
        self.txt(576, 769, f"{num}   /   {self.pages}", 9, TEAL, True, True)

    def head(self, y, text):
        self.txt(36, y, text, 13, INK, True)

    def map(self, x, y, w, h, d):
        pdf = self.pdf
        w0, b, e, t = self.bounds
        sf = min(w / (e - w0), h / (t - b))
        x = x + (w - (e - w0) * sf) / 2
        y = y + (h - (t - b) * sf) / 2

        def loc(p):
            return x + (p[0] - w0) * sf, H - y - (t - p[1]) * sf

        pdf.drawImage(self.image, x, H - y - (t - b) * sf, width=(e - w0) * sf, height=(t - b) * sf)
        pdf.setLineJoin(1)
        pdf.setLineCap(1)

        def line(curve, color, thick):
            pdf.setStrokeColor(HexColor(color))
            pdf.setLineWidth(thick)
            path = pdf.beginPath()
            a, *rest = curve.coords
            path.moveTo(*loc(a))
            for p in rest:
                path.lineTo(*loc(p))
            pdf.drawPath(path)

        line(self.line, "#ffffff", 8)
        line(self.line, INK, 6.5)
        keep = f"same_d{d}_n"
        pdf.setLineCap(0)
        for row in self.z.to_dict("records"):
            curve = substring(self.line, row["from_m"], min(self.line.length, row["to_m"]))
            color = COLORS[np.searchsorted([15, 35, 50, 65], row[keep], side="left")]
            line(curve, color, 5.4)
        for i, (here, leader) in enumerate(self.labels):
            p = loc(here)
            r = loc(leader)
            pdf.setStrokeColor(HexColor(INK))
            pdf.setLineWidth(0.45)
            pdf.line(*p, *r)
            pdf.setFillColor(HexColor("#ffffff"))
            pdf.roundRect(r[0] - 6.5, r[1] - 4.6, 13, 9.2, 1.7, fill=1, stroke=0)
            pdf.setFillColor(HexColor(INK))
            pdf.setFont("Helvetica-Bold", 7.1)
            pdf.drawCentredString(r[0], r[1] - 2.4, f"{i + 1:02d}")
        for s in self.sites.itertuples():
            pdf.setFillColor(HexColor("#963f67"))
            pdf.setStrokeColor(HexColor("#ffffff"))
            pdf.setLineWidth(0.8)
            pdf.circle(*loc([s.x, s.y]), 2, stroke=1, fill=1)
        self.txt(x + 9, y + 15, "N", 8.5, INK, True)
        self.box(x + 11.5, y + 18, 1, 13, INK)
        self.txt(x + (e - w0) * sf - 10, y + 14, "INLET", 7, INK, True, True)
        self.txt(x + 6, H - loc(self.line.coords[-1])[1] + 14, "OUTLET", 7, INK, True)
        self.box(x + 10, y + sf * (t - b) - 12, sf * 250, 1.3, INK)
        self.txt(x + 10, y + sf * (t - b) - 15, "250 m", 7, INK, True)

    def first(self):
        self.page(
            1, "Flood persistence    /    Surface experiment", "Which parcels stayed in place?"
        )
        a = int(self.d.loc[2, "rest_n"])
        self.paragraph(
            36,
            92,
            f"The model released 5,000 equal-mass parcels at the inlet. By the end of 28 April, {a:,} had travelled and come to rest. Both maps track that same group. Restarting even once disqualifies a parcel.",
            size=10.5,
        )
        for x, d, title, caption in [
            (36, 35, "One observed sequence", "27 April to 31 May 1939 · three crests"),
            (315, 105, "With two extra replays", "Stress test · no new release"),
        ]:
            self.txt(x, 137, title, 14, INK, True)
            self.txt(x, 153, caption, 9.5, QUIET)
            r = self.d.loc[d]
            self.map(x, 162, 256, 333, d)
            self.txt(x, 520, f"{r.persistent_n:,.0f} stayed", 17, TEAL, True)
            self.txt(
                x + 254, 520, f"{100 * r.persistent_n / a:.1f}% of the group", 10, QUIET, True, True
            )
            self.txt(
                x,
                539,
                f"{r.rest_n:,.0f} total at rest, including {r.other_rest_n:,.0f} other parcels",
                9.4,
                QUIET,
            )
        self.box(36, 554, 540, 0.8)
        self.txt(36, 573, "Uninterrupted residence by 144 m zone", 9.5, INK, True)
        for j, lab in enumerate(["0–15", "16–35", "36–50", "51–65", "66+"]):
            left = 242 + j * 66
            self.box(left, 565, 12, 9, COLORS[j])
            self.txt(left + 16, 573, lab, 8.7, INK)
        self.txt(
            36,
            592,
            "Purple dots mark six field sites. None recorded exposed rock. The map shows modelled gravel storage.",
            9.3,
            QUIET,
        )
        self.box(36, 610, 540, 78, MINT)
        r = self.col
        self.txt(
            49,
            632,
            f"Zone {int(r.zone):02d} ranked highest in the reference after both repeats",
            12,
            TEAL,
            True,
        )
        self.paragraph(
            49,
            650,
            f"At {r.from_m / 1000:.3f}–{r.to_m / 1000:.3f} km downstream, {r.mean_d105_n:.1f} original parcels stayed on average across 16 seeds. It ranked second with 2D paths. Its rank fell to {int(self.spatial.loc[('distributed', r.zone), 'rank_count'])} with distributed sources and {int(self.spatial.loc[('mineral', r.zone), 'rank_count'])} when the gravel estimate included fines.",
            514,
            10,
            13,
        )
        self.paragraph(
            36,
            712,
            "This window contains two high-flow intervals and three crests. Bank overtopping is unknown. We applied historical flows to modern terrain. The counts cannot establish grade, reserves or buried-channel locations.",
            538,
            9.6,
            13,
        )
        self.pdf.showPage()

    def flow(self):
        self.page(2, "Hydraulics    /    ANUGA", "A temporary stop can look like a trap")
        self.paragraph(
            36,
            91,
            "The river can spread into low areas as discharge rises. The two-dimensional solver captures velocity differences within a bend. GoldFlow then projects flow onto 193 reaches to transport the gold parcels.",
        )
        self.pdf.drawImage(str(self.folder / "Crests.png"), 27, H - 459, width=558, height=342.6)
        self.box(36, 474, 540, 0.7)
        a = self.q[self.q.q_m3_s == 21.3].iloc[0]
        self.head(499, "A check at 612 m downstream, upstream of the bend shown above")
        self.paragraph(
            36,
            518,
            f"On 29 April the mean stress in reach 41 was {a.r41_mean_pa:.2f} Pa, just under the {a.critical_3mm_pa:.2f} Pa threshold for 3 mm grains. Cells above threshold accounted for {100 * a.r41_fraction_above:.1f}% of the weight in that mean. This weight combines area and forward momentum. Individual paths can pass through faster cells.",
            size=10.1,
        )
        for j, (scenario, lab) in enumerate(
            [
                ("anuga", "Mean stress"),
                ("paths", "2D paths"),
                ("mixing", "Local response first"),
                ("smooth", "45 m stress average"),
            ]
        ):
            g = (
                self.direct
                if scenario == "paths"
                else self.trials[self.trials.scenario == scenario]
            ).iloc[0]
            x = 36 + j * 136
            self.box(x, 564, 131, 61, MINT)
            self.txt(x + 8, 581, lab, 9, INK, True)
            self.txt(
                x + 8, 602, f"{int(g.r41_surface_3mm_first_crest):,} at rest here", 11, TEAL, True
            )
            self.txt(x + 8, 616, f"{int(g.past_r41_3mm_d3):,} beyond this reach", 8.6, QUIET)
        self.paragraph(
            36,
            643,
            "Each case released 1,000 coarse parcels. Counts show 3 mm parcels at rest on the surface here and parcels farther downstream at the close of the first crest day. Some other parcels had already settled upstream or entered gravel.",
            538,
            9.5,
            12.5,
        )
        self.head(691, "Numerical checks")
        self.paragraph(
            36,
            711,
            f"All {len(self.q)} distinct flows were solved on the 45,018-cell grid. The largest final outlet mismatch was {self.q.max_q_error_pct.max():.3f}%. Stationary flow and volume checks test the calculation. They cannot validate channel depths or shear in the absence of field measurements.",
            size=9.5,
            lead=12.5,
        )
        self.pdf.showPage()

    def ledger(self):
        self.page(
            3, "Parcel accounting    /    Open gravel", "Continuous residence by channel zone"
        )
        self.paragraph(
            36,
            91,
            "Distances follow the channel from the inlet. Days 35 and 105 count the original parcels continuously at rest. The survival percentage divides day 105 by the initial group in that zone. Total rest also includes later arrivals.",
        )
        heads = [
            "Zone",
            "From–to, km",
            "Initial",
            "Day 35",
            "Day 105",
            "Survival",
            "Total rest",
            "Seed range",
        ]
        xs = [42, 85, 218, 273, 336, 403, 478, 570]
        self.box(36, 124, 540, 23, INK)
        for j, w in enumerate(heads):
            self.txt(xs[j], 139, w, 8.6, "#ffffff", True, j >= 2)
        for i, r in enumerate(self.z.itertuples()):
            y = 160 + i * 18
            if i % 2 == 0:
                self.box(36, y - 12, 540, 18, "#edf1ec")
            if r.rank_d105 <= 3:
                self.box(36, y - 12, 3, 18, TEAL)
            st = f"{r.survival_d105:.1%}" if r.anchor_n else "–"
            values = [
                f"{r.zone:02d}",
                f"{r.from_m / 1000:.3f}–{r.to_m / 1000:.3f}",
                r.anchor_n,
                r.same_d35_n,
                r.same_d105_n,
                st,
                r.rest_d105_n,
                f"{r.min_d105_n:.0f}–{r.max_d105_n:.0f}",
            ]
            for j, v in enumerate(values):
                self.txt(xs[j], y, v, 9.1, TEAL if j == 4 else INK, j in (0, 4), j >= 2)
        n = int(self.cases.loc["anuga", "seeds"])
        self.paragraph(
            36,
            526,
            f"The parcel counts and survival use seed 42026. Total rest is the full day 105 inventory. The last column spans uninterrupted counts at day 105 across {n} seeds. Teal marks the three highest mean counts. Ranks by survival percentage can differ from ranks by count.",
            size=9.3,
            lead=12,
        )
        self.head(584, "Grain size changes travel and storage")
        xs = [42, 176, 259, 349, 450, 570]
        self.box(36, 596, 540, 20, INK)
        for j, v in enumerate(
            ["Grain, mm", "Initial group", "Stayed", "All at rest", "Exited", "Mean travel, m"]
        ):
            self.txt(xs[j], 610, v, 8.7, "#ffffff", True, j > 0)
        for i, r in enumerate(self.sizes.loc[self.sizes.day == 105].itertuples()):
            y = 631 + i * 16
            if i % 2 == 0:
                self.box(36, y - 11, 540, 16, "#edf1ec")
            for j, v in enumerate(
                [
                    f"{r.diameter_mm:g}",
                    r.anchor_n,
                    r.persistent_n,
                    r.rest_n,
                    r.exited_n,
                    f"{r.distance_mean_m:,.0f}",
                ]
            ):
                self.txt(xs[j], y, v, 9.1, TEAL if j == 2 else INK, j in (0, 2), j > 0)
        self.paragraph(
            36,
            720,
            "Each class began with 1,000 parcels. Mean travel includes exits and is limited by the 2.88 km domain. One kilogram is a normalization. The release mass and particle sizes are experimental choices.",
            size=9.3,
            lead=12,
        )
        self.pdf.showPage()

    def uncertainty(self):
        self.page(4, "Model choices    /    Field limits", "How much depends on assumptions?")
        n = int(self.cases.loc["anuga", "seeds"])
        self.paragraph(
            36,
            91,
            f"These bars show mean uninterrupted counts across {n} seeds after 105 days. Every case uses the same release mass and recorded flow sequence. No probabilities are assigned to the alternatives.",
        )
        tests = [
            ("anuga", "Open gravel, 2D flow"),
            ("cut", "Lowered bed, up to 0.30 m"),
            ("coarse", "Coarser flow mesh"),
            ("fine", "Finer flow mesh"),
            ("wet_area", "Wetted-area stress"),
            ("mixing", "Local response first"),
            ("smooth", "45 m stress average"),
            ("rectangular", "Rectangular reaches"),
            ("mineral", "Include mineral fines"),
            ("half_layer", "Half a layer of cover"),
            ("quarter_open", "Quarter of openings"),
            ("closed", "Closed pores"),
            ("fixed_sites", "Fixed scour ranks"),
        ]
        mx = self.cases.loc[[k for k, v in tests], "d105_mean_n"].max()
        for j, (key, label) in enumerate(tests):
            y = 139 + j * 19
            v = self.cases.loc[key]
            self.txt(36, y, label, 9.4, INK, j == 0)
            self.box(196, y - 8, 235, 8, "#e6ebe5")
            self.box(196, y - 8, 235 * v.d105_mean_n / mx, 8, TEAL if j == 0 else "#75a99f")
            self.txt(478, y, f"{v.d105_mean_n:,.0f}", 9.5, INK, True, True)
            self.txt(576, y, f"{v.d105_min_n:,.0f}–{v.d105_max_n:,.0f}", 9.2, QUIET, False, True)
        self.paragraph(
            36,
            392,
            "The right column spans the seeds. All three grids and the lowered bed use all 29 flows. With closed pores, Zone 08 lost its entire original group. Fixed local scour ranks prevented further loss under the two repeats.",
            size=9.2,
            lead=12,
        )
        self.head(438, "What we know about the bed")
        self.paragraph(
            36,
            458,
            "Five bar samples and one vegetation trap record 30–40% cobbles and 20–30% pebbles. They provide no measured median, connected pore fraction or scour depths. We estimate coarse medians from the reported size classes. The open case assumes ideal voids and one layer of penetration.",
        )
        self.paragraph(
            36,
            512,
            "Verified slots can be entered with opening width, depth, cover and transmitted stress. There are no measured slot positions here. All six sites reported no exposed rock. The viewer reports how much shelter an already lodged grain would require. Neither drill logs nor geophysical anomalies identify modern open cracks.",
        )
        self.head(571, "What to verify before interpreting a location")
        self.paragraph(
            36,
            590,
            "Measure the submerged channel and velocities at several discharges. Map exposed rock and open slots. Survey the gravel distributions and pore filling, then compare tracer recovery and scour-chain readings after successive floods. The repeat losses depend on renewal of local scour patterns.",
        )
        self.head(649, "Sources and methods")
        links = [
            (
                "Water Survey of Canada   /   08KE004",
                "https://wateroffice.ec.gc.ca/station_metadata/reference_index_e.html?stnNum=08KE004",
            ),
            (
                "BC ARIS 40787   /   Stream records",
                "https://apps.nrs.gov.bc.ca/pub/aris/Detail/40787",
            ),
            ("ANUGA   /   Shallow-water solver", "https://anuga.readthedocs.io/en/stable/"),
            (
                "BC ARIS 35071   /   Depth description",
                "https://apps.nrs.gov.bc.ca/pub/aris/Detail/35071",
            ),
            ("Haschenburger   /   Scour and fill", "https://doi.org/10.1029/1999WR900153"),
            ("Wilcock et al.   /   Gravel exchange", "https://doi.org/10.1029/96WR01628"),
        ]
        for i, (name, url) in enumerate(links):
            x = 36 + 277 * (i % 2)
            y = 670 + 17 * (i // 2)
            self.txt(x, y, name, 9.2, TEAL, True)
            self.pdf.linkURL(url, (x, H - y - 2, x + 241, H - y + 10), relative=0)
        self.txt(
            36,
            731,
            "The accompanying study notes include data licences, equations, the case configuration and rerun instructions.",
            9,
            QUIET,
        )
        self.pdf.showPage()

    def springs(self):
        self.page(
            5, "Spatial checks    /    Two observed windows", "Comparing independent releases"
        )
        self.pdf.drawImage(str(self.folder / "Springs.png"), 21, H - 480, width=570, height=396.625)
        self.box(36, 490, 540, 0.65)
        self.head(513, "How did Zone 08 compare over the same number of days?")
        spring = (
            pd.read_csv(self.folder / "spring_summary.csv")
            .query("zone==8")
            .set_index(["year", "routing"])
        )
        a, b, c, d = (
            spring.loc[(year, routing)] for year in (1938, 1939) for routing in ("reach", "paths")
        )
        self.paragraph(
            36,
            533,
            f"After 28 days in 1938, the reach calculation kept {a.mean_stayed:.1f} parcels and the 2D paths kept {b.mean_stayed:.1f} here on average. In 1939 the corresponding counts were {c.mean_stayed:.1f} and {d.mean_stayed:.1f}. Zone 08 ranked second and third using reach means. It ranked fourth in both years along 2D paths. The lower peak of 1938 also coincided with a different starting group.",
            size=9.9,
            lead=13,
        )
        self.head(596, "What changed during the repeats?")
        a = self.direct.iloc[0]
        self.paragraph(
            36,
            616,
            f"In the 1939 example with individual 2D paths, {int(a.anchor_n):,} previously moving parcels had come to rest by day 2. Of these, {int(a.persistent_d35_n):,} stayed continuously through day 35 and {int(a.persistent_d105_n):,} through both repeats. No further parcels were introduced. The routes use balanced flow directions and local stress. They omit lateral dispersion.",
            size=9.9,
            lead=13,
        )
        self.box(36, 667, 540, 68, MINT)
        self.txt(48, 687, "How to use these checks", 10.3, TEAL, True)
        self.paragraph(
            48,
            704,
            "Compare the columns across all four rows above. A location that changes rank with the routing method needs stronger evidence. The 1938 and 1939 releases share model assumptions and modern terrain. They describe different flows and cannot test survival across the observation gap.",
            width=515,
            size=9.2,
            lead=11.6,
        )
        self.pdf.showPage()

    def grids(self):
        self.page(
            6, "Numerical limits    /    Spatial evidence", "What changes when the grid changes?"
        )
        self.pdf.drawImage(str(self.folder / "Grids.png"), 21, H - 480, width=570, height=396.625)
        self.box(36, 490, 540, 0.65)
        self.head(513, "A concentration on the edge of a cell")
        f = pd.read_csv(self.folder / "face_zones.csv").set_index("zone")
        self.paragraph(
            36,
            533,
            f"In Zone 05, {int(f.loc[5, 'on_face'])} of {int(f.loc[5, 'stayed'])} continuously resting parcels in the 2D example stopped on triangle edges. In Zone 08 the count was {int(f.loc[8, 'on_face'])} of {int(f.loc[8, 'stayed'])}. Changing the grid changes both the current and the exact point where a grain stops. Treat an isolated peak at 612 m with caution.",
            size=9.9,
            lead=13,
        )
        self.head(596, "The same count can hide replacement")
        d = (
            pd.read_csv(self.folder / "turnover_trials.csv")
            .query("routing=='anuga' and zone==8 and start==35 and end==105 and seed==42026")
            .iloc[0]
        )
        cohorts = pd.read_csv(self.folder / "turnover.csv").query("start==35 and end==105")
        z = cohorts[cohorts.zone == 8].set_index("routing").survival
        self.paragraph(
            36,
            616,
            f"In the reach example Zone 08 held {int(d.initial_n)} parcels after the first spring and {int(d.final_n)} after the repeats. Only {int(d.continuous_n)} stayed throughout. Across 16 seeds, {100 * z['anuga']:.1f}% of the day 35 group in this zone stayed through both repeats using reach means and {100 * z['paths']:.1f}% with 2D paths. The smaller group in Zone 18 kept about 96% under both methods.",
            size=9.9,
            lead=13,
        )
        self.box(36, 667, 540, 68, MINT)
        self.txt(48, 687, "Where local measurements are missing", 10.3, TEAL, True)
        self.paragraph(
            48,
            704,
            "The BC Freshwater Atlas provides paired channel widths at 182 of 560 interior sections, all in nine zones. Neither Zone 08 nor Zone 18 has a paired width. One 2021 bar sample falls in Zone 08. The fraction of pores open to moving gold is unknown.",
            width=515,
            size=9.2,
            lead=11.6,
        )
        self.pdf.showPage()

    def influence(self):
        self.page(
            7,
            "Sensitivity    /    Bed and flow assumptions",
            "Which findings survive a change in method?",
        )
        self.pdf.drawImage(
            str(self.folder / "Contours.png"), 21, H - 480, width=570, height=396.625
        )
        self.box(36, 490, 540, 0.65)
        self.head(513, "Letting grains stop inside a triangle")
        s = self.spatial
        self.paragraph(
            36,
            533,
            f"On the main grid, interpolating stress across each triangle changed the Zone 05 mean from {s.loc[('paths', 5), 'mean_n']:.2f} to {s.loc[('paths_linear', 5), 'mean_n']:.2f}. In Zone 08 it changed from {s.loc[('paths', 8), 'mean_n']:.2f} to {s.loc[('paths_linear', 8), 'mean_n']:.2f}. The water solution is identical. The interpolation shifts where a grain meets its mobility threshold. There are no local shear observations to establish which approximation is closer.",
            size=9.9,
            lead=13,
        )
        self.head(596, "Removing individual sediment samples")
        self.paragraph(
            36,
            616,
            "We left out each of the six field records in turn. Removing the Zone 08 bar sample left that zone first by count in the reach calculation and second along individual cell paths. Excluding the most upstream site changed those ranks to third and fourth. Three sites shared the same coarse proportions as their neighbours and omitting one left the estimate unchanged.",
            size=9.9,
            lead=13,
        )
        self.box(36, 677, 540, 58, MINT)
        self.txt(48, 697, "What the agreement means", 10.3, TEAL, True)
        self.paragraph(
            48,
            713,
            "The broad reach near 1 km warrants independent measurement of the channel and its gravel. The model has no calibrated supply, open-slot survey or measured retention rate. It cannot establish a natural concentration.",
            width=515,
            size=9.2,
            lead=11.6,
        )
        self.pdf.showPage()

    def nearby(self):
        self.page(
            8,
            "Spatial sensitivity    /    Eight 2D cases",
            "Comparing the same ground across grids",
        )
        self.pdf.drawImage(str(self.folder / "Nearby.png"), 21, H - 480, width=570, height=395.83)
        n = (
            pd.read_csv(self.folder / "nearby_zones.csv")
            .query("day==105")
            .set_index(["zone", "radius_m"])
        )
        self.box(36, 490, 540, 0.65)
        self.head(513, "What if the search radius changes?")
        r = [int(n.loc[(8, k), "rank"]) for k in (12.5, 25, 50)]
        self.paragraph(
            36,
            532,
            f"Zone 08 ranked {r[0]}, {r[1]} and {r[2]} of 20 when the radius was 12.5, 25 and 50 m. The central choice is close to the 25.5 m median mapped channel width at 182 paired sections elsewhere. Each circle can cross a zone boundary. Its value counts the original resting parcels still there, averaged over 16 seeds separately for each case.",
            size=9.9,
            lead=13,
        )
        self.head(596, "What if the agency estimates change?")
        g = (
            pd.read_csv(self.folder / "gauge_totals.csv")
            .query("routing=='paths'")
            .set_index("scenario")
        )
        a, b, c = (g.loc[k, "d105_mean"] for k in ("published", "previous", "following"))
        self.paragraph(
            36,
            615,
            f"The 2D calculation retained {a:.1f} original parcels across the creek on average. Using the previous unflagged flow throughout each estimated interval gave {b:.1f}. Using the next one gave {c:.1f}. All three daily crests were unchanged. The tests cannot recover missing subdaily peaks or the flow that occurred in the gaps between seasons.",
            size=9.9,
            lead=13,
        )
        self.box(36, 677, 540, 58, MINT)
        self.txt(48, 697, "The minimum is a comparison across models", 10.3, TEAL, True)
        self.paragraph(
            48,
            713,
            "The smallest mean may come from a different case at every point. The maps show agreement on nearby counts with the same assumed supply and gravel. They give no lower bound on the amount of gold in the ground.",
            width=515,
            size=9.2,
            lead=11.6,
        )
        self.pdf.showPage()

    def burial(self):
        self.page(9, "Mechanisms    /    Local shelter", "Gravel cover and exposed bedrock")
        self.pdf.drawImage(str(self.folder / "Burial.png"), 21, H - 480, width=570, height=395.83)
        self.box(36, 490, 540, 0.65)
        self.head(513, "The example above uses the gravel model")
        self.paragraph(
            36,
            532,
            "The 0.5 mm class had the most eligible parcels in this zone. Their simulated cover changes as gravel scours and refills. Rows are sorted by first pickup. A resting grain may be uncovered without moving. Thirty-two in this group remained covered at every daily snapshot. No rock slot contributed to these counts.",
            size=9.9,
            lead=13,
        )
        self.head(595, "How much shelter would an exposed slot have to provide?")
        t = pd.read_csv(self.folder / "slot_zones.csv").query("zone==8").set_index("diameter_mm")
        a, b = t.loc[3], t.loc[1]
        self.paragraph(
            36,
            614,
            f"Consider an already lodged grain in the {int(a.cells)} Zone 08 cells connected at every discharge. Without extra rolling resistance, a 3 mm grain needed a median {a.reduction_p50_pct:.1f}% shear reduction to prevent pickup. The middle 80% of screened area needed {a.reduction_p10_pct:.1f}–{a.reduction_p90_pct:.1f}%. Using interpolated stress gave a median {a.linear_reduction_p50_pct:.1f}%. For 1 mm, the cell calculation needed {b.reduction_p50_pct:.1f}% at the median.",
            size=9.9,
            lead=13,
        )
        self.box(36, 677, 540, 58, MINT)
        self.txt(48, 697, "The local maximum can occur away from peak discharge", 10.3, TEAL, True)
        self.paragraph(
            48,
            713,
            "On 21% of the always-connected area, shear peaked below 49.3 m³/s. Test channel distances and exposed surfaces over several flows. A conditional shelter requirement cannot locate a fracture or establish its occupancy.",
            width=515,
            size=9.2,
            lead=11.6,
        )
        self.pdf.showPage()

    def save(self):
        self.first()
        self.flow()
        self.ledger()
        self.uncertainty()
        self.springs()
        self.grids()
        self.influence()
        self.nearby()
        self.burial()
        self.pdf.save()


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--output", type=Path, default=OUTPUT)
    Pages(p.parse_args().output).save()
