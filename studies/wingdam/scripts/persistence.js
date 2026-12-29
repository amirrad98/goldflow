"use strict";
const $ = (id) => document.getElementById(id),
  all = (s) => Array.from(document.querySelectorAll(s));
const D = JSON.parse($("payload").textContent),
  F = D.fields,
  S = D.scenarios;
const sum = (a) => a.reduce((x, y) => x + y, 0),
  clamp = (n, m, M) => Math.max(m, Math.min(n, M));
const fmt = (n) => Number(n).toLocaleString("en-CA", { maximumFractionDigits: 0 });
const pct = (n, d) => (d ? ((100 * n) / d).toFixed(1) + "%" : "—"),
  zone = (i) => String(i + 1).padStart(2, "0");
const km = (m) => (m / 1000).toFixed(3),
  seg = D.length / 20,
  bounds = (i) => km(seg * i) + "–" + km(seg * (i + 1)) + " km";
const inks = ["#d7e5de", "#89c6b1", "#3e9d91", "#08695f", "#003d3e"];
const heat = ["#123451", "#157a8b", "#39b8ac", "#f5dc71", "#f08d44", "#b43228", "#671638"];
const water = ["#addde0", "#52b5c7", "#1e88ac", "#225796", "#1b254e"];
const amber = ["#e9e4c6", "#eeca7b", "#d68c3d", "#ad501e", "#722a1b"];
const note = {
  paths_linear: [
    "2D paths · continuous shear",
    "Continuous shear",
    "Use a linear stress field inside each triangle. A grain can stop on its mobility contour, including between triangle edges. This uses the same water solution as the standard 2D paths.",
  ],
  paths_linear_coarse: [
    "Continuous shear · coarser mesh",
    "Continuous coarse",
    "Reconstruct continuous stress on the 22,811-triangle mesh. Compare with the same coarse grid using constant stress per triangle.",
  ],
  paths_linear_fine: [
    "Continuous shear · finer mesh",
    "Continuous fine",
    "Reconstruct continuous stress on the 88,910-triangle mesh. Only the representation of stress changes from the standard fine-grid paths.",
  ],
  paths_linear_cut: [
    "Continuous shear · lower bed",
    "Continuous lower",
    "Use continuous stress after lowering the central channel by up to 0.30 m. The adjustment tests unmeasured submerged relief.",
  ],
  paths_closed: [
    "2D paths · closed pores",
    "2D closed pores",
    "Close gravel openings and route across individual triangles. Local slow cells may still hold exposed grains. A deposit on a shared edge is sensitive to the grid.",
  ],
  paths_quarter: [
    "2D paths · 25% open",
    "2D 25% open",
    "Allow entry at one quarter of geometrically passable openings. The flow paths and discharge record are unchanged.",
  ],
  paths_mineral: [
    "2D paths · include fines",
    "2D with fines",
    "Use reported sand and finer bins in the sediment median while following the 2D flow. The scour cap limits extrapolation in this case.",
  ],
  paths_fixed: [
    "2D paths · fixed scour ranks",
    "2D fixed ranks",
    "Keep each resting site’s susceptibility to scour unchanged between the replays. This tests whether the repeat losses depend on local reworking.",
  ],
  paths_filter: [
    "2D paths · share stress across edges",
    "2D shared stress",
    "Average each triangle’s shear with its wet neighbours across each edge, conserving the area integral. This is a numerical sensitivity test of the sharp threshold at grid boundaries.",
  ],
  paths_coarse: [
    "2D paths · coarser mesh",
    "2D coarse grid",
    "Follow the reconstructed currents on the coarser mesh. The route and local stress both change.",
  ],
  paths_cut: [
    "2D paths · lowered bed",
    "2D lower bed",
    "Follow individual routes after lowering the low central terrain by up to 0.30 m. The depth adjustment is hypothetical.",
  ],
  paths_fine: [
    "2D paths · finer mesh",
    "2D fine grid",
    "Follow each grain on 88,910 triangles with the same measured daily means. This tests whether a concentration survives a change of numerical scale.",
  ],
  fine: [
    "ANUGA · finer triangles",
    "Finer mesh",
    "Halve the target triangle area and evaluate reach means again on 88,910 triangles.",
  ],
  strickler: [
    "Grain stress · Strickler",
    "Grain drag 25.6",
    "Estimate the share of total shear acting on grains from the coarse size proxy and the Strickler coefficient of 25.6. Retain total stress for turbulence and scour. Material that never moves at release is excluded.",
  ],
  li_liu: [
    "Grain stress · Li and Liu",
    "Grain drag 20",
    "Apply the Li and Liu coefficient of 20 in the grain roughness relation. This gives greater grain stress than the Strickler case. No local drag partition is available.",
  ],
  paths: [
    "Follow individual 2D paths",
    "2D paths",
    "Route each grain through mesh triangles using reconstructed flow directions and local shear, with no lateral dispersion. The scour envelope is unchanged. The Paths viewer shows actual simulated tracks.",
  ],
  distributed: [
    "Release along the whole stream",
    "Spread sources",
    "At release, assign each parcel to a random reach with equal probability across all 193 reaches. This tests how much the upstream boundary drives the ranking. Natural source locations are unknown.",
  ],
  mixing: [
    "Rapid lateral exchange",
    "Local response",
    "Apply the motion threshold to each connected cell before averaging the rates by forward flow. This tests whether a faster path could bypass a reach that appears blocked at the mean stress.",
  ],
  smooth: [
    "Shear averaged over 45 m",
    "45 m stress",
    "Smooth the 2D reach shear over approximately three adjacent reaches before evaluating motion and scour.",
  ],
  half_contact: [
    "Halve the stopping rate",
    "Fewer contacts",
    "Half the reference rate of stops on the bed. The contact rate has no local calibration.",
  ],
  double_contact: [
    "Double the stopping rate",
    "More contacts",
    "Twice the reference rate of stops on the bed. Each stop still samples a site only once.",
  ],
  anuga: [
    "ANUGA · open gravel",
    "Reference",
    "Every geometrically accessible pore is open in the reference experiment. Each landing samples a local scour depth. Ranks persist within the 35-day sequence and refresh between repeats.",
  ],
  no_exchange: [
    "No gravel exchange",
    "Fixed bed",
    "No ingress or changes in cover. This control allows exposed grains to pause and restart.",
  ],
  closed: [
    "Closed pores",
    "Closed pores",
    "No entry into the gravel framework. A surface stop can still be covered by returning sediment.",
  ],
  quarter_open: [
    "One in four openings accessible",
    "25% open",
    "Only a quarter of geometrically passable openings are accessible at a stop. The true connected fraction is unknown.",
  ],
  stable_only: [
    "Entry only in stable gravel",
    "Stable gravel",
    "Void entry is disabled when the local host Shields number reaches 0.035. Exposed grains can still stop temporarily.",
  ],
  half_layer: [
    "Half a framework layer",
    "Half layer",
    "Reduce the nominal penetration depth by 50% at all stops.",
  ],
  two_layers: [
    "Two framework layers",
    "Two layers",
    "Double the reference penetration depth, keeping the same idealized opening geometry.",
  ],
  mineral: [
    "All reported mineral bins",
    "Include fines",
    "Include reported sand and finer fractions in the median grain estimate. This places more stresses above the scour model’s limit.",
  ],
  mineral_2mm: [
    "All mineral bins · 2 mm lower limit",
    "2 mm lower limit",
    "Use 2 mm as the lower pebble boundary and include fine mineral material in the median estimate.",
  ],
  alternate: [
    "Alternate sample coordinates",
    "Five sites",
    "Use the five sites inside the width proxy under the alternate coordinate pair.",
  ],
  bars: [
    "Longitudinal bars only",
    "Bars only",
    "Exclude the vegetation trap from the interpolated grain-size proxy.",
  ],
  uniform: [
    "Uniform coarse framework",
    "Constant texture",
    "Apply the median of the coarse proxies uniformly instead of interpolating between sites.",
  ],
  fixed_sites: [
    "Same scour ranks across repeats",
    "Fixed ranks",
    "A grain keeps its local scour rank until it moves. The same repeating peak can then leave the same buried grains untouched.",
  ],
  each_rise: [
    "Renew at selected crests",
    "New ranks",
    "Renew sites on days 17 and 29 of block one, then days 2, 17 and 29 within each repeat. Absolute burial levels carry through.",
  ],
  local_scour: [
    "Scour at individual reaches",
    "Local stress",
    "Drive the scour relation directly with individual reach shear, omitting the 150 m spatial average.",
  ],
  short_release: [
    "All parcels in five minutes",
    "Short release",
    "Release all parcels during the first five minutes instead of the two days before the crest.",
  ],
  rectangular: [
    "Rectangular Manning reaches",
    "Rectangular",
    "The original steady uniform-flow model holds the inferred width fixed at each reach.",
  ],
  wet_area: [
    "Shear weighted by wetted area",
    "Wet area",
    "Weight local shear by connected wet area. Slow water near the margins contributes more than in the through-flow weighting.",
  ],
  interpolated: [
    "ANUGA · 11-flow interpolation check",
    "11 flows",
    "Use the 11 common hydraulic discharges and linear interpolation. Compare this with all 29 discharges to isolate the resolution effect.",
  ],
  cut: [
    "ANUGA · lower bed by up to 0.30 m",
    "Lower bed",
    "A tapered bed lowering tests unresolved underwater depth. The 30 cm scale comes from a general site description. The relief change is hypothetical.",
  ],
  coarse: [
    "ANUGA · coarser triangles",
    "Coarser mesh",
    "Double the target triangle area. This changes the representation of flow in bends.",
  ],
  widening: [
    "Widening Manning sections",
    "Widening",
    "Use nested LiDAR width spans to approximate stage-dependent widening without a submerged survey.",
  ],
  rect_n035: [
    "Rectangular · roughness 0.035",
    "Lower roughness",
    "Change Manning roughness in the rectangular model only. Compare with rectangular 0.045.",
  ],
  rect_n055: [
    "Rectangular · roughness 0.055",
    "Higher roughness",
    "Change Manning roughness in the rectangular model only. Compare with rectangular 0.045.",
  ],
};
const reference = Object.keys(S)[0];
const crest = F.audit.find((a) => a.q_m3_s === 21.3);
$("obstruction").textContent =
  `At the first crest, the 3 mm threshold is ${crest.critical_3mm_pa.toFixed(2)} Pa and mean shear in reach 41 is ${crest.r41_mean_pa.toFixed(2)} Pa. A connected band of cells exceeds that threshold. On the surface here at the end of the crest day there were ${S.anuga.surface} coarse parcels using reach means and ${S.paths.surface} following individual 2D paths. Applying the threshold locally before averaging left ${S.mixing.surface} there. Smoothing over 45 m left ${S.smooth.surface}. These are model outcomes with seed 42026.`;
let day = 104,
  size = 0,
  tab = "stay",
  variant = reference,
  end = 105,
  radius = 25,
  rockSize = 3,
  beta = 10,
  timer = null;
let routing = "anuga",
  anchor = 1;
const count = (name) =>
    D.counts[routing][name === "persistent_n" && anchor === 34 ? "since35" : name][day][size],
  initial = () => D.counts[routing].rest_n[anchor][size];
const topIndex = (v) => v.indexOf(Math.max(...v));
let selected = topIndex(count("persistent_n"));
const layers = {
  stay: [
    ["persist", "Stayed in place · parcels"],
    ["fraction", "Survival · %"],
    ["rest", "All at rest · parcels"],
    ["turned", "Other at rest · parcels"],
  ],
  water: [
    ["shear", "Bed shear · Pa"],
    ["depth", "Water depth · m"],
    ["speed", "Speed · m/s"],
    ["threshold", "3 mm shear threshold"],
  ],
  unc: [
    ["average", "Mean stayed · parcels"],
    ["change", "Change from reference"],
    ["rank", "Top-three appearances"],
    ["near", "2D · Nearby residents"],
  ],
  rock: [
    ["local", "2D · Cell shear"],
    ["linear", "2D · Continuous shear"],
    ["shelter", "Strongest reach by zone"],
  ],
};
const localShelter = () => tab === "rock" && $("layer").value !== "shelter";
const nearbyMode = () => tab === "unc" && $("layer").value === "near";
const nearColours = ["#b7d7c1", "#58bfb1", "#006e76", "#124777", "#44285b"];
function nearbyField() {
  const item = D.nearby[end + "_" + radius];
  if (item.image) return item;
  const a = new Int32Array(Uint8Array.from(atob(item.raw), (c) => c.charCodeAt(0)).buffer);
  const image = document.createElement("canvas");
  image.width = item.cols;
  image.height = item.rows;
  const c = image.getContext("2d");
  const palette = Array.from({ length: 101 }, (_, j) => colorRamp(nearColours, j / 100));
  const values = new Map();
  for (let i = 0; i < a.length; i += 3) {
    const k = a[i],
      low = a[i + 1] / 16,
      high = a[i + 2] / 16;
    values.set(k, [low, high]);
    c.fillStyle = low ? palette[Math.round((100 * low) / item.scale)] : "#dfdeda";
    c.fillRect(k % item.cols, Math.floor(k / item.cols), 1, 1);
  }
  return Object.assign(item, { image, values });
}
function localCount(x, y) {
  const info = nearbyField(),
    col = Math.floor((x - D.bounds[0]) / 5),
    row = Math.floor((D.bounds[3] - y) / 5);
  if (col < 0 || col >= info.cols || row < 0 || row >= info.rows) return;
  return info.values.get(row * info.cols + col);
}
const shelterByCell = Array(F.n);
for (const [i, zone, area, peak, q, linear, linearQ] of F.shelter)
  shelterByCell[i] = { zone, area, peak, q, linear, linearQ };
const shelterPeak = (item) => ($("layer").value === "linear" ? item.linear : item.peak);
const need = (t) => (t > 0 ? 100 * Math.max(0, 1 - D.critical[rockSize] / t) : 0);
function choose(items, id, value) {
  for (const item of all(items))
    item.setAttribute("aria-pressed", String(item.dataset[id] === String(value)));
}
const read16 = (s, unsigned = true) => {
  const b = Uint8Array.from(atob(s), (c) => c.charCodeAt(0));
  return unsigned ? new Uint16Array(b.buffer) : new Int16Array(b.buffer);
};
const verts = read16(F.vertices),
  tri = read16(F.tri),
  chain = read16(F.s),
  H = read16(F.h),
  U = read16(F.u, false),
  V = read16(F.v, false),
  T = read16(F.tau);
const indexForDay = () => F.q.indexOf(D.days[day].q_m3_s);
const colorRamp = (colors, t) => {
  let p = clamp(t, 0, 1) * (colors.length - 1),
    i = Math.min(Math.floor(p), colors.length - 2),
    a = p - i;
  return (
    "rgb(" +
    [1, 3, 5]
      .map((j) =>
        Math.round(
          (1 - a) * parseInt(colors[i].slice(j, j + 2), 16) +
            a * parseInt(colors[i + 1].slice(j, j + 2), 16),
        ),
      )
      .join(",") +
    ")"
  );
};
const mobile = Uint8Array.from(atob(F.mobile), (c) => c.charCodeAt(0));
const map = $("map"),
  ctx = map.getContext("2d"),
  img = new Image(),
  box = $("mapbox");
let zoom = 1,
  cx = 0,
  cy = 0,
  w = 0,
  h = 0,
  scale = 1,
  pan = null,
  labels = [],
  markers = [],
  info = null;
const middle = [(D.line[0][0] + D.line.at(-1)[0]) / 2, (D.line[0][1] + D.line.at(-1)[1]) / 2];
const world = (x, y) => [cx + (x - w / 2) / scale, cy - (y - h / 2) / scale];
const pix = (x, y) => [w / 2 + (x - cx) * scale, h / 2 - (y - cy) * scale];
function at(s) {
  const i = clamp(
    D.line.findIndex((r) => r[2] >= s - 0.0001),
    1,
    D.line.length - 1,
  );
  const b = D.line[i],
    a = D.line[i - 1],
    f = clamp((s - a[2]) / (b[2] - a[2]), 0, 1);
  return [a[0] + f * (b[0] - a[0]), a[1] + f * (b[1] - a[1])];
}
function nearest(x, y) {
  let best = { distance: Infinity };
  for (let i = 0; i < D.line.length - 1; i++) {
    const a = D.line[i],
      b = D.line[i + 1],
      dx = b[0] - a[0],
      dy = b[1] - a[1];
    const t = clamp(((x - a[0]) * dx + (y - a[1]) * dy) / (dx * dx + dy * dy), 0, 1);
    const d = Math.hypot(x - a[0] - dx * t, y - a[1] - dy * t);
    if (d < best.distance) best = { distance: d, s: a[2] + (b[2] - a[2]) * t, r: i };
  }
  best.z = clamp(Math.floor(best.s / seg), 0, 19);
  return best;
}
function layerStyle() {
  const mode = $("layer").value;
  let vals = Array(20).fill(0),
    hi = 100,
    low = 0,
    colors = inks,
    unit = " parcels",
    label = "Stayed since day " + (anchor + 1);
  if (tab === "water") {
    if (mode === "threshold")
      return { hi: 1, low: 0, colors: ["#193f68", "#e59323"], unit: "", label: "3 mm mobility" };
    if (mode === "shear") return { hi: 200, low: 0, colors: heat, unit: " Pa", label: "Bed shear" };
    if (mode === "speed")
      return { hi: 3.5, low: 0, colors: water, unit: " m/s", label: "Flow speed" };
    return { hi: 1.6, low: 0, colors: water, unit: " m", label: "Water depth" };
  }
  if (tab === "rock") {
    const perReach = D.peak.map(need);
    for (let i = 0; i < 20; i++) {
      const list = perReach.filter(
        (v, j) => D.line[j][2] < seg * (i + 1) && D.line[j + 1][2] > seg * i,
      );
      vals[i] = Math.max(...list);
    }
    colors = localShelter() ? ["#114d5a", "#308c8a", "#f5cd7b", "#e18a3f", "#822915"] : amber;
    low = rockSize < 3 ? 90 : rockSize === 3 ? 75 : 20;
    label = "Required reduction";
    if (localShelter()) low = [95, 94, 80, 70, 0][rockSize];
    unit = "%";
  } else if (tab === "unc") {
    if (nearbyMode())
      return {
        low: 0,
        hi: nearbyField().scale,
        colors: nearColours,
        label: "Minimum mean",
        unit: " parcels",
      };
    vals = S[variant]["v" + end].slice();
    hi = Math.max(
      10,
      Math.ceil(Math.max(...Object.values(S).flatMap((v) => v["v" + end])) / 10) * 10,
    );
    label = "Mean number that stayed";
    if (mode === "rank") {
      vals = D.rankings.filter((v) => v.day === end).map((v) => v.cases_top_3);
      hi = D.rankCases;
      label = "Top-three appearances";
      unit = " tests";
    } else if (mode === "change") {
      vals = vals.map((v, i) => v - S[reference]["v" + end][i]);
      hi = Math.max(10, Math.ceil(Math.max(...vals.map(Math.abs)) / 10) * 10);
      low = -hi;
      colors = ["#9b341f", "#e69c6e", "#e6ebe6", "#83c8b8", "#00514c"];
      label = "Change vs reference";
    }
  } else {
    vals = count("persistent_n").slice();
    // Counts have a per-day range. Fraction scales remain fixed across dates.
    hi = Math.max(10, Math.ceil(Math.max(...vals) / 10) * 10);
    if (mode === "fraction") {
      vals = vals.map((v, i) => (initial()[i] ? (v / initial()[i]) * 100 : null));
      hi = 100;
      unit = "%";
      label = "Survival of initial group";
    } else if (mode === "turned") {
      colors = amber;
      label = "Other resting parcels";
      vals = count("rest_n").map((n, i) => n - vals[i]);
      hi = Math.max(10, Math.ceil(Math.max(...vals) / 10) * 10);
    } else if (mode === "rest") {
      vals = count("rest_n");
      hi = Math.max(10, Math.ceil(Math.max(...vals) / 10) * 10);
      label = "All resting parcels";
    }
    if (day < anchor && (mode === "fraction" || mode === "persist" || mode === "turned"))
      vals = vals.map(() => null);
  }
  return { vals, low, hi, colors, unit, label };
}
function legend() {
  const a = layerStyle();
  $("legend").innerHTML =
    `<b>${a.label}</b><span>${tab === "rock" && a.low > 0 ? "≤" : ""}${a.low}</span><i class="ramp" style="background:linear-gradient(to right, ${a.colors.join(",")})"></i><span>${a.hi}${tab === "water" ? "+" : ""}${a.unit}</span>`;
  if (tab === "water" && $("layer").value === "threshold") {
    $("legend").innerHTML =
      '<b>3 mm grain</b><span><i class="swatch" style="background:#193f68"></i>At or below 29.44 Pa</span><span><i class="swatch" style="background:#e59323"></i>Above 29.44 Pa</span>';
  }
  $("hint").textContent =
    tab === "water"
      ? "Blue line marks the selected section. Zoom and point at a water cell to inspect it."
      : tab === "rock"
        ? localShelter()
          ? "Only cells connected at all 29 discharges. Zoom in to inspect local shear. No slots are mapped."
          : "Largest reduction needed anywhere in each zone. No rock exposure is inferred."
        : tab === "unc"
          ? nearbyMode()
            ? "Counts within " +
              radius +
              " m. The ring marks the zone midpoint. Grey means zero across at least one case."
            : $("layer").value === "rank"
              ? "Mean counts ranked across " +
                D.rankCases +
                " flow and routing tests, independent of the selected case."
              : "Select a zone to compare its mean with the reference. Each band spans 144 m."
          : "Select a zone or field site. Count scales adjust by day. Grey means no comparison.";
}
function stroke(a, b, width, color) {
  ctx.beginPath();
  ctx.lineWidth = width;
  ctx.strokeStyle = color;
  ctx.moveTo(...pix(...at(a)));
  for (const v of D.line) if (v[2] > a && v[2] < b) ctx.lineTo(...pix(v[0], v[1]));
  ctx.lineTo(...pix(...at(b)));
  ctx.stroke();
}
function badge(txt, x, y, bg, color, fontsize = 11, pad = 5, thick = 18) {
  ctx.font = "bold " + fontsize + "px -apple-system,Arial,sans-serif";
  ctx.textAlign = "center";
  ctx.textBaseline = "middle";
  const m = ctx.measureText(txt).width + pad * 2;
  ctx.fillStyle = bg;
  ctx.beginPath();
  ctx.roundRect(x - m / 2, y - thick / 2, m, thick, 4);
  ctx.fill();
  ctx.fillStyle = color;
  ctx.fillText(txt, x, y + 0.3);
  return m;
}
function drawWater(style) {
  const local = localShelter();
  const off = indexForDay() * F.n;
  if (off < 0) return;
  const mode = $("layer").value,
    palette = Array.from({ length: 100 }, (_, j) => colorRamp(style.colors, j / 99));
  const x0 = w / 2 + (F.origin[0] - cx) * scale,
    y0 = h / 2 - (F.origin[1] - cy) * scale;
  const xs = (i) => x0 + (scale * verts[2 * i]) / 10,
    ys = (i) => y0 - (scale * verts[2 * i + 1]) / 10;
  const shapes = palette.map(() => new Path2D());
  for (let i = 0; i < F.n; i++) {
    let k = i + off;
    if (local ? !shelterByCell[i] : H[k] === 0) continue;
    let a = tri[3 * i],
      b = tri[3 * i + 1],
      c = tri[3 * i + 2],
      x = xs(a),
      y = ys(a),
      m = 16 * scale;
    if (x < -m || x > w + m || y < -m || y > h + m) continue;
    let val = local
      ? need(shelterPeak(shelterByCell[i]))
      : mode === "threshold"
        ? (mobile[k >> 3] >> k % 8) & 1
        : mode === "shear"
          ? T[k] / 10
          : mode === "depth"
            ? H[k] / 1000
            : Math.hypot(U[k], V[k]) / 100;
    const path =
      shapes[clamp(Math.round((99 * (val - style.low)) / (style.hi - style.low)), 0, 99)];
    path.moveTo(x, y);
    path.lineTo(xs(b), ys(b));
    path.lineTo(xs(c), ys(c));
    path.closePath();
  }
  shapes.forEach((path, j) => {
    ctx.strokeStyle = ctx.fillStyle = palette[j];
    ctx.lineWidth = 0.7;
    ctx.fill(path);
    ctx.stroke(path);
  });
  const ends = F.sections[selected].ends;
  for (const [colour, lw] of [
    ["#ffffff", 4],
    ["#182f68", 2],
  ]) {
    ctx.strokeStyle = colour;
    ctx.lineWidth = lw;
    ctx.beginPath();
    ctx.moveTo(...pix(...ends[0]));
    ctx.lineTo(...pix(...ends[1]));
    ctx.stroke();
  }
  const f = pix(...ends[1]);
  badge(zone(selected), f[0], f[1], "#162d64", "#fff");
}
function draw() {
  if (!img.complete || !img.naturalWidth) return;
  const rect = box.getBoundingClientRect(),
    dpr = Math.min(devicePixelRatio || 1, 2);
  w = rect.width;
  h = rect.height;
  if (!w || !h) return;
  if (map.width !== Math.round(w * dpr) || map.height !== Math.round(h * dpr)) {
    map.width = Math.round(w * dpr);
    map.height = Math.round(h * dpr);
  }
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
  ctx.clearRect(0, 0, w, h);
  ctx.lineCap = ctx.lineJoin = "round";
  scale = zoom * Math.min((w - 95) / 1500, (h - 104) / 1820);
  const b = D.bounds,
    tl = pix(b[0], b[3]);
  ctx.fillStyle = "#e7ebe1";
  ctx.fillRect(0, 0, w, h);
  ctx.drawImage(img, tl[0], tl[1], (b[2] - b[0]) * scale, (b[3] - b[1]) * scale);
  ctx.fillStyle = tab === "water" ? "#f6f7ef55" : "#fbfff132";
  ctx.fillRect(0, 0, w, h);
  const style = layerStyle();
  labels = [];
  markers = [];
  if (nearbyMode()) {
    ctx.save();
    ctx.imageSmoothingEnabled = false;
    ctx.globalAlpha = 0.92;
    ctx.drawImage(nearbyField().image, tl[0], tl[1], (b[2] - b[0]) * scale, (b[3] - b[1]) * scale);
    ctx.restore();
    const [x, y] = pix(...at((selected + 0.5) * seg));
    for (const [col, lw] of [
      ["white", 4],
      ["#19282d", 1.7],
    ]) {
      ctx.beginPath();
      ctx.arc(x, y, radius * scale, 0, 2 * Math.PI);
      ctx.lineWidth = lw;
      ctx.strokeStyle = col;
      ctx.stroke();
    }
    badge(zone(selected), x + radius * scale + 15, y - 10, "#19282d", "#fff");
  } else if (tab === "water" || localShelter()) drawWater(style);
  else {
    const lw = clamp(scale * 31, 10, 22),
      c = style.colors;
    stroke(0, D.length, lw + 5, "#fffef5ef");
    stroke(0, D.length, lw + 2, "#355350");
    stroke(selected * seg, (selected + 1) * seg, lw + 8, "#0e2730");
    stroke(selected * seg, (selected + 1) * seg, lw + 4, "#fff");
    ctx.lineCap = "butt";
    for (let i = 0; i < 20; i++) {
      let v = style.vals[i];
      stroke(
        i * seg,
        (i + 1) * seg,
        lw,
        v === null ? "#979f9a" : colorRamp(c, (v - style.low) / (style.hi - style.low)),
      );
    }
    ctx.lineCap = "round";
    for (const i of [...Array(20).keys()].filter((j) => j !== selected).concat(selected)) {
      let [x, y] = pix(...at((i + 0.5) * seg)),
        [p, q] = pix(...at(i * seg)),
        [r, t] = pix(...at((i + 1) * seg));
      const norm = Math.hypot(t - q, r - p) || 1,
        side = i % 2 ? 1 : -1;
      let dx = ((q - t) / norm) * side,
        dy = ((r - p) / norm) * side;
      const active = i === selected;
      if (x < 0 || y < 0 || x > w || y > h) continue;
      if (!active && scale < 0.188 && i % 2 === 0) continue;
      let xx = x + dx * (active ? 33 : 24),
        yy = y + dy * (active ? 33 : 24);
      if (xx < 19 || xx > w - 19 || yy < 17 || yy > h - 17) {
        xx = x - dx * 23;
        yy = y - dy * 23;
      }
      if (!active && labels.some((a) => Math.abs(a.x - xx) < 29 && Math.abs(a.y - yy) < 20))
        continue;
      ctx.strokeStyle = active ? "#132e34" : "#354d46";
      ctx.lineWidth = active ? 2 : 1;
      ctx.beginPath();
      ctx.moveTo(x, y);
      ctx.lineTo(xx, yy);
      ctx.stroke();
      badge(
        zone(i),
        xx,
        yy,
        active ? "#112f32" : "#fffffff2",
        active ? "#fff" : "#1b4140",
        active ? 13 : 11,
        5,
        active ? 23 : 17,
      );
      labels.push({ x: xx, y: yy, i });
    }
  }
  if ($("points").checked)
    D.samples.forEach((site, i) => {
      const [x, y] = pix(site.x, site.y);
      ctx.fillStyle = "#fff";
      ctx.beginPath();
      ctx.arc(x, y, 5.2, 0, Math.PI * 2);
      ctx.fill();
      ctx.fillStyle = "#853762";
      ctx.beginPath();
      ctx.arc(x, y, 3.7, 0, Math.PI * 2);
      ctx.fill();
      markers.push({ x, y, i });
      if (zoom > 2) badge(site.sample_id, x - 30, y - 14, "#ffffffed", "#6b204b", 10, 4, 16);
    });
  if (zoom === 1) {
    let [x, y] = pix(...D.line[0]),
      [u, v] = pix(...D.line.at(-1));
    badge("INLET", x, y - 18, "#153837", "#fff", 10);
    badge("OUTLET", u, v + 15, "#153837", "#fff", 10);
  }
  ctx.font = "bold 12px Arial";
  ctx.fillStyle = "#103536";
  ctx.textAlign = "center";
  ctx.fillText("N", 27, 21);
  ctx.beginPath();
  ctx.moveTo(27, 29);
  ctx.lineTo(21, 49);
  ctx.lineTo(27, 45);
  ctx.lineTo(33, 49);
  ctx.closePath();
  ctx.fill();
  const bar =
    [1, 2, 5, 10, 20, 25, 50, 100, 200, 250, 500, 1000]
      .filter((v) => v * scale < Math.min(105, w * 0.24))
      .at(-1) || 1;
  const right = w - 17,
    left = right - bar * scale;
  badge(bar + " m", (right + left) / 2, h - 28, "#ffffffe0", "#122d34", 11, 4, 17);
  ctx.lineWidth = 2;
  ctx.strokeStyle = "#183539";
  ctx.beginPath();
  ctx.moveTo(left, h - 19);
  ctx.lineTo(left, h - 14);
  ctx.lineTo(right, h - 14);
  ctx.lineTo(right, h - 19);
  ctx.stroke();
}
function fit() {
  zoom = tab === "water" ? 3.8 : 1;
  [cx, cy] = zoom === 1 ? middle : at((selected + 0.5) * seg);
  draw();
}
function centerZone() {
  [cx, cy] = at((selected + 0.5) * seg);
  draw();
}
function changeZoom(f, x = w / 2, y = h / 2) {
  const before = world(x, y),
    newZ = clamp(zoom * f, 1, 36);
  cx = before[0] - ((before[0] - cx) * zoom) / newZ;
  cy = before[1] - ((before[1] - cy) * zoom) / newZ;
  zoom = newZ;
  if (zoom === 1) [cx, cy] = middle;
  draw();
}

function metrics(id, items) {
  $(id).innerHTML = items
    .map(
      (a) => `<div class="metric"><span>${a[0]}</span><b>${a[1]}</b><small>${a[2]}</small></div>`,
    )
    .join("");
}
function heading(id, description) {
  const [lon, lat] = D.midpoints[selected];
  $(id).innerHTML =
    `<div class="row"><h3><span class="zoneID">Zone ${zone(selected)}</span> &nbsp; ${bounds(selected)}</h3><div class="inline"><button data-shift="-1" aria-label="Previous zone">‹</button><button data-shift="1" aria-label="Next zone">›</button></div></div><p class="small">Centreline midpoint · ${lat.toFixed(5)}, ${lon.toFixed(5)} · WGS84</p><p>${description}</p>`;
}
function timeSeries() {
  const item = D.days[day],
    block = Math.floor(day / 35),
    k = day % 35;
  $("date").textContent = new Date(item.forcing_date + "T12:00:00Z").toLocaleDateString("en-GB", {
    day: "numeric",
    month: "short",
    year: block ? undefined : "numeric",
    timeZone: "UTC",
  });
  $("flowQ").textContent = item.q_m3_s + " m³/s" + (item.flag ? " · E" : "");
  $("day").value = day + 1;
  $("dayout").textContent = `Day ${day + 1} / 105`;
  choose("[data-block]", "block", block);
  $("phase").innerHTML =
    (block
      ? `<b class="highlight">Repeat ${block}.</b> The same 35 days run again, with no new release.`
      : "Three rises in one spring. Hollow points mark estimated daily means.") +
    (item.flag ? " <b>E = agency estimate.</b>" : "");
  const days = D.days.slice(0, 35),
    x = (i) => 24 + i * 17.8,
    y = (q) => 82 - q * 1.32;
  let line = days.map((d, i) => `${x(i)},${y(d.q_m3_s)}`).join(" ");
  let svg = `<path d="M24,82 L${line} L${x(34)},82Z" fill="#dff1f1"/>`;
  for (let n of [0, 25, 50])
    svg += `<path d="M24,${y(n)}H630" stroke="#c2d5d3" stroke-dasharray="3 3"/><text x="18" y="${y(n) + 3}" text-anchor="end">${n}</text>`;
  svg += `<polyline points="${line}" fill="none" stroke="#146678" stroke-width="2.5" stroke-linejoin="round"/>`;
  for (const [i, l] of [
    [0, "27 Apr"],
    [7, "4 May"],
    [15, "12 May"],
    [23, "20 May"],
    [28, "25 May"],
    [34, "31 May"],
  ])
    svg += `<text x="${x(i)}" y="99" text-anchor="${i === 0 ? "start" : i === 34 ? "end" : "middle"}">${l}</text>`;
  for (const i of [2, 19, 28]) {
    const q = days[i].q_m3_s;
    svg += `<text x="${x(i)}" y="${Math.max(11, y(q) - 10)}" font-weight="bold" text-anchor="middle">${q}</text>`;
  }
  days.forEach((d, i) => {
    if (d.flag)
      svg += `<circle cx="${x(i)}" cy="${y(d.q_m3_s)}" r="3.7" fill="white" stroke="#146678" stroke-width="1.6"/>`;
  });
  svg += `<path d="M${x(k)},13 V82" stroke="#bb4b1e" stroke-width="1.6" stroke-dasharray="3 3"/><circle cx="${x(k)}" cy="${y(item.q_m3_s)}" r="5" fill="#bf501e" stroke="#fff" stroke-width="1.7"/>`;
  $("hydro").innerHTML = svg;
}
function residence() {
  choose("[data-routing]", "routing", routing);
  choose("[data-anchor]", "anchor", anchor);
  const valid = day >= anchor;
  choose("[data-size]", "size", size);
  const now = count("rest_n"),
    stay = count("persistent_n"),
    initialN = sum(initial()),
    n = sum(stay);
  const others = sum(now) - n,
    base = size ? 1000 : 5000;
  metrics("summary", [
    [
      "Stayed in place",
      valid ? fmt(n) : "—",
      valid
        ? `${pct(n, initialN)} of ${fmt(initialN)} on day ${anchor + 1}`
        : "Starts on day " + (anchor + 1),
    ],
    ["All at rest", fmt(sum(now)), `${fmt(sum(count("buried_n")))} under cover`],
    ["Exited", fmt(count("exited_n")), `of ${fmt(base)} parcels`],
  ]);
  let detail = valid
    ? `<b>${fmt(n)} parcels</b> have stayed continuously since ${anchor === 1 ? "28 April" : "31 May"}. ${fmt(others)} others are at rest after later movement.`
    : `This comparison begins at the end of day ${anchor + 1}. The bars show the current inventory after travel.`;
  if (valid && !initialN)
    detail =
      "No grains in this group were eligible at the start. Later arrivals still count in the current inventory.";
  if (anchor === 34 && valid)
    detail +=
      " The starting group includes all post-transport stops at the end of the recorded spring.";
  if (day === 104 && anchor === 1 && !size && routing === "anuga") {
    const lead = topIndex(S.anuga.v105),
      rk = (key) => S[key].v105.filter((v) => v > S[key].v105[lead]).length + 1;
    detail += ` <b>Zone ${zone(lead)}</b> leads on average across 16 seeds. It ranks ${rk("paths")} with 2D paths and ${rk("distributed")} with distributed sources.`;
  }
  if (day === 104 && anchor === 1 && !size && routing === "paths") {
    detail +=
      " The highest count is near the 612 m bend. Many stops there fall on triangle edges and depend on the grid.";
  }
  const reconcile = [
    ["unreleased_n", "unreleased"],
    ["never_moved_n", "yet to move"],
    ["moving_n", "in motion"],
  ]
    .filter(([key]) => count(key))
    .map(([key, label]) => fmt(count(key)) + " " + label);
  if (reconcile.length) detail += " " + reconcile.join(" · ") + ".";
  $("persistenceNote").innerHTML = detail;
  $("events").textContent =
    "Today   ·   " +
    fmt(count("burials")) +
    " burials   ·   " +
    fmt(count("exposures")) +
    " exposures   ·   " +
    fmt(count("remobilizations")) +
    " restarts";
  const top = Math.max(1, ...now);
  $("bars").innerHTML = now
    .map((v, i) => {
      const description = `Zone ${zone(i)} · ${stay[i]} stayed · ${v} at rest`;
      return `<button data-zone="${i}" aria-label="${description}" title="${description}" aria-pressed="${i === selected}"><i class="arrive" style="height:${((v - stay[i]) / top) * 78}%"></i><i class="hold" style="height:${(stay[i] / top) * 78}%"></i><span class="barsLabel">${zone(i)}</span></button>`;
    })
    .join("");
  const before = initial()[selected],
    here = stay[selected];
  const causes = D.survivors.filter(
    (c) =>
      c.day === day + 1 &&
      c.zone === selected + 1 &&
      (!size || c.diameter_mm === D.sizes[size - 1]),
  );
  const current = causes.filter((c) => c.routing === routing);
  const other = causes.filter((c) => c.routing !== routing);
  const covered = sum(current.map((c) => c.cover)),
    weak = sum(current.map((c) => c.weak));
  const later = anchor === 34 && day === 104 && !size;
  $("mechanisms").hidden = !later && (anchor !== 1 || ![34, 104].includes(day));
  const edge = D.edges.find((c) => c.zone === selected + 1);
  let message = here
    ? `Cover protected <b>${covered} of ${here}</b> when stress exceeded the grain threshold. `
    : "";
  if (weak) message += `${weak} always had stress below threshold. `;
  message += `With ${routing === "anuga" ? '<a href="Paths.html">individual 2D paths</a>' : "reach means"}, ${sum(other.map((c) => c.n))} stayed here.`;
  if (edge && day === 104 && !size && edge.stayed) {
    message += ` In the 2D run, ${edge.on_face} of ${edge.stayed} stopped on triangle edges.`;
    if (edge.on_face > edge.stayed / 2) message += " The grid strongly affects this concentration.";
  }
  if (later) {
    const c = D.cohorts.find((r) => r.routing === routing && r.zone === selected + 1);
    message = c.initial_n
      ? `Across 16 seeds, <b>${pct(c.continuous_n, c.initial_n)}</b> of the day 35 group here stayed through both repeats. Its mean starting count was ${c.initial_n.toFixed(1)}.`
      : "There were no day 35 residents in this zone across the 16 runs.";
  }
  $("mechanisms").innerHTML = message;
  const reworked = count("reworked" + (anchor + 1))[selected],
    arrived = now[selected] - here - reworked;
  heading(
    "ztext",
    valid
      ? (before
          ? `<b>${here} of ${before} stayed (${pct(here, before)})</b>. ${before - here} restarted. `
          : `No eligible parcels here on day ${anchor + 1}. `) +
          `Of ${now[selected]} now at rest, ${reworked} moved and settled again in this zone and ${arrived} are new to its starting inventory.`
      : `${now[selected]} parcels are resting here after moving. Tracking begins on day ${anchor + 1}.`,
  );
}
function crossSection() {
  let f = indexForDay();
  if (f < 0) {
    $("section").innerHTML = "";
    $("waterNote").textContent = "This preview has no solution for the selected day.";
    return;
  }
  const a = F.audit[f];
  $("r41").hidden = $("layer").value !== "threshold";
  $("r41").innerHTML =
    "<b>At 0.612 km</b> mean shear is " +
    a.r41_mean_pa.toFixed(2) +
    " Pa. Above-threshold cells account for " +
    (a.r41_fraction_above * 100).toFixed(1) +
    "% of the forward flow proxy. " +
    (a.r41_connected_above
      ? "An above-threshold path spans this reach."
      : "No connected path exceeds the threshold.") +
    " This does not give the chance of passage.";
  metrics("waterStats", [
    ["Median shear", a.shear_median_pa.toFixed(1) + " Pa", "Across 193 reaches"],
    ["Median speed", a.velocity_median_m_s.toFixed(2) + " m/s", "Forward flow"],
    ["Outlet mismatch", a.max_q_error_pct.toFixed(2) + "%", "Largest final check"],
  ]);
  $("waterNote").textContent =
    `${fmt(a.triangles)} triangles. The calculation at ${a.q_m3_s} m³/s stabilized after ${fmt(a.time_s)} model seconds. Only cells connected to the inlet enter the transport calculation.`;
  const cs = F.sections[selected],
    z = cs.bed,
    off = f * F.n;
  const depth = cs.idx.map((i) => (i >= 0 ? H[off + i] / 1000 : 0)),
    top = z.map((b, i) => b + depth[i]);
  const wet = depth.filter((n) => n > 0);
  heading(
    "waterZone",
    `Cross-section at ${km(seg * (selected + 0.5))} km · maximum model depth ${Math.max(...wet, 0).toFixed(2)} m. Blue shading shows connected water.`,
  );
  const lo = Math.floor(Math.min(...z) * 2) / 2,
    high = Math.min(Math.max(...top) + 0.3, lo + 5);
  const x = (i) => 55 + 6.3 * i,
    y = (n) => 136 - clamp((n - lo) / (high - lo), 0, 1) * 105;
  let svg = '<text x="55" y="15">Elevation · m</text>';
  for (let alt = lo; alt <= high; alt += high - lo > 3 ? 1 : 0.5)
    svg += `<path d="M55,${y(alt)}H624" stroke="#dce4df"/><text x="49" text-anchor="end" y="${y(alt) + 4}">${alt.toFixed(1)}</text>`;
  const earth = z.map((b, i) => [x(i), y(b)].join(",")).join(" ");
  svg += `<polygon points="55,136 ${earth} 622,136" fill="#ded3ba"/><polyline points="${earth}" fill="none" stroke="#927855" stroke-width="1.5"/>`;
  for (let i = 0; i < 90; i++) {
    if (depth[i] || depth[i + 1]) {
      const p = [
        [x(i), y(z[i])],
        [x(i), y(top[i])],
        [x(i + 1), y(top[i + 1])],
        [x(i + 1), y(z[i + 1])],
      ];
      svg += `<polygon points="${p.map((v) => v.join(",")).join(" ")}" fill="#59aaca" stroke="#59aaca" stroke-width=".7"/>`;
    }
  }
  svg += `<line x1="${x(45)}" y1="26" x2="${x(45)}" y2="137" stroke="#254249" stroke-dasharray="3 3"/><text x="55" y="156">45 m left</text><text text-anchor="middle" x="${x(45)}" y="156">Centreline</text><text text-anchor="end" x="622" y="156">45 m right</text>`;
  if (Math.max(...top) > high)
    svg += '<text text-anchor="end" x="622" y="15">High banks cropped</text>';
  $("section").innerHTML = svg;
  const w = D.widths[f * 20 + selected];
  const pairs = w.paired
    ? `The BC Freshwater Atlas covers ${w.paired} of ${w.sections} section centres. Median overlap is ${pct(w.median_overlap, 1)} of the combined width at those sections. The mapped stage is unknown.`
    : `No paired Atlas width is available at any of these ${w.sections} sections.`;
  const clipped = w.clipped_wet
    ? ` At ${w.clipped_wet} sections the water reaches the measurement limit.`
    : "";
  $("waterSupport").innerHTML =
    `<b>Zone ${zone(selected)} · Median model width ${w.median_wet_m.toFixed(1)} m.</b> ${pairs}${clipped}`;
}
function neighbourhoods() {
  choose("[data-radius]", "radius", radius);
  const info = nearbyField(),
    selectedRow = info.zonal[selected],
    peak = Math.max(...info.zonal.map((z) => z.mean_minimum), 1);
  const ranked = selectedRow.rank ? "Rank " + selectedRow.rank + " of 20." : "No common retention.";
  heading(
    "nearZone",
    `The average of the eight-case minimum along this zone is <b>${selectedRow.mean_minimum.toFixed(1)} parcels</b> per ${radius} m radius circle. ${ranked} Across the same centres the average maximum is ${selectedRow.mean_maximum.toFixed(1)}.`,
  );
  $("nearNote").textContent =
    "Each model uses 16 releases of 5,000 parcels. The eight tests combine four water grids with two ways of computing local shear. The smallest mean is taken at each point before averaging along the channel.";
  $("nearBars").innerHTML = info.zonal
    .map(
      (r, i) =>
        `<button data-zone="${i}" aria-pressed="${selected === i}"><span>Zone ${zone(i)}</span><i style="width:${(100 * r.mean_minimum) / peak}%"></i><b>${r.mean_minimum.toFixed(1)}</b></button>`,
    )
    .join("");
}
function sensitivity() {
  const useMap = nearbyMode();
  $("nearPanel").hidden = !useMap;
  $("scenarioPanel").hidden = useMap;
  $("nearToggle").textContent = useMap ? "Compare scenarios" : "Compare 2D locations";
  choose("[data-end]", "end", end);
  if (useMap) {
    $("seedInfo").textContent = "8 cases · 128 runs";
    return neighbourhoods();
  }
  const item = S[variant],
    base = S[reference],
    mean = (a) => a["d" + end + "_mean_n"];
  const delta = mean(item) - mean(base);
  $("variant").value = variant;
  $("seedInfo").textContent = `${item.seeds} random seeds per case`;
  $("scenarioNote").textContent = note[variant][2];
  metrics("scenarioStats", [
    ["Mean that stayed", fmt(mean(item)), "All sizes"],
    [
      "Seed range",
      fmt(item["d" + end + "_min_n"]) + "–" + fmt(item["d" + end + "_max_n"]),
      "Same assumptions",
    ],
    ["Survival", pct(mean(item), item.anchor_mean_n), "Of day 2 group"],
  ]);
  $("scenarioChange").innerHTML =
    variant === reference
      ? "Reference case. Repeat discharges are identical. The model allows renewed local scour variability."
      : `<b>${fmt(Math.abs(delta))} ${delta < 0 ? "fewer" : delta > 0 ? "more" : "difference in"} parcels</b> on average compared with the reference. See the case description for which inputs changed.`;
  if (
    variant.startsWith("paths_linear") ||
    [
      "paths",
      "anuga",
      "smooth",
      "mixing",
      "coarse",
      "cut",
      "fine",
      "paths_cut",
      "paths_coarse",
      "paths_fine",
      "paths_linear",
      "paths_filter",
    ].includes(variant)
  ) {
    $("scenarioChange").innerHTML +=
      ` On day 3, <b>${item.surface}</b> of 1,000 coarse parcels were at rest on the surface in reach 41 at day’s end and <b>${item.beyond}</b> were past it (seed 42026).`;
  }
  const list = [
    ...new Set([
      reference,
      "paths",
      "paths_coarse",
      "paths_fine",
      "paths_linear",
      "paths_filter",
      "rectangular",
      "mixing",
      "mineral",
      "quarter_open",
      "closed",
      "paths_closed",
      "fixed_sites",
      "distributed",
      variant,
    ]),
  ].filter((k) => k in S);
  const mx = Math.max(...Object.values(S).map(mean), 1);
  $("compare").innerHTML = list
    .map(
      (k) =>
        `<button data-scenario="${k}" aria-pressed="${k === variant}"><span>${note[k][1]}</span><i style="width:${(100 * mean(S[k])) / mx}%"></i><b>${fmt(mean(S[k]))}</b></button>`,
    )
    .join("");
  $("springLink").hidden = !D.springs;
  const pairs = D.influence.filter((d) => d.zone === selected + 1 && !d.reused);
  const refRow = D.influence.filter((d) => d.zone === selected + 1 && d.omitted === 0);
  const inputRows = [0, ...D.siteProfile.map((x) => x.omitted)];
  $("siteTable").innerHTML =
    "<table><thead><tr><th>Omit site</th><th>Reach</th><th>2D paths</th><th>Reaches changed</th></tr></thead><tbody>" +
    inputRows
      .map((id) => {
        const row = D.siteProfile.find((x) => x.omitted === id),
          changed = row ? row.changed_reaches : 0;
        const sample = changed ? pairs.filter((x) => x.omitted === id) : refRow;
        const key = "mean_day" + end;
        return (
          "<tr><td>" +
          (id || "None") +
          "</td><td>" +
          sample.find((x) => x.routing === "anuga")[key].toFixed(1) +
          "</td><td>" +
          sample.find((x) => x.routing === "paths")[key].toFixed(1) +
          "</td><td>" +
          changed +
          "</td></tr>"
        );
      })
      .join("") +
    "</tbody></table>";
  $("siteHeader").textContent = "Zone " + zone(selected) + " · Leave one sample out";
  const rowKey = "d" + end + "_mean";
  $("gaugeTable").innerHTML =
    "<table><thead><tr><th>Daily series</th><th>Reach</th><th>2D paths</th></tr></thead><tbody>" +
    ["published", "previous", "following"]
      .map((schedule, i) => {
        const r = D.gauge.filter((g) => g.scenario === schedule && g.zone === selected + 1);
        const numbers = ["anuga", "paths"].map((mode) => r.find((g) => g.routing === mode)[rowKey]);
        return `<tr><td>${["WSC published", "Previous flow", "Following flow"][i]}</td><td>${numbers[0].toFixed(2)}</td><td>${numbers[1].toFixed(2)}</td></tr>`;
      })
      .join("") +
    "</tbody></table>";

  const grade = D.rankings.find((r) => r.day === end && r.zone === selected + 1);
  const v = item["v" + end][selected],
    b = base["v" + end][selected];
  const rank = item["v" + end].filter((x) => x > v).length + 1;
  heading(
    "scenarioZone",
    `Mean of <b>${v.toFixed(1)} parcels</b> compared with ${b.toFixed(1)} in the reference. ${v ? "Rank " + rank + " of 20 by number remaining." : "No continuous retention in this case."} This zone ranked in the top three in ${grade.cases_top_3} of ${D.rankCases} flow and routing tests.`,
  );
}
function bedrock() {
  choose("[data-rock]", "rock", rockSize);
  const limiting = D.critical[rockSize],
    fraction = beta / 100;
  const ids = D.peak
    .map((v, i) => i)
    .filter((i) => D.line[i][2] < seg * (selected + 1) && D.line[i + 1][2] > seg * selected);
  const peak = Math.max(...ids.map((i) => D.peak[i])),
    required = 100 * Math.max(0, 1 - limiting / peak);
  heading(
    "rockZone",
    `Peak modelled shear reaches <b>${peak.toFixed(1)} Pa</b>. The exposed-grain threshold for ${D.sizes[rockSize]} mm gold is ${limiting.toFixed(2)} Pa.`,
  );
  $("rockExplain").innerHTML =
    `At the zone’s strongest reach, a fitted slot would need to reduce shear by <b>at least ${required.toFixed(1)}%</b> to prevent restart by shear alone. Any additional pivot resistance is excluded.`;
  $("betaOut").textContent = beta + "%";
  const hold = D.slots[rockSize][Math.round(beta * 2)];
  metrics(
    "rockHistory",
    hold.map((v, k) => [
      ["1939 window", "Repeat 1", "Repeat 2"][k],
      pct(v, 1),
      "Through day " + 35 * (k + 1),
    ]),
  );
  const safe = sum(
    D.peak.map((tau, i) => (tau * fraction <= limiting ? D.line[i + 1][2] - D.line[i][2] : 0)),
  );
  $("rockResult").innerHTML =
    `With that transmission, <b>${pct(safe, D.length)}</b> of the route stays at or below the threshold, conditional on shelter. Actual exposed slot coverage is unknown.`;
  if (localShelter()) {
    const row = F.shelterZones.find(
      (z) => z.zone === selected + 1 && z.diameter_mm === D.sizes[rockSize],
    );
    const linear = $("layer").value === "linear",
      prefix = linear ? "linear_" : "";
    const quantile = (p) => row[prefix + "reduction_p" + p + "_pct"].toFixed(1);
    const area = sum(
      shelterByCell
        .filter((c) => c.zone === selected + 1 && shelterPeak(c) * fraction <= limiting)
        .map((c) => c.area),
    );
    const share = row[prefix + "off_peak_area_pct"];
    heading(
      "rockZone",
      `For ${D.sizes[rockSize]} mm gold the median required reduction is <b>${quantile(50)}%</b>. The middle 80% of screened area needs ${quantile(10)}–${quantile(90)}%. The critical shear is ${limiting.toFixed(2)} Pa.`,
    );
    $("rockExplain").innerHTML =
      `Across ${row.cells} continuously wet cells (${Math.round(row.area_m2).toLocaleString("en-US")} m²), <b>${share.toFixed(1)}%</b> of the area saw its greatest shear below the largest discharge. ` +
      (linear
        ? "Values sample the continuous shear at each triangle’s centre."
        : "Each triangle uses its own modelled shear.");
    $("rockResult").innerHTML =
      `At this transmission, <b>${pct(area, row.area_m2)}</b> of the screened area in Zone ${zone(selected)} would remain at or below the threshold. This assumes an exposed slot with no extra resistance to rolling. The actual area of slots is unknown.`;
  }
  $("samples").innerHTML =
    `<table><thead><tr><th>Site</th><th>km</th><th>Cobble</th><th>Pebble</th><th>Rock exposed</th></tr></thead><tbody>${D.samples.map((s, i) => `<tr class="${Math.floor(s.station_m / seg) === selected ? "active" : ""}"><td><button data-site="${i}">${s.sample_id}</button></td><td>${km(s.station_m)}</td><td>${s.cobble_pct}%</td><td>${s.pebble_pct}%</td><td>${s.bedrock_exposed}</td></tr>`).join("")}</tbody></table>`;
}
function refresh() {
  $("time").hidden = !["stay", "water"].includes(tab);
  if (!$("time").hidden) timeSeries();
  if (tab === "stay") residence();
  if (tab === "water") crossSection();
  if (tab === "unc") sensitivity();
  if (tab === "rock") bedrock();
  legend();
  draw();
}
function setDay(d) {
  day = clamp(d, 0, 104);
  refresh();
}
function setZone(i, focus = false) {
  selected = (i + 20) % 20;
  if (focus || zoom > 1.05) centerZone();
  refresh();
}
function stop() {
  clearInterval(timer);
  timer = null;
  $("play").textContent = "▶ Play";
}
function setTab(name) {
  stop();
  tab = name;
  choose("[data-tab]", "tab", name);
  Object.keys(layers).forEach((k) => ($(k).hidden = k !== name));
  $("layer").innerHTML = layers[name]
    .map(([v, label]) => `<option value="${v}">${label}</option>`)
    .join("");
  $("layer").disabled = layers[name].length === 1;
  $("maphead").textContent = {
    stay: "2.88 km study reach",
    water: "ANUGA · cells",
    unc: "Scenario comparison",
    rock: "Conditional shelter",
  }[name];
  $("foot").textContent = {
    stay: "One normalized kilogram · 5,000 parcels · Open gravel reference",
    water: "GeoBC LiDAR · June 2024   /   Water Survey of Canada · Station 08KE004",
    unc: "Compare model assumptions · No scenario probabilities assigned",
    rock: "Site observations from BC ARIS 40787 · June and July 2021",
  }[name];
  if (tab === "water" && day % 35 === 34) day -= 15;
  if (tab === "rock") $("points").checked = true;
  fit();
  refresh();
}

function hit(x, y) {
  const marker = markers.find((p) => Math.hypot(p.x - x, p.y - y) < 8);
  const label = labels
    .slice()
    .reverse()
    .find((p) => Math.abs(p.x - x) < 14 && Math.abs(p.y - y) < 12);
  const coords = world(x, y),
    v = nearest(...coords);
  if (marker) return { ...v, z: Math.floor(D.samples[marker.i].station_m / seg), site: marker.i };
  if (label) return { ...v, z: label.i };
  return v;
}
function sampleCell(x, y) {
  const offset = indexForDay() * F.n;
  if (offset < 0) return -1;
  const X = (x - F.origin[0]) * 10,
    Y = (y - F.origin[1]) * 10;
  const outside = (a, b) =>
    (verts[2 * b] - verts[2 * a]) * (Y - verts[2 * a + 1]) -
      (verts[2 * b + 1] - verts[2 * a + 1]) * (X - verts[2 * a]) <
    0;
  for (let i = 0; i < F.n; i++) {
    if (localShelter() ? !shelterByCell[i] : !H[i + offset]) continue;
    const a = tri[i * 3],
      b = tri[i * 3 + 1],
      c = tri[i * 3 + 2];
    if (!outside(a, b) && !outside(b, c) && !outside(c, a)) return i + offset;
  }
  return -1;
}
function tooltip(e) {
  const x = e.offsetX,
    y = e.offsetY,
    o = hit(x, y),
    tip = $("hover");
  let desc = "";
  if (o.site !== undefined) {
    const s = D.samples[o.site];
    desc = `<b>Site ${s.sample_id} · ${km(s.station_m)} km</b><br>${s.site_type.replace("_", " ").toLowerCase()}<br>${s.cobble_pct}% cobbles · ${s.pebble_pct}% pebbles<br>Exposed rock recorded · ${s.bedrock_exposed}`;
  } else if (tab === "water") {
    let k = sampleCell(...world(x, y));
    if (k >= 0)
      desc = `<b>${km(chain[k % F.n] / 10)} km · Zone ${zone(o.z)}</b><br>${(T[k] / 10).toFixed(1)} Pa bed shear<br>${(H[k] / 1000).toFixed(2)} m depth<br>${(Math.hypot(U[k], V[k]) / 100).toFixed(2)} m/s speed`;
  } else if (localShelter()) {
    const k = sampleCell(...world(x, y));
    if (k >= 0) {
      const cell = shelterByCell[k % F.n],
        tau = shelterPeak(cell);
      const q = $("layer").value === "linear" ? cell.linearQ : cell.q;
      desc = `<b>Zone ${zone(cell.zone - 1)} · ${D.sizes[rockSize]} mm</b><br>Peak ${tau.toFixed(1)} Pa at ${q.toFixed(2)} m³/s<br>${need(tau).toFixed(1)}% reduction required<br>Conditional · no surveyed slot`;
    }
  } else if (nearbyMode()) {
    const values = localCount(...world(x, y));
    if (values)
      desc = `<b>Within ${radius} m · Day ${end}</b><br>Smallest mean · ${values[0].toFixed(2)} parcels<br>Largest mean · ${values[1].toFixed(2)} parcels<br>Eight 2D cases · 5 m grid`;
  } else if (o.distance * scale < 53) {
    let q = layerStyle(),
      n = q.vals[o.z];
    desc = `<b>Zone ${zone(o.z)} · ${bounds(o.z)}</b><br>${q.label} · ${n === null ? "—" : Number(n.toFixed(1)) + q.unit}`;
  }
  tip.hidden = !desc;
  if (desc) {
    tip.innerHTML = desc;
    tip.style.left = clamp(x + 12, 5, w - tip.offsetWidth - 6) + "px";
    tip.style.top = clamp(y - tip.offsetHeight - 8, 5, h - tip.offsetHeight - 5) + "px";
  }
}
map.addEventListener("pointerdown", (e) => {
  map.setPointerCapture(e.pointerId);
  $("hover").hidden = true;
  pan = { x: e.offsetX, y: e.offsetY, cx, cy, d: 0 };
});
map.addEventListener("pointermove", (e) => {
  if (!pan) {
    tooltip(e);
    return;
  }
  const a = e.offsetX - pan.x,
    b = e.offsetY - pan.y;
  pan.d = Math.max(pan.d, Math.hypot(a, b));
  if (pan.d > 4) {
    cx = clamp(pan.cx - a / scale, D.bounds[0], D.bounds[2]);
    cy = clamp(pan.cy + b / scale, D.bounds[1], D.bounds[3]);
    draw();
  }
});
map.addEventListener("pointerup", (e) => {
  if (!pan) return;
  const click = pan.d <= 4;
  pan = null;
  if (click) {
    const target = hit(e.offsetX, e.offsetY);
    if (target.site !== undefined) {
      setTab("rock");
      setZone(target.z);
      tooltip(e);
    } else setZone(target.z);
  }
});
map.onpointercancel = () => (pan = null);
map.addEventListener("pointerleave", () => ($("hover").hidden = true));
map.addEventListener("keydown", (e) => {
  if (["ArrowLeft", "ArrowRight", "ArrowUp", "ArrowDown"].includes(e.key)) {
    e.preventDefault();
    setZone(selected + (["ArrowLeft", "ArrowUp"].includes(e.key) ? -1 : 1));
  }
});
map.addEventListener(
  "wheel",
  (e) => {
    if (!e.ctrlKey && !e.metaKey) return;
    e.preventDefault();
    changeZoom(e.deltaY > 0 ? 0.8 : 1.25, e.offsetX, e.offsetY);
  },
  { passive: false },
);
$("grains").innerHTML = ["All sizes", ...D.sizes.map((v) => v + " mm")]
  .map((s, i) => `<button data-size="${i}">${s}</button>`)
  .join("");
$("rockSizes").innerHTML = D.sizes
  .map((s, i) => `<button data-rock="${i}">${s} mm</button>`)
  .join("");
$("variant").innerHTML = Object.keys(S)
  .map((k) => `<option value="${k}">${note[k][0]}</option>`)
  .join("");
$("variant").onchange = (e) => {
  variant = e.target.value;
  refresh();
};
$("nearToggle").onclick = () => {
  $("layer").value = nearbyMode() ? "average" : "near";
  refresh();
};
document.addEventListener("click", (e) => {
  const b = e.target.closest("button");
  if (!b) return;
  const d = b.dataset;
  if ("tab" in d) setTab(d.tab);
  if ("inspect" in d) {
    selected = 4;
    setTab("water");
    day = 2;
    $("layer").value = "threshold";
    zoom = 17;
    [cx, cy] = at(620);
    refresh();
    if (innerWidth <= 945) $("time").scrollIntoView();
  }
  if ("zone" in d) setZone(+d.zone);
  if ("radius" in d) {
    radius = Number(d.radius);
    refresh();
  }
  if ("shift" in d) setZone(selected + Number(d.shift));
  if ("anchor" in d) {
    anchor = +d.anchor;
    stop();
    setDay(Math.max(day, anchor));
  }
  if ("routing" in d) {
    routing = d.routing;
    refresh();
  }
  if ("size" in d) {
    size = Number(d.size);
    refresh();
  }
  if ("block" in d) {
    stop();
    setDay((day % 35) + Number(d.block) * 35);
  }
  if ("rock" in d) {
    rockSize = Number(d.rock);
    refresh();
  }
  if ("scenario" in d) {
    variant = d.scenario;
    refresh();
  }
  if ("end" in d) {
    end = Number(d.end);
    refresh();
  }
  if ("site" in d) {
    const s = D.samples[d.site];
    zoom = 3;
    setZone(Math.floor(s.station_m / seg), true);
  }
});
$("day").oninput = (e) => {
  stop();
  setDay(+e.target.value - 1);
};
$("hydro").onclick = (e) => {
  const pt = new DOMPoint(e.clientX, e.clientY).matrixTransform(
    $("hydro").getScreenCTM().inverse(),
  );
  stop();
  setDay(Math.floor(day / 35) * 35 + clamp(Math.round((pt.x - 24) / 17.8), 0, 34));
};
$("beta").oninput = (e) => {
  beta = Number(e.target.value);
  bedrock();
};
$("points").onchange = draw;
$("layer").onchange = refresh;
$("zin").onclick = () => {
  if (zoom === 1) centerZone();
  changeZoom(1.55);
};
$("zout").onclick = () => changeZoom(1 / 1.55);
$("home").onclick = () => {
  zoom = 1;
  [cx, cy] = middle;
  draw();
};
$("reset").onclick = () => {
  stop();
  setDay(0);
};
$("prev").onclick = () => {
  stop();
  setDay(day - 1);
};
$("next").onclick = () => {
  stop();
  setDay(day + 1);
};
$("play").onclick = () => {
  if (timer) {
    stop();
    return;
  }
  if (day === 104) setDay(tab === "stay" && anchor === 34 ? 34 : 0);
  $("play").textContent = "Ⅱ Pause";
  timer = setInterval(() => {
    setDay(day + 1);
    if (day >= 104) stop();
  }, 410);
};
$("openNotes").onclick = () => {
  stop();
  $("notes").showModal();
};
$("closeNotes").onclick = () => $("notes").close();
new ResizeObserver(draw).observe(box);
img.onload = draw;
img.src = "data:image/jpeg;base64," + D.base;
setTab("stay");
