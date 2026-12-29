# Two-dimensional hydraulics and grain routing

[Study results](../CYCLES.md) · [Terrain checks](TERRAIN.md) · [Flume tests](BENCHMARK.md) · [Mapped widths](WET_WIDTHS.md) · [Bed exchange equations](../../../docs/BED_STORAGE.md)

## Solver choice

The question is whether the same particles remain when local patches of weak and strong flow occur side by side. A single hydraulic radius and slope can mask both. [ANUGA 4.2.0](https://anuga.readthedocs.io/en/stable/) supplies a CPU finite-volume, wetting and drying shallow-water solver on unstructured triangles. Its Python interface runs on the study machine (Apple silicon, Python 3.12). The [Deltares Delft3D repository](https://github.com/Deltares/Delft3D) was considered for its flow and sediment capabilities. ANUGA let us run a verified native solver directly in the GoldFlow environment. All 2D calculations here used ANUGA. No Delft3D or 3D simulation is implied.

The [implementation](run.py) uses fixed topography. GoldFlow treats gold as a dilute tracer **with its own entrainment, settling, bedload and storage physics**. The host gravel sets burial and re-exposure conditions. It does not feed back to flow or change channel topography. The project does not prescribe an unobserved bulk sediment load to evolve the creek.

## Water problem

Use horizontal coordinates E and N in metres, NAD83(CSRS) / UTM zone 10N, EPSG:3157. Elevations refer to CGVD2013. In the interior, with bed z, depth h, velocity vector u and momentum per unit density m = h u, the depth-integrated balance has the form

    ∂h/∂t + div(m) = 0
    ∂m/∂t + div(m ⊗ u + g h² I / 2) = −g h grad(z) − τb / ρ
    τb = ρ g n² |u| u / h^(1/3)

This is total resistance. Partition between skin friction and form drag is unknown. For the study g = 9.81 m/s², freshwater density ρ = 1,000 kg/m³ and assumed uniform Manning n = 0.045 s/m^(1/3). Compare [ANUGA sediment physics](https://anuga.readthedocs.io/en/stable/appendices/sediment_physics.html). ANUGA's DE1 scheme advances on its own adaptive substeps. No rain, inflow from side channels, ice, wind, infiltration or engineering structures are prescribed.

* **Grid.** [mesh.py](mesh.py) projects the 193-reach, 2,881.26 m trace onto the [June 2024 GeoBC DEM](../README.md#terrain-and-channel). Extend 25 m upstream and 16 m downstream. Buffer by 85 m each side, trim to the raster with 1 m inset and simplify its perimeter by 2 m. Triangle, via MeshPy, uses a 29° minimum-angle request. Target maximum areas are 8 m² near the channel centre, 24 m² at 25–55 m and 80 m² farther out. Bilinear interpolation samples the 1 m DEM at each triangle centroid. Missing samples fail the build. Shift the origin to the DEM corner and subtract 900 m vertically inside ANUGA. Restore surveyed coordinates in exports.
* **Bed uncertainty.** Topographic LiDAR cannot resolve water depth. The reference preserves the DEM. A second 45,018-cell case lowers the low central terrain by at most 0.30 m. The scale comes from a local depth description in [ARIS 35071, PDF p. 15](https://apps.nrs.gov.bc.ca/pub/aris/Report/35071.pdf/#page=15). It is an assumption about possible missing relief, with no known relation to stage at the acquisition time. Multiply 0.30 m by clip((zref + 0.35 − z)/0.35, 0, 1) and clip(2 − 2 |lateral offset| / width, 0, 1). zref is the smoothed low-channel profile. No incision is applied to the real input raster.
* **Forcing.** Each distinct daily mean in each [continuous gauge window](../flood_evidence/README.md) is solved separately to a quasi-steady state. Initialize the profile with reach Manning depths and local longitudinal velocities. An inlet operator injects the recorded flow over cells more than 13 m upstream of the study start, within 20 m of the line and below zref + 0.25 m. Its momentum uses the upstream rectangular Manning velocity. Sides and the upstream end reflect. At the far downstream edge a stage boundary transmits momentum. Solve for level H from Q = Σ edge_length × max(H − z, 0)^(5/3) √S / n using the final bed gradient S and the actual mesh edge lengths. This assumes a normal outlet with no observed tailwater.
* **Checks.** For at least 2,040 simulated seconds, sample volume V and signed integrated fluxes at 120 s intervals. Check ΔV − Vin − Vboundary, with positive flux into the domain. Require the maximum absolute budget residual below 10⁻⁷ of total injection. In each of the last three intervals mean outlet Q must agree within 0.5% and Σ Aᵢ |Δhᵢ| / (120 Q) must be below 1%. Abort post-processing if not achieved within 7,200 s. These integral checks do not ensure pointwise convergence. The [flume benchmark](BENCHMARK.md) is separate and explicitly uses that test's default g. Avoid interpreting the forced end zones as evidence for a deposit.
* **Wet cells.** For coupling, require h > 0.02 m and a shared-edge path to the feed. Verify connectivity to the outlet. Check wall contacts in the audit tables. The water solver itself uses its native wet/dry tolerances. Steady snapshots omit subdaily peaks and flood-wave timing. A new daily discharge changes water instantaneously for transport. The 1939 repeats reuse measured daily values. They add no observed days.

## Two different ways to move the grains

**Reduced fields.** [coupling.py](coupling.py) retains all in-domain wet cells and assigns each centroid to the nearest channel station. Points exactly on an internal vertex belong to the downstream reach. For unit tangent t and cell area A, use weight A max(m · t, 0) to average h, downstream speed m · t / h and stress **after** evaluating ρ g n² |m|² / h^(7/3) in each cell. The 193 averages enter the existing event solver. The centroid flux proxy Σ A (m · t) / reach_length is a diagnostic of bends and binning. It is not a flux integration at faces. A wet-area alternative includes pools and backflow in the stress average. Another case applies the grain thresholds and the nonlinear rates before weighting (a rapid-mixing limit). A 45 m stress average checks sensitivity to short reaches. For gravel exchange only, the reference uses a centred 150 m stress window, length weighted and clipped at the ends.

**Direct paths.** [routes.py](routes.py) solves a separate limiting problem with no lateral dispersion. The [router](../../../src/goldflow/particles/mesh.py) follows each ID in E and N across actual triangles. The current direction comes from a locally conservative reconstruction of the archived centroid momentum. Speed, shear, settling class, stop and pickup rates use the original collocated ANUGA state. The same host texture and 150 m scour forcing apply by cell station. No transverse turbulence, lift over obstructions, subsurface flow, particle collisions or cross-slope gravity component is represented. A grain encountering a subcritical cell can halt exactly at the mesh face. Apparent fine lines of deposition therefore deserve special caution. The two routes are structural alternatives, with no probabilities attached.

1. Cut the wetted domain at the study ends using centroid stations. Keep the component touching both cuts. Assign total discharge Q to each cut in proportion to the positive forward face fluxes, zero along all other boundaries. Draw release faces from this inflow distribution and positions uniformly along each face. Hold position and preserve the last sediment cover while a cell is dry or disconnected. A moving grain stranded by drying lands on the surface. Renewed scour ranks are latent until the next active period.
2. Reconstruct signed internal discharges F₀ = length × (mᵢ + mⱼ) · normal / 2 with **unit** face normal. Stored solver centroids do not contain numerical Riemann fluxes. Find the closest balanced discharges by weighted projection, following the principle in [Odsæter et al.](https://arxiv.org/abs/1605.04076). If B maps signed internal fluxes to cell outflows, b is prescribed net boundary outflow per cell and C is diagonal, choose Cₑ = face length × harmonic mean depth / centroid distance. Solve

       (B C Bᵀ) φ = B F₀ + b       with one potential fixed
       F = F₀ − C Bᵀ φ

   This minimizes Σ (F − F₀)² / C subject to B F + b = 0. The depth weighting is a modelling choice. The [projection audit](../../../outputs/wingdam_cycles/paths/flux_projection.csv) reports the corrections, reversed directions and residuals. This is a reconstruction for tracking, not a second momentum solver.
3. Three balanced normal discharges on a triangle specify a constant vector with continuous normal flux. Use its direction and compute the exact distance to the next outgoing face. This is the divergence-free triangular case of [local semi-analytical particle tracking](https://publikationen.uni-tuebingen.de/xmlui/handle/10900/143170). Consume travel time at the grain speed, splitting at stops, restarts, faces and daily changes. A face reversal blocked on its outgoing side cannot restart a grain without displacement. Stop rates and mobility use the local cell, with no re-sampling of pores at ordinary face crossings.
   A wet cell with no outgoing flux above 10⁻¹¹ m³/s has no usable travel direction. Its movement and pickup rates are zero. It can still exchange sediment cover if connected. Dry cells and components cut off at the model ends preserve existing cover. The reference end cuts excluded four otherwise wet interior cells at 19.8 m³/s and 13 at 34.5 m³/s.
4. For common reporting only, project daily E,N positions onto the centreline. Travel distance accumulates along the 2D path. It can exceed the length of the creek. Reach-scale and direct simulations share the release seed, ID, size and release schedule. Subsequent stochastic draws diverge when histories differ.

The reach-41 connectivity check is independent of this projection. It searches for a directed chain of positive forward, above-threshold cells across reaches 40–42, using the sign of the mean shared-face momentum. It diagnoses a possible bypass. It says nothing about how particles would reach the path from the inlet.

## Grid and stress sensitivity

Each grid is generated from the same metre-scale DEM and uses identical inlet discharges. All three resolutions and the lowered-bed control use all 29 discharges. Doubling the area targets gives 22,811 triangles. Halving them gives 88,910. These grids need not be nested. The [fixed-point audit](FACES.md) isolates changes in what a stationary site would experience. The rerouted trials let arrival and residence change as well. The lowered-bed test on the original grid changes both terrain and the outlet stage inferred from it.

The shared-stress test applies a single bounded filter to the wet cells before evaluating transport. Partition each cell into three equal-area shares, one assigned to each edge. At a shared edge between wet cells i and j, replace both shares by (Aᵢ τᵢ + Aⱼ τⱼ)/(Aᵢ + Aⱼ). On every other edge retain the cell's own stress. Average the three shares within each cell. The integral of stress magnitude over wet area is preserved and a constant field is unchanged. This tests sensitivity to jumps across faces. It does not solve turbulence, alter water velocity or change the reach-scale scour forcing.

### Moving the threshold off cell edges

The separate `--linear-stress` calculation uses the same velocities, water depths, gravel forcing and conservative directions. It replaces the piecewise constant stress seen by gold with a continuous piecewise linear field. For each vertex j, take the weighted mean over its incident, connected wet triangles i of area Aᵢ. Within a triangle with barycentric coordinates Nⱼ(x), use

    τⱼ = Σᵢ Aᵢ τᵢ / Σᵢ Aᵢ
    τ(x) = Σⱼ Nⱼ(x) τⱼ

This is a mass-lumped projection, following the averaging in [Caboussat, Glowinski and Sicilian, eqs. 2–3](https://www.numdam.org/item/CRMATH_2006__343_6_431_0.pdf#page=3). Each wet triangle contributes one third of its area to each vertex. Summing over vertices preserves the integrated stress magnitude and leaves a constant field unchanged. The method can mix stresses between triangles that touch at only one vertex. Local extrema are attenuated.

Evaluate exposure and pickup at the resting point. With unit travel direction u, a negative directional derivative g = grad(τ) · u gives a distance (τ(x) − τc) / (−g) to the first threshold crossing. Stop there if it comes before the next face and no earlier event intervenes. A relative tolerance of 10⁻¹⁰ at the threshold prevents immediate pickup from roundoff. Use the midpoint of the available mobile segment to estimate speed, suspension and contact rate before truncating travel at a stochastic landing or at the end of the daily interval. Thus the threshold position is exact along the ray in this reconstructed field, while rates are approximate.

The [comparison](../../../outputs/wingdam_cycles/Contours.png) reveals how many apparent residents depended on a jump in stress at an element boundary. A continuous interpolation can concentrate grains on a threshold contour instead. Neither rule resolves turbulence at grain scale. The [conditional shelter calculation](SHELTER.md) samples the same two stress fields at fixed locations.

### Side boundaries

At 49.3 m³/s, on the unchanged terrain, the main solution touched the reflecting side wall in one connected cell with depth 0.022 m. The coarser solution touched it in one cell at 0.183 m and the finer in three cells up to 0.152 m. The coarser grid also made contact at 44.7 and 48.1 m³/s and the finer grid at 48.1 m³/s. There were no such contacts in the lowered-bed control or the 1938 run. These contacts allow boundary effects even when the global budget closes. Inspect `connected_wall_cells` and `wall_depth_max_m` in each audit. A larger surveyed floodplain and an observed downstream stage would help test this boundary choice.

## Rebuilding the water library

Use the optional hydro2d dependencies from the [study instructions](../CYCLES.md). The cached tables support ordinary runs without rebuilding. To regenerate the library on CPU, run from the repository root

```bash
cd studies/wingdam
python hydro2d/catalog.py --threads 4
python hydro2d/catalog.py --threads 4 --cut 0.3
python hydro2d/catalog.py --threads 4 --area 16
python hydro2d/catalog.py --threads 4 --area 4
python hydro2d/catalog.py --threads 4 --year 1938
python hydro2d/coupling.py
python hydro2d/wet_widths.py
```

The catalogue resumes completed discharges under `tmp/hydraulic`. Use fresh cache folders when changing data or solver settings. Use the full discharge set for the published comparisons. The coupling step requires complete coverage of each selected window and rejects missing or unconverged records. Each model grid uses the 29 distinct daily discharges in the 1939 window. For the 1938 control the main mesh uses 27 distinct daily discharges, of which two are common to 1939. An extra check interpolates *reach* responses from 11 main-grid solutions, with no extrapolation. Its purpose is to check the effect of subsampling discharge. It does not enter the hydraulic rank counts. A neighbouring cell can switch mobility class after a mesh change. Differences in platform, thread count and the last digits of input fields may also change individual stochastic histories near a threshold.

[Primary flow audits](../../../outputs/wingdam_cycles/flow/main_audit.csv) · [Volume histories](../../../outputs/wingdam_cycles/flow/main_balance.csv) · [Projection library](fields.csv) · [Cell archive](../../../outputs/wingdam_cycles/flow/cells.npz)

## Water archive contract

Run `goldflow cycles --config cycles.yaml --cells water.npz` with the corresponding `hydraulic_file` in the YAML. See [the reader](../../../src/goldflow/mesh_cycles.py) and [the study exporter](coupling.py). The archive is a NumPy NPZ without pickled objects. Let C be the number of triangles and Q the number of distinct daily discharges.

| Required key | Meaning |
|---|---|
| `crs`, `origin`, `xy` | Scalar projected CRS string, absolute E,N origin pair and vertex offsets in metres with shape (vertices, 2) |
| `cells` | C × 3 zero-based integer vertex indices, counter-clockwise. Cells may share an edge with at most one other cell. |
| `s`, `length`, `r` | Station per centroid and scalar centreline length in metres, zero-based reach index per centroid. Extend the mesh upstream (s < 0) and downstream (s ≥ length) to define transfers at both cuts. Use the nearest end reach outside. |
| `q` | Increasing unique positive daily discharges in m³/s for the requested forcing window |
| `h`, `hu`, `hv`, `tau`, `active` | Q × C arrays of depth in m, east and north depth-integrated velocity in m²/s, stress magnitude in Pa and Boolean connected wet mask. Finite values required, including on inactive cells. |
| `reach_fields_sha256` | Scalar hexadecimal SHA-256 digest of the paired reach CSV bytes after converting CRLF to LF. The host scour calculation depends on that file. |

The study export also stores areas, surface elevation `z`, original `z_dem`, tangents, feed and outlet IDs. The coupling checks for a connected route. Continuous flow arrays here are float32. The reach tables are computed from double-precision solver data and saved to 12 significant digits. Use the supplied files for reproducible grain runs. Supplying water from another solver requires checking vertical datums, units, normal directions, stress partition and boundary fluxes before interpreting results.
