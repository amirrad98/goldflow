# Flood storage and continuous residence

Use [the daily replay command](../studies/wingdam/CYCLES.md) for the coupled experiment. The existing steady demo and legacy importer keep their original behaviour. The new engine is in [particles/storage.py](../src/goldflow/particles/storage.py). It bypasses the legacy scalar trap score for **all** rates as well as landings. An empty set of pockets means rock trapping is disabled. No rock exposure can be inferred from that setting.

## What changes in the bed?

A parcel can stop on the surface, enter a pore, or lodge in an accessible slot. Changes in flow control the sediment above a site. The following are separate events.

1. **Landing** ends motion. A site is sampled once, after positive travel. An immobile parcel at its source cannot repeatedly draw favourable openings.
2. **Burial** is a transition to positive sediment cover. The same grain can be buried by contact with a pore or by returning cover on a falling limb.
3. **Exposure** means the cover has just reached zero. Re-exposure can leave a parcel motionless.
4. **Restart** requires sufficient stress at the exposed grain and a finite waiting time. A restart ends continuous residence even if the parcel settles again in the original reporting zone.
5. **Exit** is absorbing. There is no fresh supply after the configured release interval.

The six [common transport states](../src/goldflow/core/models.py) remain compatible with the steady engine. State 4 is either covered or in a slot. Check both `cover_m` and `rock`. A slot can have overlying sediment too. Daily counts classify such a parcel as rock once. The archive retains the cover and the slot flag independently.

## Surface entrainment and sediment exchange

Lengths are in metres, time in seconds and stress in pascals. Exposed grains follow the [settling, critical shear and motion laws](TRANSPORT.md). Computations use physical diameter and density. Representative parcel mass is solely an inventory weight. For water density 1,000 kg/m³, framework density 2,650 kg/m³ and gravitational acceleration 9.81 m/s²,

    Θ = τhost / [(2650 − 1000) g D]
    w = clip((Θ − 0.031) / 0.004, 0, 1)
    μ = w exp(1.52 min(Θ, 0.10) / 0.045) / 333    [m]

D is a surface median proxy of the host material. A site-specific survey can supply one value per reach. The shear for the host may be averaged along the channel over a centred window, using exact length overlap at its ends. The [field literature](BED_REFERENCES.md) relates the **area distribution of peak scour** to an event stress. The coefficient is 3.33 per centimetre, equivalent to 333 per metre. This implementation makes three extrapolations.

* A gradual onset between the low-transport and surface-exchange stresses from [Wilcock et al.](https://doi.org/10.1029/96WR01628) prevents scour at zero stress. This gate is a proposed closure.
* The mean scale stops growing at Θ = 0.10 to limit exponential extrapolation. That value gives about 0.088 m. Individual exponential draws can exceed the mean. A large capped fraction reduces discrimination between peaks. See the `scale_capped` flag and scenario summaries.
* The same local rank is followed up and down the hydrograph. Applying an event-maximum relationship as a reversible daily scour envelope assumes instantaneous response and refill, no hysteresis, no net bed elevation change and an available sediment supply. It is a storage model for dilute tracers. It does not solve a sediment continuity equation or predict net aggradation.

On landing, draw a dimensionless exponential rank R with mean 1. Let S(t) = R μ(t) denote downward local scour relative to the reference surface. A surface landing stores its datum B = S(t₀). A pore landing stores B = S(t₀) + L. A rock slot stores the depth of its rim. At all later checks before restart,

    cover(t) = max(0, B − S(t)).

The parcel datum stays fixed through a change of flow. The rank stays fixed until the parcel moves or an explicit reworking boundary redraws it. This avoids giving a stationary particle a new chance of scour every numerical step. In a repeated block the rank can be renewed without erasing B, particle IDs, cover history or escape counts. Ranks are independent between parcels, even if idealized centreline positions coincide. There is no measured spatial correlation of pocket depths.

At zero water depth or outside the connected tracking corridor we hold a stationary parcel's cover unchanged. Moving grains stranded by a receding wet edge stop at the surface without sampling a pore or slot in the dry bed. An explicit rank renewal still draws the potential for the next event. It can only change cover on reconnection. Slow water over submerged gravel can refill cover, even below the pickup threshold.

## Interstitial entry

For three equally sized touching spheres of diameter D, the open throat passes a grain only for d/D below 2/√3 − 1. Compute available area in an equilateral triangle of unit side by expanding each host radius to r = (1 + d/D)/2. The three 60-degree sectors overlap in three half-lenses. For passable grains,

    A = √3 / 4
    lens = 2 r² acos(1 / (2 r)) − √(4 r² − 1) / 2
    p = open_fraction × max(0, 1 − [π r²/2 − 1.5 lens]/A)
    L = layers × √(2/3) D

The limit for an infinitesimal grain is about 9.31% per independent stop on a fully open framework. The vertical spacing L uses ideal sphere packing. Converting geometry into contact probability assumes uniform landing positions. The choices of open fraction, connected layers and efficacy of contact are uncalibrated. Flakes, bridging, fine sediment, clogging, burial through bed migration and finite pore capacity require field data. A sensitivity switch prevents ingress when local framework Θ ≥ 0.035. Another disables gravel exchange entirely.

### Mixed gravel at a landing

A [host table](../studies/wingdam/survey_update/gravel/site5_card.csv) may supply surface fractions in addition to the representative diameter used by the scour relation. In the [example configuration](../studies/wingdam/survey_update/replay.yaml) the coarse fractions sum to one. Other scenarios include patches blocked by fines. Each row of weights must sum to one to within an absolute 10⁻⁹. A class with no size bounds rejects entry, and equal bounds represent a single size.

For each wet landing draw one independent uniform value from a separate reproducible stream. Partition [0,1) by the local class weights. If the selected interval has relative position u in [0,1), the local framework diameter is D = Dmin × (Dmax/Dmin)ᵘ. Use D for throat geometry, entry depth and the optional stability test. Check space above an underlying rim. Keep the reach-scale diameter for the hydraulic scour relation. Patches at different landings are independent and there is no repeated draw at a stationary grain. A continuous distribution within a field category is an assumption. It does not turn a visual percentage into a measured grading curve or a pore-size distribution.

[contacts.py](../studies/wingdam/survey_update/contacts.py) integrates p and pL over log diameter by quadrature, weighting first by class then by actual overlap length of each reach with the reporting zone. The conditional mean burial step is E[pL] / E[p] when E[p] > 0. A zero mean entry probability leaves this undefined. These diagnostics assume uniform sampling of channel length. Travel, repeated contacts and selection by flow determine which patches the particles actually encounter.

### Dated viscosity

With an optional water-property series, each forcing interval uses its own kinematic viscosity for settling and critical stress. The default remains 10⁻⁶ m²/s. [The temperature check](../studies/wingdam/survey_update/temperature/README.md) preserves the dates and origin of transferred values. Water density remains fixed in buoyancy and shear calculations. Hydrodynamic fields and cover history are reused across viscosity changes. No viscosity-dependent flow correction or ice term is introduced.

## Accessible bedrock

The optional `pockets` entries identify measured geometry or a clearly labelled experiment. Each describes one effective population of long slots per mapped reach. Store the open fraction of plan area, clear aperture b, free depth, mantle thickness M, stress transmission β between 0 and 1, and a nonempty evidence note. A pivot measurement is optional but requires both reference and pocket angles. Do not use a depth to deep paleobedrock as the height of a modern open fracture.

* Contact requires a physical landing and S ≥ M. The grain must fit below the lip and have d < b. For uniform transverse impact, clear centre width is b − d. The effective capture fraction is opening_fraction × (1 − d/b). An impact on an exposed opening cannot also enter gravel. On its covered footprint the pore step must fit above the rim.
* While M > S, sediment above the slot prevents escape. Once exposed, use τlocal = β τ. β is an effective shear transmission, not a velocity multiplier. With no angle observations, retain the exposed critical stress. A retaining lip can raise the rolling threshold. Measure the centre-to-pivot angles from the downward vertical, with 0° < φreference ≤ φslot < 90°. The moment balance is Fdrag cot(φ) + Flift = submerged weight. Assume the same effective drag law and a common lift-to-drag ratio L. The multiplier is K = (cot φreference + L) / (cot φslot + L). The default `lift_drag_ratio: 0` recovers K = tan(φslot)/tan(φreference). A nonzero ratio requires both angle observations. See [Buechel et al.](https://doi.org/10.1002/esp.5463), [Hodge and Buechel](https://doi.org/10.1002/esp.5462) and the [gravel laboratory comparison](../studies/wingdam/bed_evidence/ROCK_ANALOGUE.md). This represents onset of rolling. Subsequent rotation, explicit turbulent lift, impacts and rock erosion are unresolved. No slot breaks by itself.
* The restart hazard is 0.06 clip(β τ/(K τc) − 1, 0, 10) per second. This inherits the empirical exposure rate. β = 0 provides a permanent-control case. One cannot infer β or pivot resistance from a coarse DEM. With no measured slots, the study exports the **required reduction** 100 × max(0, 1 − τc/τpeak) for an already fitted, uncovered grain with K = 1. The conditional survival sweep integrates exp(−Σ rateᵢ Δtᵢ) after the reference snapshot. It gives no estimate of slot occurrence or capture.

### Using a survey in two dimensions

Use `goldflow cycles --config cycles.yaml --cells cells.npz --slots survey.geojson` with an upstream source and `pockets: []`. The file must be a nonempty GeoJSON FeatureCollection of valid Polygon or MultiPolygon features with disjoint interiors. Use longitude, latitude in WGS84 for untagged files. A named CRS is also accepted. The Python reader `SlotSurvey.read(path, target_crs, source_crs=None)` checks conflicting CRS declarations. Positions are transformed to the projected metre system of the terrain and mesh. At least one patch must intersect the domain.

Use these property names exactly. Dimensions describe the local opening at contact, even if only a fraction of the mapped patch is open.

| Property | Required survey quantity |
|---|---|
| `opening_fraction` | Fraction of patch area occupied by slot mouths, greater than 0 up to 1 |
| `aperture_m`, `depth_m` | Positive opening width and free depth in metres |
| `mantle_m` | Nonnegative thickness above the rim in metres at the reference surface |
| `shear_fraction` | Fraction of local shear transmitted to the grain, 0–1 |
| `evidence` | Nonempty description with source, date, method and any assumptions |
| `pivot_deg`, `reference_pivot_deg` | Optional pair of angles as defined above |
| `lift_drag_ratio` | Optional nonnegative ratio, default 0. A nonzero value requires both angles. |

The implementation queries the exact E,N landing position. Crossing a patch during flight cannot capture a grain. A point on one polygon's edge is included. A landing shared by two polygons fails as ambiguous. A position outside all patches uses only the gravel model. Each polygon describes effective subgrid openings. Applying a further patch-wide opening fraction to a survey of individual open mouths would double-count the area reduction. No observations established an accessible slot population for Lightning Creek, so the site runs omit this input. The synthetic flume tests exercise the survey branch separately.

## Rate and time discretization

For stop and restart hazards see [transport](TRANSPORT.md). `contact_factor` multiplies only the uncalibrated stop rate. The engine advances to the earliest of an event, a reach crossing, an outlet or a forcing boundary, consuming residual time at the new state. Release times can fall inside an interval. A one-day forcing interval is not one day of unchecked displacement. Water remains quasi-steady inside it. Through-flow can also be used to average nonlinear cell responses as a sensitivity test. See [the 2D coupling](../studies/wingdam/hydro2d/README.md).

## Interface and audit

`simulate_storage(network, fields, durations_s, particles, bed, seed)` accepts aligned fields and positive durations. Optional arguments provide per-reach scour stress, explicit rank renewals, and per-grain rate tables for alternate solvers. `StorageResult` stores interval-end arrays indexed by time and permanent parcel ID. `persisted(i, j)` requires positive previous travel, rest at both instants, the same reach and unchanged cumulative restarts. Daily mass partitions cover unreleased, never moved, moving, exposed surface, buried alluvium, lodged rock and exited.

The test suite checks dimensions, aperture limits, pivot torque, mantle opening and refill, constant subcritical fields, mobility after high shear, renewed site ranks, missing input, IDs, mass and event ledgers. These are software and limiting-case checks. Surveyed roughness, repeated bed scans, sieve measurements, pore tests, scour chains and independent gold or tracer recovery would be required to validate the closures.
