# Scientific methods

## Additional measurements and tests in 0.3

The [survey update](studies/wingdam/survey_update/README.md) brings together shallow gravel observations, mapped water edges, historical cross-sections, laser returns, seismic depths and rock measurements. Each has a different spatial support. A visually estimated percentage limits which size classes are plausible at a site. A distant structural measurement cannot determine the chance of entering a fracture on the bed.

* The [terrain comparison](studies/wingdam/survey_update/terrain/README.md) computes z for each triangle as Σᵢ Aᵢ zᵢ / Σᵢ Aᵢ, using its horizontal overlap Aᵢ with each elevation pixel. The alternative bed shape tests missing relief without claiming to recover present water depths.
* The [mixed-contact rule](docs/BED_STORAGE.md#mixed-gravel-at-a-landing) samples grain-scale access and cover separately from reach-scale disturbance. [Water-property controls](studies/wingdam/survey_update/temperature/README.md) test viscosity using measured temperatures from other dates.
* The [stress-area diagnostic](studies/wingdam/survey_update/AREA.md) clips each connected triangle against all dated threshold inequalities. This is a geometric opportunity for shelter, with no particle supply term. The persistence statistics require actual simulated arrivals.
* For paired spatial distributions of survivors in one zone, each map is normalised by its own count. Overlap equals Σᵢ min(pᵢ, qᵢ), equivalently 1 − ½Σᵢ |pᵢ − qᵢ|. An empty map leaves overlap undefined. [Multiple resolutions and shifts](studies/wingdam/survey_update/overlap.py) expose the influence of the grid. The 1D Wasserstein distance is the integral of the absolute difference of empirical cumulative distributions along the route, in metres. It compares distributions, with no presumption of matching individual particles.
* For six distinct bed tests we sum the smallest of six normalized shares in each square. This common share is at most the smallest pairwise overlap. A separate [five-history experiment](studies/wingdam/survey_update/SEQUENCE.md) intersects surviving IDs after identical starts. It checks counts against conditional survival under the exponential scour law.
* [Historical high-water spans](studies/wingdam/survey_update/banks/README.md) have no corresponding flow or stage. The [cross-section test](studies/wingdam/survey_update/section_view.py) measures the length of the intersection of connected wet intervals with a historical span divided by the length of their union. The [position check](studies/wingdam/survey_update/bank_residence.py) interpolates mapped width and midpoint offset with distance along the route, holding endpoints constant. It shifts each particle cloud through eight directions at each of two radii. Neither diagnostic calibrates discharge or depth.
* Each percentage retained pools counts across the 16 releases. Bootstrap comparisons draw whole paired release seeds with replacement. The intervals describe Monte Carlo variation at fixed inputs. The selected zones, past flows, assumed gravel access and hypothetical sources preclude inference of actual concentrations.

## Repeated high flows and bed storage

The new `cycles` mode has separate [bed exchange equations](docs/BED_STORAGE.md), [evidence and references](docs/BED_REFERENCES.md), [two-dimensional flow and path reconstruction](studies/wingdam/hydro2d/README.md), and [model comparisons](studies/wingdam/CYCLES.md). A sampled opening can accept a grain only at a landing. A fixed subsurface datum and flow-dependent scour determine cover. Exposure and motion are separate events. A fitted slot can reduce effective shear and increase pivot resistance. No inferred deep contact automatically creates an active-bed trap.

Persistence requires the **same previously moving parcel** to remain at rest, with no intervening pickup. An arrival in the same zone cannot replace a lost ID in this statistic. Reach inventories, daily mass partitions and continuous residence answer different questions. The legacy steady trap scores and equations below apply to `run` and `demo`.

## What is being estimated?

For a prescribed release of grains and a specified flow, GoldFlow estimates downstream travel and the final distribution of resting parcels. The domain is a directed network of stationary reaches. The simulated gold is dilute, with no feedback on the flow or bed. Absolute source mass is an input. No source mass can be inferred from this demonstration.

[Eberle, Bastian, Ebel and Schwarz (2017), Journal of Applied Geophysics 136, 61–79](https://doi.org/10.1016/j.jappgeo.2016.10.023) investigated buried channels using complementary physical and geological evidence. This motivates registering terrain, borehole contacts, lithologies and geophysical products in one frame while preserving their origins. Airborne conductivity, magnetics, resistivity and seismic velocity constrain different properties. Any interpretation needs independent geological control. GoldFlow does not infer gold sources or buried-channel geometry from these signals. Transport is a separate modelling experiment.

## Equations and provenance

| Stage | Method and assumptions |
|---|---|
| Surface | [Terrain methods and data sources](docs/SPATIAL.md) describe the synthetic design, CRS handling, terrain derivatives, [D8 routing](https://doi.org/10.1016/S0734-189X%2884%2980011-0) and surveyed network import. |
| Subsurface | [Logs and geophysical products](docs/SUBSURFACE.md) define downhole geometry, lithology, inverse-distance weighting and interpretation limits. Only confirmed bedrock contacts contribute to the interpolant. |
| Flow | [Hydraulic equations](docs/TRANSPORT.md#normal-flow) give the rectangular Manning model, hydraulic radius, conveyance, shear and dry boundary. |
| Grain mechanics | [Transport equations](docs/TRANSPORT.md#grain-mechanics) include buoyancy, [Ferguson–Church settling](https://doi.org/10.1306/051204740933), [Soulsby–Whitehouse critical stress](https://www.hec.usace.army.mil/confluence/rasdocs/d2sd/ras2dsedtr/latest/model-description/critical-thresholds-for-transport-and-erosion), a Rouse criterion and a capped saltation velocity. |
| Exchange | [Bed exchange](docs/TRANSPORT.md#exchange-with-the-bed) lists every event rate and coefficient. These closures are illustrative hypotheses. Particle trapping and unburial need field calibration. |

The prescribed gradients, roughness, widths and trap probabilities vary independently of borehole interpretation. Configured discharge is partitioned between headwaters. Release probabilities are uniform across source list entries, so the demo's two sources contribute approximately equal numbers even though their discharges differ. Initial release sites may dominate accumulation when large grains never mobilize. Inspect the source and travel columns before interpreting any hotspot.

## Diagnostics

For final state s, sum the masses of all parcels in s. The source budget is

    M₀ = M_unreleased + M_suspended + M_bedload + M_deposited + M_trapped + M_exited

Each reach j has resting mass Aⱼ equal to the sum of its deposited and trapped masses. The relative map is Aⱼ / ΣAⱼ, or zero everywhere if all reaches are empty. Because reaches have unequal lengths, compare Aⱼ / Lⱼ in kg/m when comparing line density. No areal thickness or sediment mass is implied. Domain retention is 1 − M_exited / M₀. The summary also reports released mass to identify runs with incomplete release.

A deposition event counts a transition from motion or newly released material to either resting state. Remobilization counts the return to motion. Divide total counts by simulated duration to obtain whole-domain events per second. These are count rates, sensitive to the number of computational parcels. A single parcel may stop many times. The final mass appears once, regardless of its event history.

Travel distance integrates forward speed over moving time, including partial reaches up to the outlet. The means and empirical 10th, 50th and 90th percentiles give each parcel equal weight and include zero paths. Size sorting groups these statistics by diameter. Equal comparison seeds reproduce initial choices across flow scenarios. Subsequent random draws diverge as event histories change.

## Ensemble experiment

For each scenario, draw two independent uniform multipliers on [1 − a, 1 + a] for discharge and Manning n. The spread a and sample count are configurable. Draw a fresh integer seed for each realization using the project seed. Source picks, releases and transitions therefore vary along with the two parameters. The CLI retains draw inputs and empirical 5th, 50th and 95th percentiles of mean travel, resting mass and exited mass. Quantiles use linear interpolation between order statistics.

The supplied 12-draw synthetic run uses a = 0.2 around Q = 3 m³/s. The empirical 5th, median and 95th percentiles of mean path length were 150.8, 175.7 and 186.2 m. These are descriptive sensitivity results. No posterior, confidence coverage or field error is established. Use replicate seeds per fixed parameter set and independent data before assigning uncertainty to a study area.

See the [verification record](VALIDATION.md) for analytical checks, mass closure, timestep sensitivity and field validation priorities.
