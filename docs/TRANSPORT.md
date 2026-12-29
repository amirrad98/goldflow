# Water and grain transport

The model follows individual parcels downstream through straight, connected reaches. All laws below use SI units. Water density ρ = 1000 kg/m³, kinematic viscosity ν = 10⁻⁶ m²/s, and g = 9.81 m/s² represent fresh water near room temperature. Temperature, dissolved matter, grain interactions and bed evolution are omitted.

## Normal flow

Each rectangular reach has width b, positive energy slope S (approximated by the channel gradient), and [Manning coefficient](https://pubs.usgs.gov/of/1992/0290/report.pdf) n in s/m^(1/3). Its discharge Q is the configured outlet discharge times the network fraction. Fractions must sum across confluences and outlet fractions must total one. The model has no lateral inflow between sources and the outlet. For depth h, area A = bh and hydraulic radius R = A/(b + 2h). Solve

    Q = A R^(2/3) sqrt(S) / n
    U = Q/A
    τ = ρ g R S

The monotone depth equation uses SciPy's bracketed Brent solver. A dry reach returns zero depth, speed, radius and shear. The flow direction follows the unit vector from start to end. The [mean boundary stress](https://www.sleigh-munoz.co.uk/Fluids/CIVE3415/OCH_05_2024/S2.html) τ in pascals approximates bed shear. This neglects stress partitioning between walls, roughness forms and grains. Each scenario is a separate steady run with no backwater, floodplain storage, momentum balance at junctions or spill. Flood results can be particularly unrealistic when the rectangular channel would overflow.

## Grain mechanics

For grain diameter d in metres and density ρₛ, submerged specific gravity Δ = ρₛ/ρ − 1 includes buoyancy. A grain of volume V has weight ρₛgV and buoyancy ρgV. The equivalent spherical volume is πd³/6. Set `representative_mass_kg: null` to use one grain per parcel. An assigned parcel mass changes statistical weight independently of grain dynamics.

* [Ferguson & Church (2004)](https://doi.org/10.1306/051204740933) give the fall-speed relation. GoldFlow uses C₁ = 18 and C₂ = 1, with an added, uncalibrated shape multiplier f in (0,1]. The resulting speed is w = f Δgd² / (18ν + √(0.75Δgd³)). An input `settling_m_s` overrides it for every class. The multiplier is a sensitivity parameter, not a measured geometric shape index.
* The [Soulsby–Whitehouse (1997) Shields fit](https://www.hec.usace.army.mil/confluence/rasdocs/d2sd/ras2dsedtr/latest/model-description/critical-thresholds-for-transport-and-erosion) uses D* = d(Δg/ν²)^(1/3), θc = 0.3/(1+1.2D*) + 0.055[1−exp(−0.02D*)], and critical stress τc = θc(ρₛ−ρ)gd. Define r = τ/τc and transport stage T = max(0,r−1). Motion requires r > 1, positive depth and positive water velocity.
* For shear velocity u* = √(τ/ρ), the [Rouse number](https://www.hec.usace.army.mil/confluence/rasdocs/rassed1d/1d-sediment-transport-technical-reference-manual/bed-change/rouse-diffusion-method) P = w/(0.4u*) describes the balance of settling and turbulent mixing. A numerical floor of 10⁻¹² m/s prevents division by zero. The heuristic split at P = 2.5 classifies lower or equal P as suspension. Its downstream speed U/(1 + 0.1P) is a model assumption, with reduced advection when settling is faster. There is no vertical trajectory solver.
* Above that split, the [van Rijn (1984) saltation relation](https://doi.org/10.1061/%28ASCE%290733-9429%281984%29110%3A10%281431%29) gives a speed of 1.5√(Δgd) T^0.6. We impose an illustrative cap of 0.75U to limit extrapolation at high stage. We use each class diameter and total shear as proxies for median size and grain shear. These sediment laws are extrapolated to dense grains beyond their calibration. They omit flake orientation, hiding, armouring and cohesion.

## Exchange with the bed

The following closures are **uncalibrated demonstration assumptions**. In each reach with trap score p in [0,1], put E = 1 + 4p. Event rates in s⁻¹ are

| Transition | Rate when mobile conditions hold |
| --- | --- |
| Moving → settled | 0.012 E min(P/2.5, 1)/√(1+T) |
| Deposited → moving | 0.06 min(T, 10)/E |
| Trapped → moving | 0.002 min(max(r−4, 0), 10)/E |

Subcritical or dry conditions stop grains immediately and prevent restart. Each stop counts once as a deposition, with independent probability p of becoming trapped. Trapped particles are harder to re-entrain. No burial depth is inferred. Rates require calibration against travel times, settling tests, measured shear and tracer recovery by grain size and bed type. Disabling remobilization makes both resting states absorbing. Disabling deposition turns off stops entirely for transport diagnostics. Subcritical parcels then wait at zero speed in the bedload category, so its mass may include stationary parcels.

Each parcel draws a uniform release time in the configured window and chooses uniformly among source entries (default all headwater reaches). Size classes are balanced by count, with any remainder allocated in input order, then shuffled. At time zero all states are recorded immediately before release. A window longer than the run can leave unreleased mass. Each time step uses a constant hydraulic field, with optional callable `field(t_seconds)` evaluated at step starts. For example, use `lambda t: dry if t < 60 else wet` to test a flow pulse with two precomputed fields.

Each event has probability 1−exp(−λΔt) over duration Δt. The engine draws an exponential waiting time and advances to the earliest event, reach end or step end. It spends residual time in the next reach or state. A downstream endpoint marked −1 absorbs the parcel, preserving its mass and endpoint coordinates. Tracked motion time excludes waiting and unused time after exit. Seeded NumPy sampling is reproducible for a fixed input, software environment and timestep. Varying timestep changes random draws. Output frame count only affects sampling.

## Solver extensions

A replacement solver can supply reach fields after projection onto downstream tangents, section integration and unit conversion. Reject reversing flow or represent it in a future multidimensional engine. Validate water balance and distinguish bed traction from total stress before coupling. No external solvers are bundled.

| Candidate | Future interface |
| --- | --- |
| [Landlab OverlandFlow](https://landlab.readthedocs.io/en/latest/user_guide/overland_flow_user_guide.html) | Sample grid depths and integrate link discharges across sections. Estimate bed shear separately. |
| [TELEMAC-2D](https://opentelemac.org/en/product/telemac2d) | Intersect triangular mesh results with sections and integrate velocity times depth. |
| [HEC-RAS](https://www.hec.usace.army.mil/confluence/rasdocs/r2dum/6.6/viewing-2d-or-1d-2d-output-using-hec-ras-mapper/2d-output-file-hdf5-binary-file) | Read HDF5 cell depths, velocities and face shear where enabled. Check output units and time stamps. |
| [OpenFOAM](https://www.openfoam.com/documentation/tutorial-guide/4-multiphase-flow/4.1-breaking-of-a-dam) | Integrate water volume fraction and water flux. Resolve wall shear conventions on the bed. |
