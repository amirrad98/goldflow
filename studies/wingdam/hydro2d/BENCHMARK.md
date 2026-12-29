# Two-dimensional flow verification

The benchmark solves a separate idealized flume with ANUGA 4.2.0 on one CPU thread. It measures whether the solver maintains and recovers known flow, conserves water, and responds to mesh and timestep changes. No study-area data enters the test.

From the repository root, using the environment with ANUGA installed, run

```bash
OMP_NUM_THREADS=1 python studies/wingdam/hydro2d/benchmark.py
OMP_NUM_THREADS=1 pytest -q tests/scientific/test_anuga.py
```

The script prints CSV to standard output. The four tests passed. They skip if ANUGA 4.2 or newer is absent. The solver uses `set_store(False)` throughout. An optional MPI import warning is harmless in this serial experiment.

## Reference solution

On a 64 m × 12 m plane the bed elevation is −0.003 x metres. Reflective sidewalls impose no lateral discharge or sidewall drag. The appropriate wide-channel reference uses depth h in Manning's law. There is no additional wetted-perimeter correction for sidewall friction. With h = 0.8 m, slope S = 0.003, and Manning n = 0.035 s/m^(1/3),

    u = h^(2/3) √S / n = 1.348609 m/s
    Q = 12 h u = 12.946642 m³/s
    Fr = u / √(g h) = 0.482
    τ = ρ g h S = 23.52 Pa

The installed solver reports g = 9.8 m/s². The reference stress assumes water density 1,000 kg/m³. The equilibrium speed is independent of g. The reference boundaries use the exact inlet stage and unit discharge and a fixed normal stage with transmitted momentum at the outlet. Stage refers to elevation of the water surface. Its outlet value is 0.608 m.

## Measured results

The mesh splits each square of side Δ into four equal triangles. Errors below are the maximum absolute centroid errors over the middle 32 m at 60 s. The relative discharge error compares the width times mean streamwise unit discharge in this strip with Q. The initial condition is uniform flow.

| Method | Δ (m) | Triangles | Steps | Maximum Δt (s) | Depth error (m) | Speed error (m/s) | Q error (%) |
|---|---:|---:|---:|---:|---:|---:|---:|
| DE0 | 4 | 192 | 417 | 0.14463 | 2.87e−4 | 2.68e−3 | 0.0828 |
| DE0 | 2 | 768 | 831 | 0.07231 | 1.43e−4 | 1.35e−3 | 0.0417 |
| DE0 | 1 | 3,072 | 1,662 | 0.03616 | 7.16e−5 | 6.79e−4 | 0.0209 |
| DE1 | 2 | 768 | 747 | 0.08035 | 2.89e−15 | 1.60e−14 | 7.99e−13 |

DE0 at CFL 0.9 approximately halves the errors per doubling of resolution. DE1 preserves this particular linear equilibrium to floating-point precision. This does not establish an order of convergence over variable terrain.

Starting from the same water surface with zero initial momentum, DE1 at Δ = 2 m approached the uniform velocity to within 2.27e−5 m/s after 180 s. Reducing the CFL number from 1 to 0.5 doubled the step count from 2,258 to 4,516 and yielded a maximum error of 2.25e−5 m/s. The output interval is separate from the adaptive solver timestep.

At each of three output times per run and the initial time, the volume check compares storage change with the signed, integrated boundary flux plus the fractional-step source volume. Across all eight cases the largest sampled absolute mismatch was below 4e−12 m³, versus initial storage 614.4 m³. This check alone cannot establish correct throughflow.

## Boundary sensitivity

* **Inlet.** Replacing the exact upstream boundary with an `Inlet_operator` across the full width of the first 4 m, injecting Q with velocity (u, 0) against a closed upstream wall, gave 776.799 m³ supplied and 777.086 m³ discharged by 60 s with DE1 at Δ = 2 m. The depth error peaked at 0.0106 m over the domain and 0.0000541 m in the central strip. Keep release locations and diagnostic sections outside the forced region. Vary the length of the entrance reach to check its influence.
* **Outlet.** Replacing just the matched downstream stage by a fully transmissive boundary in the reference DE1 case increased storage by 64.14 m³ and gave 0.297 m/s maximum interior speed error after 60 s. The water budget still closed. Subcritical disturbances can propagate upstream. Prefer a measured stage or rating curve, and bracket an estimated normal stage if observations are unavailable. Check that extending the downstream reach or varying tailwater leaves the interpretation stable. A normal-stage outlet may be inappropriate for supercritical reaches.

The flume remains wet and subcritical. Wetting, drying, bends, transitions, inferred bathymetry, skin-friction partition, lateral particle trajectories and flood timing require independent checks.
