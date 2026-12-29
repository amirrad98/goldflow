# Bed area below the movement threshold

Run `python survey_update/interpolated_area.py` from `studies/wingdam` after the three 1939 water archives are available. The result is [linear_area.csv](../../../outputs/wingdam_surveys/observations/linear_area.csv). Each row represents one elevation treatment, one of 20 reporting zones and one gold diameter.

## What the percentages measure

The denominator is the **horizontal area of triangles connected between the model cuts at every sampled discharge**. As in [local_fields.py](local_fields.py), each whole triangle belongs to the zone of its centre. Boundary strips, dry banks and intermittently disconnected cells are excluded. The percentages refer to area, with no weighting for grain visits or source position.

* `no_shelter_pct` gives the percentage that remains at or below the exposed grain's critical shear stress throughout the modeled 1939 record.
* `attenuation_50_pct`, `attenuation_90_pct` and `attenuation_95_pct` ask what share would meet that condition if the applied stress everywhere fell by 50%, 90% or 95%, respectively. These are hypothetical sensitivity checks. The model has no field measurement of attenuation at a gold grain.
* `critical_pa` uses the same Soulsby–Whitehouse calculation, particle density and constant water viscosity as these three particle runs. The script rejects a time-varying viscosity file.

## Calculation

For each of the 29 distinct daily discharges in the 35-day record, project the connected wet cells' stress to shared vertices, weighted by triangle area. Use the particle engine's full connected corridor for this step, then restrict the denominator to triangles present in every corridor. Within each triangle, the resulting stress varies linearly with position. For attenuation fraction `a` and critical stress `τc`, retain the part satisfying

    (1 − a) × τ(x,y,q) ≤ τc    for every sampled q.

Intersect the triangle with each of these half-planes. Multiply its plan area by the remaining polygon's area fraction and sum within the zone. Different days can control different parts of the same triangle. Taking a maximum at each vertex before interpolating would miss this effect. Replaying an identical set of daily flows three times leaves this geometric intersection unchanged.

The [tests](../../../tests/scientific/test_interpolated_area.py) check analytic cases and independently reconstruct the feasible polygon from all intersections of pairs of boundary lines for 1,625 random triangles. Agreement within an absolute area fraction of `1e-12` verifies the numerical method only.

## Interpretation

On the updated area-mean terrain, 2.45% of Zone 08 and 2.49% of Zone 18 meet the exposed 3 mm condition. The previous point-sampled terrain gives 3.15% and 2.99%, reversing the small ordering. The same updated grid gives zero area in both zones for exposed 1 mm grains. The direction of the 3 mm difference is sensitive to terrain processing.

The area calculation omits burial, remobilization probability, local crack geometry and particle access. It cannot estimate retained mass or gold grade. A sheltered location can remain unvisited, and a buried grain may persist where an exposed grain would move. The calculation resolves the model's interpolated stress field only. It adds no surveyed bed elevations or physical detail within a triangle.
