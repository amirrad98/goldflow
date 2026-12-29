# Do stops at cell boundaries inflate persistence?

**Temporary stops change the percentage, especially in Zone 08.** In the combined 1939 replay with constant stress per triangle, 230 day-2 occupants in Zone 08 and 60 in Zone 18 had no modelled cover. Of these, 219 and 60 respectively lay within 0.000001 m of a shared triangle edge. All 290 restarted on day 3. They increase the starting count and contribute zero day-105 holds.

The table pools 16 releases of 5,000 parcels per method. A day-2 occupant must have travelled and then come to rest. A hold requires no subsequent restart through day 105, even if the grain later returns to its original position. The last column restricts the starting population to grains already under cover on day 2. This is a sensitivity check. The main result includes all eligible occupants.

| Zone | Routing | Held / all day-2 occupants | Held / covered day-2 occupants |
|---|---|---:|---:|
| 08 | Reach | 974 / 1,317 (74.0%) | 974 / 1,317 (74.0%) |
| 08 | Constant per triangle | 754 / 1,250 (60.3%) | 754 / 1,020 (73.9%) |
| 08 | Linear within triangles | 808 / 1,121 (72.1%) | 808 / 1,121 (72.1%) |
| 18 | Reach | 794 / 952 (83.4%) | 794 / 952 (83.4%) |
| 18 | Constant per triangle | 569 / 731 (77.8%) | 569 / 671 (84.8%) |
| 18 | Linear within triangles | 692 / 833 (83.1%) | 692 / 833 (83.1%) |

**More parcels persisted in Zone 08. A greater fraction persisted in Zone 18.** All holds in these two zones had positive cover at the final snapshot. Across the three first-seed archives, all 267 holds had one modelled pore entry by day 2 and positive cover at every later daily snapshot. No 3 mm grains persisted here. These are conditional results of the assumed release and gravel storage law. They supply no field measurement of burial or fracture trapping.

## Water and boundary checks

At 49.3 m³/s, every held position in both mesh treatments lay in a connected cell with nonzero solver velocity, positive outgoing face flux and shear above the threshold for an exposed grain. The check includes both plausible cells at an edge. It tests whether motion would be possible without cover. It cannot validate the cover depth.

Only at 7.99 m³/s, repeated after the snapshot on days 36 and 71, did any held positions fall outside the connected wet corridor. In Zone 08 this affected 1–8 of 754 holds with constant cell stress and 4 of 808 with linear stress. The range allows for ambiguous cell membership on edges. Zone 18 had none. All holds were at least 288 m upstream of the outlet along the centreline. Exited grains never reappeared in the reference paths. This check cannot exclude indirect effects of downstream water level.

## Reproduce

Run from the project root with the saved meshes and resident archives. The [script](face_check.py) checks parcel IDs, reprojects positions onto the channel, reconstructs counts from first restart days and checks daily paths for the first seed. It recalculates face fluxes at the crest from saved water fields. It leaves the simulation unchanged.

```bash
python studies/wingdam/survey_update/face_check.py --all
```

Omit `--all` for the combined 1939 run only. Use `--output` for a separate file. The [diagnostic table](../../../outputs/wingdam_surveys/observations/face_check.csv) has one row per scene, method and zone. Mesh columns are blank for reaches. Inactivity bounds count held positions where all or any candidate cells lose connectivity at least once. Peak warnings count positions where any candidate fails the velocity and flux check or falls at or below the mobility threshold. The edge tolerance is numerical, independent of field positioning accuracy.
