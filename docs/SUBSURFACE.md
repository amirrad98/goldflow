# Boreholes, formation maps and geophysics

[Eberle et al. (2017)](https://doi.org/10.1016/j.jappgeo.2016.10.023) combined geophysical contrasts with geological evidence to investigate buried channels. GoldFlow keeps logged intervals, mapped units, interpolated contacts and geophysical measurements separate. The section lets you compare these observations in a shared coordinate frame. An anomaly does not establish the presence of gold. None of these layers sets particle sources, grades, roughness or trap probabilities.

## Real inputs

Add these optional entries under the existing `data` key in a real run. Replace paths and licence descriptions. Use one vertical datum, elevations in metres and XY order. For CSV files, omit `crs` only if coordinates already use the projected terrain CRS. Set `crs` to the input CRS to transform X and Y with PyProj. There is no vertical conversion. Subset large files to the study area in advance.

```yaml
data:
  boreholes: {enabled: true, local_file: logs.csv, licence: unspecified}
  geology: {enabled: true, local_file: formations.geojson, licence: unspecified}
  geophysics:
    enabled: true
    local_file: line.csv
    kind: resistivity
    units: ohm m
    licence: unspecified
```

Each layer defaults to disabled. An enabled layer with no file emits a warning in real mode. A specified missing or malformed file fails the run. To interpolate without a formation map, enable geology and boreholes and omit the map. A missing-map warning is expected.

### Logs

Use one row per interval and repeat the collar data. The following rows are fictional, in a local metric frame.

```csv
id,x,y,elevation_m,depth_m,dip_deg,azimuth_deg,top_m,bottom_m,lithology,assay_g_t
A,10,20,101,8,-90,0,0,5,gravel,0.02
A,10,20,101,8,-90,0,5,8,bedrock,
B,15,20,103,4,-80,90,0,4,sand,
```

Depths measure distance down the hole. Gaps are permitted. Intervals must stay inside total depth and cannot overlap. Use `bedrock` for a logged intersection. Other codes are preserved in lower case. Blank optional assay values stay missing. Assays in g/t are archival only. Dip defaults to −90° (vertical), azimuth to 0° (grid north). Use a straight downward hole and grid bearings clockwise from north. For depth d, dip δ and azimuth α, the offsets east, north and up are

```text
d (cos δ sin α, cos δ cos α, sin δ)
```

Only the first logged bedrock top supplies a contact. An unfinished hole, including B above, contributes no point to the surface. Such holes remain visible for interpreting possible lower bounds on depth. They do not constrain interpolation.

### Reconstruction and section

GoldFlow weights contact elevations by inverse squared horizontal distance from each grid centre. Divide the sum of weighted elevations by the sum of weights. Coincident samples take their arithmetic mean at the exact location. The surface is capped at DEM elevation and masked in DEM gaps. No contacts yield no surface. One contact yields a constant estimate before clipping. Extrapolation outside the sampled area, sparse control, datum mismatches and unrecognized units can all produce spurious relief. Uncertainty remains unknown (`None`). The `Reconstruction` and `PaleochannelDetector` protocols reserve explicit interfaces for future estimators.

Supply formation boundaries as a GeoJSON FeatureCollection (default WGS84), a GoldFlow `formations.json` export or the first layer of a GeoPackage (requires the `gis` extra). Attributes and projected geometries stay separate from logged layers. The Plotly section traces the first source to the outlet. It projects interval endpoints and survey observations to the nearest position along the line. Check offsets on hover. Distant points, tight meanders and inclined holes can give misleading apparent alignment. No inferred contacts connect sediment layers across holes.

### Geophysical products

The CSV schema requires numeric `x,y,value`. Optional `profile,distance_m,elevation_m` and additional channels are preserved. A raster contributes its first band at valid cell centres with raster scale and offset applied. Use small GeoTIFFs with a declared CRS. Provide the physical quantity and units explicitly. Example pairs include magnetic flux density in T, susceptibility in SI volume units, EM conductivity in S/m, resistivity in ohm m, seismic velocity in m/s, radar two-way travel time in s and gravity anomaly in m/s². Convert non-SI data before import. GoldFlow displays user values without unit conversion or inversion. The workflow handles one scalar product per run.

The deterministic synthetic fixture includes eight logs (two short), an illustrative alluvial belt within 12 m of the centreline and a 101-point resistivity profile. At normalized station t the illustrative profile in ohm m is `150 + 30 sin(10t) − 65 exp(−((t−0.46)/0.12)²)`. It does not simulate instrument response.

## Future solver adapters

The `Inversion` protocol accepts multiple surveys, terrain and geology for joint interpretation. No inversion library is required by the demo.

- [SimPEG Data](https://docs.simpeg.xyz/latest/content/api/generated/simpeg.data.Data.html) couples an observation vector to method-specific survey geometry and uncertainties. An adapter needs source/receiver definitions, ordered observations and an error model.
- [pyGIMLi ERT](https://www.pygimli.org/pygimliapi/_generated/pygimli.physics.ert/) uses electrode geometry and measurement configurations. Retain the original current and potential electrode indices, apparent resistivity and errors. The [ERT importer](https://www.pygimli.org/_modules/pygimli/physics/ert/importData/) includes an optional pyBERT fallback. A plotted profile alone is insufficient for BERT inversion.
- For supported Geosoft v2 GRD files, [Harmonica](https://www.fatiando.org/harmonica/latest/api/generated/harmonica.load_oasis_montaj_grid.html) offers a separate conversion path via xarray. Verify ordering, CRS, nodata and scale before exporting a CSV or GeoTIFF. GoldFlow has no native Geosoft database reader.
