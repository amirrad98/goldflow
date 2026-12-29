# Spatial inputs and methods

## Dataset catalogue

| Provider or input | Data, scope and terms |
| --- | --- |
| `local` | Band 1 of a georeferenced raster such as GeoTIFF, including LiDAR DEMs. Specify the source licence under `data.elevation.licence`. Vertical units must be metres. Align vertical datums before import. |
| `local` with `.[gis]` | Small projected LAS/LAZ files with metre units and embedded CRS. Only ground-class points (2) enter SciPy linear triangulation, with no extrapolation beyond the convex hull. Resolution defaults to 2 m. Pre-tile clouds larger than two million points. Inspect interpolated gaps and water surfaces. |
| `copernicus` | [GLO-30 Public on AWS](https://copernicus-dem-30m.s3.amazonaws.com/readme.html), nominal 30 m DSM. Read the [licence](https://registry.opendata.aws/copernicus-dem/) and retain attribution. Vegetation and buildings can affect elevations. Coverage is incomplete. Use for landscape context, not creek cross sections. |
| `auto` | Uses the supplied file if set. Otherwise requests Copernicus over the AOI. Missing files, missing tiles or invalid projections propagate errors. |
| Synthetic mode | Generated 501 × 301 local Cartesian grid at 1 m. A 647.5 m meandering main channel and a tributary meet at (230, 122) m. Prescribed discharges split 75/25 upstream. No geographic CRS applies. |

## First location

Save this YAML next to a conditioned bare-earth DEM and run `goldflow run --config local.yaml`. Use a small catchment. Confirm the inferred centreline before interpreting the result. Choose scenario discharges from measurements when possible.

```yaml
project: {mode: real, name: local_test, random_seed: 42}
data:
  elevation:
    provider: local
    local_file: terrain.tif
    licence: unspecified
study_area:
  target_crs: auto
hydrology:
  scenarios: [normal]
  discharge_m3_s: {normal: 3.0}
```

With no AOI the whole raster is used. To crop, supply one of these options under `study_area`.

- `bounding_box` takes [west, south, east, north] in WGS84 decimal degrees.
- `polygon_file` takes a WGS84 GeoJSON Polygon or MultiPolygon, optionally in a Feature or FeatureCollection.
- `center_coordinates` takes [longitude, latitude] in WGS84 with a positive `radius_m`. The buffer uses projected metres.

For public acquisition replace the elevation mapping with `{provider: copernicus}` and specify an AOI of at most 0.2° per axis. Rasterio reads the intersecting cloud-optimized GeoTIFF windows and caches a mosaic by tiles and bounds. Delete the cached subset to refresh. Coverage gaps, network errors and credential-free HTTPS range support depend on the server. Tests exercise caching and local reads offline.

An explicit projected horizontal `target_crs` in metres can override automatic selection. With a user AOI, auto selects centroid UTM. With no AOI it keeps a metric projected input CRS or uses centre UTM. For polar work specify an appropriate projection. Split antimeridian geometries externally. Automatic selection is intended for local studies within one zone. Maximum output size is four million cells. Use `resolution_m` to control sampling. Upsampling adds no measurements.

## Processing and limits

- `terrain.align(path, grid)` warps band 1 onto a north-up projected grid of square cells, using bilinear interpolation for continuous data or nearest neighbours with `categorical=True`. Invalid cells are NaN. Polygon masks use pixel centres.
- Terrain derivatives use finite differences with increasing north and east axes. Slope is the gradient norm (m/m), aspect is the downhill azimuth in degrees clockwise from north, undefined on flats. Curvature here means the elevation Laplacian (1/m). Neighbourhoods crossing nodata can be undefined.
- Routing follows the D8 principle of [O’Callaghan and Mark (1984)](https://doi.org/10.1016/S0734-189X%2884%2980011-0). Each pixel drains to the steepest lower neighbour using diagonal distance where applicable. Direction codes double clockwise from east (1) to northeast (128). Zero denotes no downhill link. Elevation drops per pixel step below 1e-9 m count as flat. Accumulation counts contributing cells including self, before converting to area by multiplying by cell area.
- For real data the highest accumulation outlet on a valid-data boundary is traced upstream via the strongest contributing branch. This yields one main stem with per-link slope equal to drop divided by horizontal distance. Holes can create false outlets. No automatic filling, breaching, flat routing or hydrographic snapping is applied. Supply a conditioned DEM and inspect the route. A short path can reflect a sink or terrain noise. If there is no draining edge path the run stops. Initial width 8 m and Manning n 0.035 are provisional. Trap potential defaults to zero. All discharge follows the selected stem.
- The synthetic network is the design geometry. Its integrated bed drops, quadratic trough, sloping valley walls and offset gravel lenses form the raster. Synthetic routing uses the designed reaches directly. The gridded D8 derivative is diagnostic and need not trace those subpixel channels exactly.
- `terrain.profile(terrain, network, source=0)` returns Easting, Northing, cumulative downstream distance and nearest-cell elevations for a connected series of reaches.

## Extending the catalogue

Register a callable with `goldflow.data.PROVIDERS["provider_name"]` matching the `Provider` protocol. Input is a projected StudyArea, Elevation configuration and cache path. Return a raster path plus DatasetMetadata with source, licence, units, resolution, provenance and processing steps. Reuse the same terrain processing for regional DEM portals. Geological, borehole and survey inputs use their own typed importers. Satellite imagery, hydrographic vector networks and mineral occurrence services would need additional adapters and semantics before integration.

## Surveyed reaches

For real data, add `network: {enabled: true, local_file: reaches.csv, licence: unspecified}` under `data`. Use the terrain frame or set `network.crs` to the source CRS. Use the same schema as `network.csv` from a previous run. Coordinates are metres in the target frame. Distances are recomputed from endpoints. The exported Manning values already include any configured multiplier, so reset it to 1 when reusing the file.

| Column | Meaning |
|---|---|
| reach | Consecutive integer ID in row order from zero |
| x0, y0, x1, y1 | Upstream and downstream XY coordinates within the raster extent |
| downstream | Next reach ID, or −1 at an outlet |
| slope, width_m, manning_n | Positive energy slope (m/m), width (m) and resistance (s/m^(1/3)) |
| discharge_fraction | Fraction of total scenario discharge. Parents must sum to their receiving reach. Outlet fractions must total one. |
| trap | Illustrative local probability in [0,1] conditional on a deposition |

Joins must coincide within 10⁻⁵ m. Cycles and split flows are unsupported. Check that the centreline stays inside valid terrain and avoids NoData holes. Use the first source ID for the main channel if the longitudinal section should follow that branch. The synthetic DEM blends its analytic banks into Gaussian-smoothed hillsides outside the channel. The network geometry is independent of that smoothing.
