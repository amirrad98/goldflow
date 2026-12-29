# GoldFlow

## Results website and source pipelines

[Open the results website](https://amirrad98.github.io/goldflow/) · [View and share local results](docs/RESULTS.md) · [Follow the pipelines and features](docs/PIPELINES.md)

Choose a completed results folder to load the interactive maps, playback, comparisons and cross-sections. Files stay on your computer. The website includes the original viewer logic and links to the code that generates reports, figures, GIS exports and video. It needs no Python installation to view results.

Create a compact viewing bundle from existing reports with `goldflow results pack --input outputs --output dist/results`. Add `--attachments` to include companion reports and exports. Build an offline copy of the website with `PYTHONPATH=src python3 -m goldflow.results site --source . --output dist/website`.

Generated `outputs/` links below refer to local result files. Open those products through the website after selecting your folder; the GitHub repository supplies the source and prepared study inputs. See the [results guide](docs/RESULTS.md) for viewing, sharing and scientific reproduction requirements.

## Survey update for Lightning Creek at Wingdam

[Explore the three-year sequence](outputs/wingdam_surveys/Survey.html#sequence) · [Compare channel beds](outputs/wingdam_surveys/Survey.html#beds) · [Inspect cross-sections](outputs/wingdam_surveys/Survey.html#sections) · [Watch the replay](outputs/wingdam_surveys/Replay.mp4) · [Read the report](outputs/wingdam_surveys/Survey.pdf) · [Check measurements and assumptions](studies/wingdam/survey_update/README.md) · [Numerical comparisons](outputs/wingdam_surveys/tables/focus.csv)

GoldFlow 0.3 adds a mixed gravel bed and a second way to reconstruct the surface from the 2024 LiDAR. The update uses the original bar observations, a 1995 fisheries inventory, 24 widths derived from 1996 BC bank mapping, public drawings, photographs, seismic sections and structural logs. The ordered test uses three 35-day flow windows from station 08KE004 with all states frozen in the gaps. Each single-year test plays one window three times.

In the [ordered test](studies/wingdam/survey_update/SEQUENCE.md), **1,130 of 1,404** eligible parcels stayed in Zone 08 and **760 of 845** stayed in Zone 18. The [map of five alternative histories](outputs/wingdam_surveys/Histories.png) follows identical starting groups. Changing how fine sediment affects scour reduced the retained shares from 80.5% and 89.9% to 42.6% and 43.2% on the LiDAR surface. These are pooled results over 16 hypothetical releases. Only grains that moved and stopped by day 2 qualify. Any subsequent restart ends residence.

In the 1939 continuous-shear runs, **Zone 08 kept more simulated parcels** from the day-2 group (50.50 versus 43.25 per release) and **Zone 18 kept a larger fraction** (83.1% versus 72.1%). All these survivors ended covered by sediment. We found no modern underwater bed survey or measured open slot on either segment. This result depends on hypothetical supply and gravel access. It gives no estimate of natural gold grades.

![Day-105 simulated positions and two field observations](outputs/wingdam_surveys/Zones.png)

To replay a single release offline from the prepared study, install the project with `python -m pip install -e .` and run from the repository root. Choose an empty output directory.

```bash
python studies/wingdam/survey_update/sequence.py --single outputs/my_three_years
```

For the repeated 1939 window, use the package command.

```bash
goldflow cycles --config studies/wingdam/survey_update/replay.yaml \
  --cells outputs/wingdam_surveys/flow/cells.npz --linear-stress \
  --output outputs/my_replay
```

Use the [survey workflow](studies/wingdam/survey_update/README.md) for all runs, data checks and the optional ANUGA rebuild. The app and synthetic demo remain available below.

## Previous flood storage study

[Interactive persistence map](outputs/wingdam_cycles/Persistence.html) · [Play individual 2D journeys](outputs/wingdam_cycles/Paths.html) · [Print report](outputs/wingdam_cycles/Persistence.pdf) · [Methods and reruns](studies/wingdam/CYCLES.md)

In **Sensitivity**, select **Compare 2D locations** to see the [spatial comparison](outputs/wingdam_cycles/Nearby.png). The [burial history](outputs/wingdam_cycles/Burial.png) shows when individual grains became mobile again. **Bedrock** gives [conditional shelter requirements](studies/wingdam/hydro2d/SHELTER.md) calculated from water stresses.

The previous study uses actual daily Water Survey of Canada flows, modern provincial LiDAR and six stream-sampling records. It tracks continuous residence through three recorded crests and two repetitions of the same sequence. The 2D hydraulics were solved with ANUGA. The reference aggregates flow onto 193 reaches. An independent calculation follows grain paths through the triangular mesh.

**Zone 08, 1.008–1.153 km downstream of the model inlet,** ranked in the top three for uninterrupted residence after both repeats in [all 22 hydraulic and routing comparisons](outputs/wingdam_cycles/hydraulic_ranks.csv). Those comparisons assumed an upstream release and open gravel. In the reach model, distributing the release along the channel put Zone 08 ninth. Including finer sediment put it fifteenth. Closing the gravel pores left no continuous residents there. No field evidence established open fractures in the active bed. The gold supply is hypothetical and the maps cannot establish grade.

![Paired reference and direct path results by zone](outputs/wingdam_cycles/Zones.png)

With GoldFlow installed, replay the reach calculation and individual 2D paths from the prepared water fields. Both work offline without installing ANUGA.

```bash
goldflow cycles --config studies/wingdam/cycles.yaml --output outputs/replay_check
goldflow cycles --config studies/wingdam/cycles.yaml \
  --cells outputs/wingdam_cycles/flow/cells.npz --output outputs/paths_example
```

Add `--linear-stress` to the second command to test how interpolating shear between triangles changes where grains stop. For another site with measured fracture patches, the same command accepts [a polygon survey](docs/BED_STORAGE.md#using-a-survey-in-two-dimensions) via `--slots survey.geojson`. No such survey was used here. See the [two-spring comparison](outputs/wingdam_cycles/Springs.png) and [sensitivity to stress interpolation](outputs/wingdam_cycles/Contours.png).

## Other experiments

GoldFlow is a local Python workbench for testing how flow, particle properties and sediment exchange affect downstream transport. A synthetic creek provides a complete experiment without internet access. A second path imports a real elevation raster or requests a small public subset. Real mode fails when elevation is missing or unusable.

The separate [Lightning Creek study](studies/wingdam/README.md) uses public LiDAR, archived daily discharge, geological units, drill logs and geophysical surveys. The [offline study report](outputs/wingdam_lightning/Lightning_Creek.html) compares the one-hour results with a four-hour continuation. Run it from prepared inputs with `goldflow run --config studies/wingdam/wingdam.yaml`.

**The demonstration below is synthetic.** Source mass and exchange rates are illustrative. No field observations were used to calibrate or validate the model. Accumulation describes simulated parcels and cannot establish mineral grade or commercial potential.

![GoldFlow viewer showing synthetic particle positions and four flow scenarios](docs/viewer.png)

## Run the demo

Use Python 3.11 or newer. The verified environment used Python 3.12. From the repository root on macOS or Linux, run

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -e '.[test]'
goldflow demo
streamlit run app.py
```

An existing local installation only needs activation. On Windows use `.venv\Scripts\activate`. The core install is `python -m pip install -e .`. Add `python -m pip install -e '.[gis,test]'` for LAS/LAZ and GeoPackage support and the complete tests.

The CLI prints the exact output directory and viewer URI. Open `viewer.html` directly in a browser for offline playback. Keep `section.html` beside it. The Streamlit app recomputes the experiment with editable controls. To try another experiment or verify the installation, use a second activated terminal.

```bash
goldflow run --config configs/synthetic_demo.yaml
goldflow run --config configs/synthetic_ensemble.yaml
pytest -q
```

Results go to `outputs/<project name>/`. Specify `--output PATH` to change the destination. A nonempty destination gets a numbered sibling to keep independent runs separate. Data file paths are relative to the configuration file. Each export includes a resolved `config.json` that can be passed back to `goldflow run --config`. Keep the referenced inputs available.

## Explore the result

1. Click a row in **Flow scenarios**. Select **Particles** and press the reset arrow, then **Play**. Pause or drag the timeline to inspect a release. Hover over a grain or reach. Playback compresses model time and shows up to 500 seeded parcel IDs. Every exported trajectory retains all parcels at the configured sample times.
2. Filter by grain diameter. The size filter affects the particle display. The charts and **Accumulation** use the full simulation at its final time. The reach heatmap uses a shared square-root scale to show small masses. **Bed shear** uses a shared linear scale in Pa.
3. Toggle boreholes, mapped formations or geophysics, then inspect **Cross-section**. The synthetic profile and boreholes are independent context. The optional layers never change hydraulic or particle calculations.
4. In Streamlit, change a discharge or density and select **Run simulation**. Expand **Numerical results** to download a summary or configuration. Use the CLI with that configuration to write all files.

## What the demo produced

Each run used 2,000 parcels at 0.001 kg each, seed 42, five sizes from 0.05 to 3 mm, and 900 seconds of steady discharge. Resting mass combines deposited and trapped parcels. Exited parcels remain in the accounting.

| Scenario | Discharge (m³/s) | Mean distance (m) | Resting (kg) | In motion (kg) | Exited (kg) |
|---|---:|---:|---:|---:|---:|
| Low flow | 0.5 | 51.59 | 1.961 | 0.039 | 0.000 |
| Normal | 3 | 173.18 | 1.597 | 0.179 | 0.224 |
| High flow | 10 | 274.36 | 1.260 | 0.062 | 0.678 |
| Flood | 30 | 338.73 | 1.079 | 0.038 | 0.883 |

At normal flow the mean paths for 0.05 and 3 mm gold were 469.0 and 13.8 m. Larger grains have higher critical shear and fall faster in the model. The short domain caps the distance of any parcel that exits.

## First geographical study

1. Copy [configs/local_dem.yaml](configs/local_dem.yaml). Put a small, hydrologically conditioned bare-earth elevation GeoTIFF with an embedded CRS and metre elevations at `data/raw/elevation.tif`, or change the relative path. Record licence, source and vertical datum. Use a projected metre CRS or leave `target_crs: auto`.
2. Use the whole raster or supply a WGS84 bounding box, GeoJSON polygon, or longitude/latitude plus radius. For a public surface model, use `provider: copernicus`, set `local_file: null` and provide a small AOI. See [spatial inputs](docs/SPATIAL.md) for limits, attribution and projection details. A 30 m surface model rarely resolves creek geometry.
3. Run the commands below. Check the inferred outlet, centreline, profile and hydraulic geometry. The default D8 route follows one dominant stem and assumes an 8 m width, Manning n of 0.035 and zero trap potential. Import surveyed or corrected reaches with `data.network` for calibrated widths, slopes, roughness, tributaries and trapping assumptions.
4. Set discharge scenarios, source reach IDs, grain sizes, release times and parcel weights from defensible local evidence. Enable individual logs, maps or survey files using the [input schemas](docs/SUBSURFACE.md). Confirm coordinate, datum and unit consistency. Validate against independent flow and tracer data before interpretation.

```bash
goldflow run --config configs/local_dem.yaml
streamlit run app.py -- --config configs/local_dem.yaml
```

A location name is a label. Supply coordinates or a file for actual acquisition. Only the public elevation provider is automated. Other regional datasets require local files or additional provider adapters.

## Reference

- [Architecture and output schema](ARCHITECTURE.md)
- [Methods, assumptions and references](SCIENTIFIC_METHODS.md)
- [Tests, numerical results and limitations](VALIDATION.md)
- [Workstream status](PROJECT_STATUS.md)
- [Example analysis script](examples/inspect_run.py)
- [Synthetic fixtures](data/synthetic/)
