# View and share completed results

[Open the results website](https://amirrad98.github.io/goldflow/) and choose **Choose results folder**. Select an unzipped viewing bundle or an existing GoldFlow output folder. The browser reads local files; it does not upload them. **Clear loaded files** releases the collection from the page. Reloading also clears it.

The website has no preloaded study results. Its maps, controls, playback, comparison logic and layouts are compiled from the same source templates used by the original reports. Choosing a result supplies the display data those templates need. An individual HTML report can also be selected; choose its containing folder to make companion links available.

## What can be viewed

| Completed result | Included interactions | Generator and template |
|---|---|---|
| `Survey.html` | Ordered 1938–40 sequence, repeated windows, routing, grain sizes, gravel access, bed comparisons, motion, cross-sections and field evidence | [Generator](../studies/wingdam/survey_update/viewer.py), [HTML](../studies/wingdam/survey_update/viewer.html), [controls](../studies/wingdam/survey_update/viewer.js), [sections](../studies/wingdam/survey_update/sections.js) |
| `Persistence.html` | Flood storage, sensitivity, spatial comparisons, grain selection and conditional shelter | [Generator](../studies/wingdam/scripts/persistence.py), [HTML](../studies/wingdam/scripts/persistence.html), [controls](../studies/wingdam/scripts/persistence.js) |
| `Paths.html` | Daily positions, recorded journeys, mesh fields and playback | [Generator](../studies/wingdam/scripts/paths.py), [HTML](../studies/wingdam/scripts/paths.html), [controls](../studies/wingdam/scripts/paths.js) |
| `Lightning_Creek.html` | Original study, four flow scenarios, geology, transport and sensitivity | [Generator](../studies/wingdam/scripts/brief.py), [template and controls](../studies/wingdam/scripts/study.html) |
| `viewer.html` | Synthetic or real experiments, size filters, particle playback, accumulation and flow | [Generator](../src/goldflow/visualization/__init__.py), [template and controls](../src/goldflow/visualization/viewer.html) |
| `section.html` | Existing interactive Plotly geology/geophysics cross-section | [Figure generator](../src/goldflow/geology/section.py), [HTML export](../src/goldflow/export.py) |

Images and video included with a collection can be viewed in the website. PDFs, tables and GIS exports have download links. Linked interactive reports open in the same workspace. Missing companions are identified explicitly. A viewing bundle contains only the display samples and aggregates already embedded in the original reports; it is not a replacement for full-precision numerical archives.

## Prepare a compact bundle

Run from the repository root using the installed GoldFlow environment:

```bash
goldflow results pack --input outputs --output dist/results
```

This extracts JSON payloads from completed reports, compresses them losslessly with gzip and writes `goldflow-results.json`. It includes any `section.html` companions. It never reruns a simulation or opens LiDAR, raw evidence, water-field archives or trajectory NPZ files. All original results stay in place. Use an empty destination outside the input folder; an existing nonempty destination is rejected.

To include top-level PDFs, figures, video, KMZ/GeoPackage exports and CSV/GeoJSON files linked by the interactive reports:

```bash
goldflow results pack --input outputs --output dist/results-with-attachments --attachments
```

The attachment option is a presentation handoff, not an exhaustive scientific archive: it excludes TIFF rasters, NPZ arrays, unlinked tables and nested simulation runs. Those remain in the original output tree. Selecting that original tree in the browser makes available companions accessible without copying them.

Zip the resulting folder to share it, or transfer the folder as-is. The recipient unzips it, opens the website and chooses the folder. Modern browsers support the folder picker and gzip decompression; the individual HTML picker provides a fallback for original reports. Large reports need enough browser memory to decode their embedded arrays and images.

The packaging commands also work with only Python's standard library, without installing scientific dependencies:

```bash
PYTHONPATH=src python3 -m goldflow.results pack --input outputs --output dist/results
```

## Build the website locally

```bash
PYTHONPATH=src python3 -m goldflow.results site --source . --output dist/website
```

Open `dist/website/index.html` directly in a browser. It works offline, including the folder loader, with no local server. Source links require internet access. Alternatively, serve that directory with `python3 -m http.server --directory dist/website`.

The build produces one portable HTML file and `.nojekyll`, about 335 KiB in the initial implementation. No result payloads, Python runtime, solver, npm packages or third-party network scripts are needed. The [Pages workflow](../.github/workflows/pages.yml) builds this same site and publishes only the generated website directory. It never packages `outputs/`, `dist/`, raw inputs or temporary files.

## How the separation works

The [viewer registry](../src/goldflow/results/viewers.json) identifies each canonical template, its script insertions, its JSON marker and required display keys. The [builder and exporter](../src/goldflow/results/__init__.py) use that registry. The [website shell](../src/goldflow/results/web/index.html) and [loader](../src/goldflow/results/web/app.js) provide collection browsing and companion navigation.

The original scientific generators and standalone reports keep their existing interface. Adding or editing a feature in a canonical viewer is reflected in the next website build. The portable bundle has a versioned manifest; it preserves the original report path so companion links continue to resolve. `source_sha256` records the source HTML identity for provenance. It is not a signature or a browser-side integrity check. The current viewer templates expect the current display schema; incompatible older/future payloads may require the corresponding version of the website.

Imported report JavaScript is not executed to recover a payload. The loader parses the JSON and inserts it into the source-controlled template. Views run in a sandboxed frame with network requests disabled. The optional `section.html` companion is displayed as its existing standalone HTML inside that frame. Files are not stored in local storage or sent to GitHub.

## Reproduce the scientific work

Viewing a completed report requires its display files. Recomputing it requires the inputs and environments described in these workflows:

- [Pipeline and feature map](PIPELINES.md): code entry points from evidence to final products.
- [Survey workflow](../studies/wingdam/survey_update/README.md): evidence, terrain alternatives, forcing, mixed gravel, runs, comparisons, figures, PDF, GIS and video.
- [Ordered sequence](../studies/wingdam/survey_update/SEQUENCE.md): state continuity, cohort identity and the three-window design.
- [Flood cycles](../studies/wingdam/CYCLES.md): reach and mesh transport, sensitivities, persistence, figures and exports.
- [Original Lightning Creek study](../studies/wingdam/README.md): acquisition, prepared inputs, four flows and continuation.
- [Validation](../VALIDATION.md), [methods](../SCIENTIFIC_METHODS.md) and [architecture](../ARCHITECTURE.md): assumptions, numerical checks and data contracts.

The website cannot generate missing results from empty inputs. The source repository contains the production logic and prepared study inputs; raw source caches, solver intermediates and full simulation output remain separate.

## Verify a website build

The standard test suite checks extraction, all five payload formats, companion selection, invalid inputs and reuse of the canonical templates. With Playwright (the `movie` extra) and Chrome installed, the browser check uses completed results to exercise the website offline:

```bash
python tests/browser/check_results_site.py --site dist/website/index.html --results dist/results
```

It checks rendering, survey navigation and timeline changes, flood tabs, recorded journeys, available Plotly companions, rejected incomplete bundles, mobile layout and absence of HTTP requests. Screenshots go to the ignored `output/playwright/` directory.
