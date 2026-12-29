# How rib orientation changes the force needed to move gravel

**A grain required more tilt to move across rock ribs than along them in all four size classes.** For the gravel with a 13.8 mm intermediate axis the medians were 48.0° across and 31.3° along. The [GoldFlow pivot model](../../../docs/BED_STORAGE.md) gives a threshold ratio of 1.83 without lift. Accounting for lift in a controlled comparison with a published force model gives 1.41. These are ratios for a laboratory comparison. The study did not measure gold movement or sample Lightning Creek.

## What was measured

[Buechel, Hodge and Kenmare (2022), §§2.1–2.2, Figures 2–3 and 6a](https://doi.org/10.1002/esp.5463) describe a tilt table with printed replicas of surveyed riverbeds. This check uses the ribbed River Garry replica with no added alluvium. Tilting moved a grain across the ribs on R1 and parallel to them after rotating the tile by 90° on R1_rot. One natural gravel per sieve class was dropped about 20 mm onto each test cell. The angle from horizontal was recorded when displacement exceeded one grain diameter.

The [angle summary](rock_pivots.csv) uses three repeats in each of 48 measured cells across the ribs and 47 along them. Each cell measures 30 × 30 mm. The **1,140 readings represent repeated placements of four grains**. Different cell coverage in the two directions precludes a paired comparison of individual sites. Percentiles pool valid readings within each orientation and grain class. The nominal sieve labels differ from the measured intermediate axes.

| Sieve label (mm) | Intermediate axis (mm) | Across median (°) | Along median (°) | GoldFlow without lift | GoldFlow with fitted lift | Published model 1 |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 12 | 60.55 | 33.0 | 2.7273 | 1.6456 | 1.6456 |
| 11 | 13.8 | 48.0 | 31.3 | 1.8266 | 1.4072 | 1.4072 |
| 16 | 16.9 | 44.6 | 29.2 | 1.7645 | 1.4046 | 1.4046 |
| 32 | 20 | 45.0 | 33.3 | 1.5224 | 1.2780 | 1.2779 |

The final three columns give dimensionless across-to-along critical shear ratios. Only the two angle columns and grain dimensions come from measurements. The final column divides the two medians of the authors' **calculated** shear stresses in Pa.

## How the calculation was checked

Equations 1–2 of [Part 1](https://doi.org/10.1002/esp.5463) give the no-lift balance. Dividing drag by immersed weight gives tan φ at incipient rolling. [Hodge and Buechel (2022), Part 2, p. 3349, equation 1](https://doi.org/10.1002/esp.5462) include lift. For drag and lift proportional to shear, write the corresponding coefficients per unit immersed weight as a and b in Pa⁻¹. Holding those coefficients fixed for the two orientations gives

    1 / τc = a cot φ + b
    L = b / a
    K = (cot φalong + L) / (cot φacross + L)

Here L is an effective lift-to-drag force ratio. At zero lift K reduces to tan φacross / tan φalong. The rock-slot interface uses the cross-rib median for the more resistant pivot and the along-rib median for the reference. Only these angles and L enter this isolated check. No simulated slot location, dimensions, capture fraction or escape frequency are inferred.

For each size, [the script](rock_pivots.py) fits a and b by least squares to the **along-rib** model 1 output alone. In [Part 2, Table 1, p. 3352](https://durham-repository.worktribe.com/preview/1188520/37234VoR.pdf#page=5), model 1 varies pivot angle while fixing the hydraulic roughness length and excluding sheltering. Models 2 and 3 change roughness and then add sheltering. Their medians are retained separately. The model stresses are columns 3–5 in the archive. The exposure column is unused.

The archive includes 30 readings at or above 90°. They remain in the descriptive summaries. The single-pivot calculation requires angles strictly between 0° and 90°, leaving 556 along-rib cases to fit and 554 cross-rib cases to check. The [inferred force ratios](rock_lift.csv) span 0.879–0.946. The largest relative difference from a held-out cross-rib model 1 stress was 0.0052% or less. This checks the algebra against rounded outputs from a model with the same force balance. It supplies no independent hydraulic validation. The simplified comparison uses the ratio evaluated at median angles, which can differ slightly from a ratio of median stresses.

## Limits for the creek

In an independent flume study, [Larimer et al. (2021), §3.1 immediately after Table 1](https://doi.org/10.1029/2020JF005834) increased flow until gravel moved on perforated steel. For 10–61 mm grains the mean critical Shields numbers were 0.0167 ± 0.0040 and 0.0145 ± 0.0016 at slopes 0.033 and 0.023 respectively. The spreads are standard deviations. This evidence concerns exposed gravel on a particular substrate. Sheltered gold inside a rock opening may behave very differently.

The [local surface survey](README.md) cannot specify slot availability, rib orientation or force transmission. The [creek configuration](../cycles.yaml) retains an empty pocket list. Applying the laboratory L or angles to gold at a mapped reach would require separate measurements of the two pivot geometries, entry and cover, plus near-grain drag and lift. A test with submerged tracers of known density and shape could then challenge the predicted release thresholds directly.

## Attribution and reproduction

Derived from R. A. Hodge, M. E. H. Buechel and S. Kenmare (2022), [The influence of bedrock river morphology and alluvial cover on gravel entrainment, datasets](https://doi.org/10.5281/zenodo.6798180), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). GoldFlow selected the two bare R1 orientations, calculated percentiles and fitted the force ratios. The archive checksums were verified against the [Zenodo record](https://zenodo.org/api/records/6798180) on 28 December 2026. The following SHA-256 values pin the original downloads.

| Input | SHA-256 |
|---|---|
| [Pivot angle data](https://zenodo.org/api/records/6798180/files/pivot%20angle%20data.zip/content) | `fd21db68024d10083b851b384d1054a43fd6723193eedbb25739e6f8a384f6b5` |
| [Entrainment modelling data](https://zenodo.org/api/records/6798180/files/entrainment%20modelling%20data.zip/content) | `63390b75509d202de95a3ccfe314eafd85021cb1525606095d9d42261d5b54bf` |

With GoldFlow installed, run the offline comparison from the repository root.

```bash
python studies/wingdam/bed_evidence/rock_pivots.py
```

For a full audit, save the two linked archives as `angles.zip` and `model.zip`. The following command reads the MATLAB matrices as numbers, compares every measured angle against the model archive, refits the coefficients and checks both tables. Add `--write` to regenerate the tables.

```bash
python studies/wingdam/bed_evidence/rock_pivots.py --archives angles.zip model.zip
```
