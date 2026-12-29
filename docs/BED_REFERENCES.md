# Gravel exchange and placer retention across floods

These are comparisons for sensitivity studies. None of the studies below measures a local capture rate, scour depth or gold recovery fraction for Lightning Creek. The size percentiles D15, D50 and D90 refer to the **host sediment** unless indicated otherwise.

## How deep does a flood disturb gravel?

* [Wilcock et al. (1996)](https://doi.org/10.1029/96WR01628) used local shear and the median diameter of the gravel fraction on the Trinity River. With Θ = τ / [(ρgravel − ρwater) g D50], transport approached zero near Θ = 0.031. Scour reached the base of the surface layer near 0.035. For plane-bed transport they inferred a maximum slightly under two surface layers. Lateral variation was substantial. These values cannot give the local stress from a reach average or define the threshold for exposed gold.
* [Vázquez-Tarrío et al.](https://doi.org/10.1002/esp.5027) compiled field measurements of active depth H during transport episodes. Their [Table 2, normalized fits](https://ria.asturias.es/RIA/bitstream/123456789/14601/1/ESP-20-0073.R2_edited.pdf#page=62) gives H / D50 = a (Qpeak / Qbankfull)^b, using the surface median. Both ratios are dimensionless.

| Morphology | a | b | R² | Observations |
|---|---:|---:|---:|---:|
| Riffle–pool | 0.82 | 0.79 | 0.27 | 124 |
| Step–pool | 1.50 | 1.16 | 0.63 | 24 |
| Plane bed | 0.80 | 0.28 | 0.32 | 9 |

The plane-bed fit has p = 0.11. Treat these curves as morphology comparisons for mobile beds with known bankfull discharge. They estimate an event-scale exchange thickness. Net bed elevation change and point scour can differ substantially.

[Haschenburger (1999)](https://doi.org/10.1029/1999WR900153) examined spatial distributions of scour and fill across six single-thread gravel channels, widths 6–20 m. [Bigelow (2005), equations 1–3 and Table I](https://archive.terrainworks.com/docs/ScourFill-RRA.pdf#page=2) gives the exponential tail exp(−λz) for area fraction exceeding depth z in one event. Use reach-average boundary stress at peak flow and the surface median D50 to calculate Θpeak. For z in metres,

    λ = 333 exp(−1.52 Θpeak / 0.045) m⁻¹
    mean depth = 1/λ

The coefficient 3.33 cm⁻¹ converts to 333 m⁻¹. At Θpeak = 0.103 the mean is 0.09739 m, close to Bigelow's 9.8 cm example. [inSTREAM v5](https://www.humboldt.edu/sites/default/files/ecological-modeling/2024-09/instream5-0modeldescription.pdf#page=89) and [v7.3](https://www.humboldt.edu/sites/default/files/ecological-modeling/2024-09/instream73userman2023-07-07.pdf#page=138) agree on 3.33. The earlier [USDA GTR-182](https://www.fs.usda.gov/psw/publications/documents/psw_gtr182/psw_gtr182.pdf#page=74) shows 0.33 for the same centimetre units, an apparent decimal error.

Applying the event distribution at each timestep would repeatedly count the same flood. It gives a nonzero depth even at zero stress and grows rapidly at high stress. Bigelow found three of four predicted scour and fill distributions differed significantly from field measurements. Restrict comparisons to mobile gravel and check against independent scour data and available cover.

## What remains after a flood?

[Hassan & Church (1994)](https://doi.org/10.1029/93WR03351) found approximately exponential burial depths for **mobile gravel tracers** in single-peaked floods. [Hassan et al. (2025)](https://doi.org/10.1029/2025WR041119) measured mean burial of 0.3–0.8 surface D90 in East Creek, British Columbia, contrasting with 0.4–2 D90 in a more dynamic bar-dominated channel. Smaller clasts tended to lie deeper. A major flood affected successive years. These ranges concern means of coarse tracer populations. They provide sensitivity scales only. The surveys recovered 56–86% of tracers, with possible bias against deep burial and long travel.

[Gibson et al. (2009)](https://doi.org/10.1111/j.1365-3091.2008.00991.x) observed near-surface clogging in flume tests with D15 gravel / d85 incoming sand ≤ 10.6 and deep percolation at ratios ≥ 15.4. These ratios depend on both size distributions. A single gold diameter cannot replace the incoming sand distribution. Test open and already infilled voids separately when pore geometry and sediment supply are unknown.

## What can be inferred for gold?

[BC Geological Survey Open File 1990-28](https://cmscontent.nrs.gov.bc.ca/geoscience/publicationcatalogue/OpenFile/BCGS_OF1990-28.pdf#page=13) describes shelter by coarse particles, declining trapping as voids fill, and how fine grains can bypass the bed yet become difficult to entrain after entering pores. [Wang's scale study](https://www.iahr.org/library/infor?pid=6151) observed predominantly saltating gold confined to roughly 10–50% of one model channel's width. A reach mean cannot locate a lateral concentration.

[Youngson & Craw (1999)](https://doi.org/10.2113/gsecongeo.94.5.615) report persistent crevice retention of coarse (>3 mm, >0.5 g) and compact gold in incised New Zealand valleys, with release tied to bedrock erosion. This observation concerns individual grains and mapped bedrock settings. A parcel's statistical mass and a DEM slope cannot establish those conditions.

For repeated floods, distinguish **exposure** by local scour, **entrainment** of an exposed grain, and **suspension** after entrainment. Compare observed bed texture, void filling, scour-chain maxima, successive surface surveys and size-resolved tracer recovery. Preserve unresolved burial between events. Compare persistent crevice storage only where there is independent evidence for accessible rock. Avoid interpreting an analog envelope as a confidence interval or a local mineral grade.
