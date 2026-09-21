# Golconda Quadrangle GPBoost case study

## Purpose

This directory is a proposed applied case study for spatial geochemical prediction with GPBoost in the Golconda 7.5-minute quadrangle, Humboldt County, Nevada.

The intended separation of data roles is:

| Role | Data | Permitted use |
|---|---|---|
| Response / truth labels | `golconda_espec_locality_25m.csv` | Model response variables and sample coordinates |
| Input features | GeoTIFFs in `sentinel2 multispectral derivatives/` and `topographic derivatives/` | Predictor extraction at sample and prediction locations |
| Independent qualitative validation | Files in `interpretation shapefiles/` and `quadrangle geologic data/` | Post-hoc geologic interpretation and comparison only |

For the purposes of this study, we do not recommend using the geologic polygons, contacts, alteration features, mining features, or geologic map imagery as predictors, for feature engineering, target construction, hyperparameter selection, or early stopping if they are to remain a held-out qualitative validation source. “Independent” here means withheld from model fitting and selection; it does not establish statistical or provenance independence from the historical geochemical sampling program.

This inventory was checked on 2026-08-21. It describes the files as delivered; processing provenance for the derived rasters and clustered CSV should also be archived before publication.

## Directory contents

```text
.
├── golconda_espec_locality_25m.csv       # clustered E-spec response table
├── sentinel2 multispectral derivatives/
│   ├── ..._Indices.tif                   # 13-band Sentinel-2-derived index stack
│   └── ..._PCA_transformed.tif           # 5-band Sentinel-2-derived PCA stack
├── topographic derivatives/
│   ├── golconda_dem.tif                  # elevation
│   └── golconda_slope_30m.tif            # slope derivative
├── interpretation shapefiles/            # vector geology and map interpretation
└── quadrangle geologic data/
    ├── Golconda_MGQ_1174d.pdf            # published map document
    ├── USGS_GQ1174_UTM.ecw               # georeferenced RGB map image
    └── USGS_GQ1174_UTM.ecw*.xml          # ECW metadata and band statistics
```

## Coordinate reference systems and alignment

The data are not all stored in one CRS or on one grid.

| Data | CRS recorded or inferred | Resolution / extent notes |
|---|---|---|
| Response CSV (`X`, `Y`) | No CRS is embedded. Coordinates and bounds match NAD83 / UTM zone 11N (EPSG:26911); treat this as a strong inference that must be confirmed from the CSV-generation workflow. Units are metres. | X: 457845.861–468401.117; Y: 4524937.791–4538866.380 |
| Interpretation shapefiles | NAD83 / UTM zone 11N (EPSG:26911) | Metre coordinates |
| Sentinel-2 derivative stacks | WGS 84 longitude/latitude (EPSG:4326) | 1,390 × 1,390; 0.00009° pixels (approximately 10 m in this area); bounds about -117.50103 to -117.37593, 40.87485 to 40.99995 |
| DEM and slope | File metadata identifies NAD83(CSRS) / UTM zone 11N + CGVD2013 height (EPSG:6654) | This Canadian compound CRS is unexpected for Nevada and should be verified rather than silently accepted. The numeric horizontal extents closely resemble UTM zone 11N coordinates. |
| Geologic shapefile map | NAD83 / UTM zone 11N (EPSG:26911) | Map scale 1:24,000 |
| ECW map image | Accompanying metadata says NAD27 / UTM zone 11N (EPSG:26711), 3.070881 m pixels, 3,449 × 4,536, RGB | Reproject before overlaying with NAD83 layers. The installed GDAL build used for this inventory could not decode ECW. |

Always transform coordinates explicitly before sampling rasters. Pick and document one projected analysis CRS and one common prediction grid. Do not join by raw `X`/`Y` across EPSG:26911, EPSG:4326, and EPSG:6654.

## Response / truth-label table

### `golconda_espec_locality_25m.csv`

The CSV has 956 rows and 144 columns. Each row represents one spatial cluster/locality, not necessarily one laboratory sample. Comparison with the adjacent source tables used to create this case-study extract shows the following aggregation:

- sample coordinates within a cluster are represented by their arithmetic mean (`X`, `Y`);
- numeric E-spec determinations are represented by their median, ignoring missing values;
- unique non-null qualifier codes are sorted and joined with `;` (which produces `L;N` in some clusters);
- laboratory IDs are joined with `;`.

There are 983 source samples represented by 956 clusters: 933 clusters contain one sample, 20 contain two, 2 contain three, and 1 contains four. Of the 956 localities, 942 have at least one emission-spectrographic determination and 14 have none. A target-specific training set therefore needs to be formed after choosing a response column.

### Identifier and location columns

| Column | Stored type | Meaning |
|---|---|---|
| `CLUSTER_ID` | integer | Unique locality/cluster ID (1–956) |
| `X`, `Y` | floating point | Cluster-mean easting and northing in the inferred EPSG:26911 CRS; metres |
| `N_SAMPLES` | integer | Number of source samples assigned to the locality |
| `N_ESPEC_SAMPLES` | integer | Number of samples at the locality having E-spec data |
| `LAB_IDS` | string | One or more source laboratory sample IDs separated by `;` |

`CLUSTER_ID` and the (`X`, `Y`) pairs are unique in this table.

### Analytical response columns

There are 69 numeric determination columns and 69 paired string qualifier columns. Names follow:

```text
<ELEMENT><UNIT>_S     numeric E-spec determination or limit
<ELEMENT><UNIT>_SQ    analytical qualifier paired with that determination
```

`_S` denotes emission spectroscopy. `PCT` is percent by weight and `PPM` is parts per million.

- Percent-by-weight elements: Al, Ca, Fe, K, Mg, Na, P, Si, Ti.
- Parts-per-million elements: Ag, As, Au, B, Ba, Be, Bi, Cd, Ce, Co, Cr, Cs, Cu, Dy, Er, Eu, Ga, Gd, Ge, Hf, Hg, Ho, In, Ir, La, Li, Lu, Mn, Mo, Nb, Nd, Ni, Os, Pb, Pd, Pr, Pt, Rb, Re, Rh, Ru, Sb, Sc, Se, Sm, Sn, Sr, Ta, Tb, Te, Th, Tl, Tm, U, V, W, Y, Yb, Zn, Zr.

Examples are `FEPCT_S` / `FEPCT_SQ` and `CUPPM_S` / `CUPPM_SQ`.

Qualifier meanings, from the source National Geochemical Database metadata, are:

| Qualifier | Meaning | Interpretation of paired numeric value |
|---|---|---|
| blank | Unqualified determination | Reported concentration |
| `L` | Detected below the lower determination limit | Numeric value is the lower determination limit, not a measured concentration |
| `N` | Not detected above the lower determination limit | Numeric value is the lower determination limit, not a measured zero |
| `G` | Greater than the upper determination limit | Numeric value is the upper determination limit |
| `L;N` | Cluster contains both `L` and `N` source qualifiers | Aggregated qualifier; inspect or propagate as left-censored rather than as an exact value |

The file contains 13,134 non-null qualifier cells: 9,179 `N`, 3,728 `L`, 182 `G`, and 45 `L;N`. Do not discard the `_SQ` columns or treat qualified numeric values—especially zeros paired with `N`—as ordinary observations.

Target availability is highly uneven:

- 30 targets have 937–942 non-null values: Ca, Fe, Mg, Ti, Ag, As, Au, B, Ba, Be, Bi, Cd, Co, Cr, Cu, La, Mn, Mo, Nb, Ni, Pb, Sb, Sc, Sn, Sr, V, W, Y, Zn, and Zr.
- 22 targets have only 1–21 non-null values: Al, K, Na, P, Si, Ce, Ga, Ge, Hf, Hg, In, Li, Pd, Pt, Re, Se, Ta, Te, Th, Tl, U, and Yb.
- 17 targets are entirely empty: Cs, Dy, Er, Eu, Gd, Ho, Ir, Lu, Nd, Os, Pr, Rb, Rh, Ru, Sm, Tb, and Tm.

For a continuous-response case study, select one or more sufficiently populated targets in advance and define a documented censoring policy. Reasonable analyses may compare complete-case modeling, a defensible limit-substitution sensitivity analysis, and/or a detection-plus-concentration formulation. Report results by qualifier status and do not use `N` values as literal zeros.

## Predictor rasters

All four predictor files are floating-point GeoTIFFs. The two Sentinel products have no declared NoData value; the topographic rasters do.

### Sentinel-2-derived indices

`sentinel2 multispectral derivatives/golconda_20250615_20250925_tile0000_-117.5009_40.8749_-117.3760_40.9999_Indices.tif`

- Shape/type: 1,390 × 1,390 pixels, 13 bands, Float32, EPSG:4326.
- Filename encodes `20250615_20250925`; this appears to be a source/compositing date interval, but the compositing algorithm and cloud/mask rules are not embedded and must be recovered from the generation workflow.
- Bands in order:

| Band | Description |
|---:|---|
| 1 | Iron Oxide Ratio |
| 2 | Ferric Iron |
| 3 | Ferrous Iron |
| 4 | Mafic Index |
| 5 | Ferric Oxides (`B11/B8`) |
| 6 | Clay / Kaolinite / AlOH |
| 7 | Gossan |
| 8 | Carbonate Index |
| 9 | Chlorite Index |
| 10 | Hydroxyl Alteration Proxy |
| 11 | Biotite / Chlorite / Amphibole |
| 12 | NDVI |
| 13 | NDWI |

Important QC finding: band 13 (NDWI) is exactly zero over the entire raster and has no predictive variance. Exclude it unless the generation pipeline is corrected. The formulas for most named ratios are not stored in the GeoTIFF metadata; band names alone are not sufficient methodological provenance for a paper.

### Sentinel-2-derived PCA

`sentinel2 multispectral derivatives/golconda_20250615_20250925_tile0000_-117.5009_40.8749_-117.3760_40.9999_PCA_transformed.tif`

- Shape/type: 1,390 × 1,390 pixels, 5 bands, Float32, EPSG:4326.
- Bands: `PCA-1` through `PCA-5`.
- The raster does not store input-band identities, scaling/standardization, fitted means, loadings, explained-variance ratios, training mask, or fitting extent. Archive these before using PCA results in a reproducible paper.
- The PCA and index stacks are aligned to the same grid.

### Topography

| File | Shape/type | Pixel size | Band / units | NoData | Observed valid range |
|---|---|---:|---|---:|---:|
| `topographic derivatives/golconda_dem.tif` | 1,162 × 1,528, 1-band Float32 | 9.121644 m | Elevation; metadata says metres | -999999 | 1339.868–1886.127 m |
| `topographic derivatives/golconda_slope_30m.tif` | 353 × 465, 1-band Float32 | 30 m | Slope; metadata incorrectly says metres; the values appear consistent with degrees, but units must be confirmed from the generating command | -9999 | 0.000165–38.9714 |

The topographic rasters share an origin but not a resolution. Their filenames and metadata do not document the DEM source, slope algorithm, edge handling, or resampling method.

### Point-to-raster coverage check

Assuming the CSV coordinates are EPSG:26911 and transforming them to each raster CRS:

- 6 of 956 locality centroids fall just outside the Sentinel grid. Because the Sentinel rasters have no NoData declaration, standard sampling can return apparent all-zero feature vectors for these out-of-bounds points. The affected cluster IDs are 56, 437, 449, 675, 676, and 701.
- DEM sampling returns its NoData sentinel at 11 localities (including 5 outside its bounds).
- Slope sampling returns its NoData sentinel at 14 localities (including 5 outside its bounds).

Use an explicit inside-bounds test plus masked sampling. Convert NoData and out-of-bounds results to missing values; never pass the numeric sentinels or synthetic zero vectors to GPBoost.

## Held-out qualitative validation data

### Interpretation shapefiles

All shapefiles use EPSG:26911. Each logical shapefile consists of several required sidecars: `.shp` geometry, `.shx` index, `.dbf` attributes, and `.prj` CRS; `.sbn`/`.sbx` are spatial indexes and `.shp.xml` contains metadata. Keep files with the same basename together.

| Layer | Geometry | Features | Main interpretation |
|---|---|---:|---|
| `GeoFrame` | Polygon | 1 | Quadrangle/map frame |
| `GeoPolys` | Polygon | 506 | Geologic map-unit polygons; `Symbol` has 24 unit codes |
| `RockLabels` | Point | 507 | Cartographic unit labels corresponding to the same 24 `Symbol` codes |
| `RockLines` | LineString | 623 | Contacts/faults; named remarks include Iron Point Thrust and Golconda Thrust |
| `Attitudes` | Point | 225 | Structural attitude symbols/measurements |
| `AlterationPoints` | Point | 23 | Mapped alteration occurrences/symbols |
| `Mining` | Point | 139 | Mining-related map symbols |
| `OverlayPolys` | Polygon | 23 | Alteration/overlay polygons |
| `OverlayLines` | LineString | 33 | Boundaries/lines for overlays |
| `LineOfCrossSection` | LineString | 4 | Cross-section traces A–D |
| `LinePoints` | Point | 21 | Map line-related point symbols |

Common fields are `OBJECTID` (feature identifier), `Kind` (top-level category), `Type` (subcategory), `Style` (cartographic feature code), `Symbol` (map mnemonic), `Symval` (additional numeric cartographic control), `Remarks`, `ItemID` (foreign-key placeholder), and `Selected`. Polygon/line layers may also contain `SHAPE_Area` and `SHAPE_Leng` in CRS units. Many fields are cartographic codes, not analysis-ready geological classes. `GeoPolys.Symbol`, `RockLabels.Symbol`, and the map legend/PDF are the best starting points for unit interpretation.

The embedded metadata identifies the source as R. L. Erickson and S. P. Marsh, *Geologic Map of the Golconda Quadrangle, Humboldt County, Nevada*, USGS Map GQ-1174 (1974), at 1:24,000 scale. It describes a map with four cross sections and 25 units. The metadata's use constraint says to reference and acknowledge the Nevada Bureau of Mines and Geology or the specific authors in derived products and not to reproduce the data for commercial purposes. Confirm publication rights and the authoritative citation before submission.

### Quadrangle geologic map files

- `Golconda_MGQ_1174d.pdf` is the human-readable geologic map and legend for qualitative interpretation.
- `USGS_GQ1174_UTM.ecw` is an 8-bit, three-band RGB georeferenced scan. Its `.aux.xml` labels the bands Red, Green, and Blue. Use it for visual overlay, not as a model feature.
- `USGS_GQ1174_UTM.ecw.xml` is legacy Esri/FGDC metadata. Several fields retain `REQUIRED:` placeholders, so it should not be treated as complete provenance.

Suggested held-out checks include whether predicted anomalies spatially coincide with mapped alteration/mining occurrences, whether anomaly boundaries follow or cross mapped contacts/faults, and how predictions vary among map-unit polygons. These are interpretive comparisons, not a substitute for quantitative validation against unseen geochemical observations.

## Recommended modeling protocol

1. Pre-register the target element(s), qualifier/censoring treatment, predictor bands, spatial block size, and evaluation metrics.
2. Confirm the CSV CRS and the DEM/slope CRS/units from the generation scripts; select one projected analysis CRS.
3. Build a common raster stack with documented extent, resolution, resampling method, NoData mask, and feature names. Use continuous-data resampling for continuous rasters.
4. Extract predictors only where every required feature is valid, or define and document a missing-feature policy. Drop constant NDWI unless regenerated.
5. Split by spatial blocks or buffered folds rather than ordinary random rows. Nearby 25 m clusters and spatially smooth rasters make random cross-validation optimistically biased.
6. Fit a feature-only boosting baseline, a spatial/random-effect baseline, and GPBoost under the same folds. Separate fixed-effect predictive performance from spatial interpolation performance.
7. Keep all geologic validation layers sealed until the model and hyperparameters are fixed. Then perform the qualitative comparisons under a written rubric.
8. Archive software versions, seeds, fold assignments, raster-generation scripts, PCA loadings, index formulas, and an immutable data manifest/checksum table for reproducibility.

## Known limitations requiring resolution before publication

- The truth table contains many censored/limited determinations and is not a set of exact continuous labels without qualification.
- Fourteen locality rows have no E-spec response at all; availability varies by element.
- The 25 m clustering method and clustering distance semantics are not included in this directory, although the aggregate behavior can be verified from adjacent source tables.
- CSV CRS is inferred, not declared.
- Six truth localities are outside the Sentinel footprint; topographic NoData affects additional localities.
- NDWI is constant zero.
- DEM source and topographic-derivative commands are absent.
- The qualitative geologic map is from 1974 and carries explicit reuse constraints in its metadata.

