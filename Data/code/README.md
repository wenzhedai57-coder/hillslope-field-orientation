# Reproducing the field-orientation analyses

The complete data release includes the field tables, figure data and grid. The smaller journal ZIP omits the large field tables. Use the full release for the photo linkage and field-level checks. The commands below run in the code directory. Use a clean copy when changing the land-cover rule or data vintage. Pickle files are local intermediate results. Read only ones that you generated yourself or otherwise trust.

## Scope and environment

The analytical scripts implement the published workflow. Three levels of verification are distinct.

1. The released tables support recalculation of the main estimates and the repeatability of manual ratings.
2. The online example runs the upstream analysis on one complete 2025 GeoParquet row group. It is an integration test. It does not estimate global sensitivity.
3. A fresh worldwide reconstruction requires the raw collections and additional historical inputs listed below. Unarchived data vintages, failed downloads and the original calibration and map caches can affect an exact replay.

The original environment was reported as Python 3.13.18. The online example was tested in a new Python 3.12.10 environment with the direct dependencies pinned in `requirements.txt`. Use a 64-bit interpreter. Only one OpenCV distribution should be installed. The country raster alone occupies about 324 MB. Full analysis produces large local caches, downloads imagery and repeatedly reads remote GeoParquet byte ranges. Storage, memory and runtime depend on the inputs, service speed and number of workers.

~~~sh
python -m venv .venv
~~~

Activate the environment using `.venv\Scripts\Activate.ps1` on Windows or `source .venv/bin/activate` on Linux/macOS, then run

~~~sh
python -m pip install -r requirements.txt
python -m pip check
python reproduce_release.py
~~~

The final command runs the **offline** checks from the complete release, including a comparison of the recomputed rating linkage, Figure 7 estimates, Table 3 and WorldCover summaries against the distributed tables. It prints the verification directory. No raw-input caches are needed. Locate the exact release before comparing output files.

For the two separate checks below, the first two commands require internet access. The last one reconstructs the linkage locally and writes `us_curve_linkage.csv` in the code directory.

~~~sh
python prepare_inputs.py
python check_block.py --zone 33 --group 432 --output block_check.json
python link_photo_ratings.py --search
~~~

Run `check_block.py` in the original code directory. This non-random Austrian test block was chosen for its compact geographic extent. The program fetches field geometries, computes principal axes, slopes and slope aspects, looks up the country, then evaluates the study overview and the native WorldCover layer at the same candidate centroids. It does not write to the census. The observed reference output is in `block_33_432.json`. The source had 8,192 polygons, including 5,535 passing the area and geometry checks and 2,772 on slopes of 3–40%. The study layer classified 2,119 as cropland and the native layer classified 2,135. Of these, 55 appeared only in the study layer and 71 only in the native layer. These are checks on row membership, not a land-cover accuracy assessment.

### Photo ratings

`link_photo_ratings.py` uses `../field_data/united_states_rows.csv`, `us_curve_sortings.csv` and `us_curve_eye.json`. It replays the tile ordering and seeded sampling in `job_uscurve.py`. Of all possible control sizes from 80 to 3,593, only 700 reproduces all 46 first-round “yes” and 22 “unclear” image indices. The link is a deterministic reconstruction from the released row order. It cannot identify or authenticate the rater or the source image date.

In `us_curve_linkage.csv`, `number` starts at 1 in the rating sheet. `chip_index_zero_based` identifies the image position in the combined sample sorted by tile and original record. `us_table_row_one_based` is the record number in the US field table, excluding its header. `automatic_curved_positive` indicates that the automatic rule detected contour-curving rows. A value of 0 means no positive detection and does not imply that the field was readable. The automatic rule flagged 34 of 160, of which 30 and 28 were rated positive in rounds 1 and 2. The script also recalculates the six rating-based percentages in Text S2. Never transfer these ratings to a fresh sample without checking the image identity.

## Inputs

`prepare_inputs.py` creates `ftw_index.pkl` from the [published FTW index](https://data.source.coop/ftw/global-data-2e/index/vector.parquet), checks the 60 zones and 222,161,934 polygons of the [2025 global vector layer](https://source.coop/ftw/global-data-2e), and prepares the following paths. `prepared_inputs.json` records checksums for a completed run. Core downloads are checked against frozen SHA-256 values in the script. Inspect source changes before replacing a checksum. The exact historical boundary releases were not archived. The prepared boundary files are documented reconstruction inputs.

| Source | Preparation |
|---|---|
| [Natural Earth, 1:10m administrative boundaries](https://www.naturalearthdata.com/downloads/10m-cultural-vectors/) and [1:50m land](https://www.naturalearthdata.com/downloads/50m-physical-vectors/50m-land/) | Keep ZIP archives in `ne/`. Use `ADM0_A3` order and `country_grid.py` to generate `country_index.csv` and `country_002.npy`. Derive `us_states.pkl` (US states and DC) and `de_laender.pkl` (German states) from level 1 in geographic coordinates. |
| [GISCO 2024 country polygons](https://gisco-services.ec.europa.eu/distribution/v2/countries/geojson/CNTR_RG_01M_2024_4326.geojson) | 1:1 million, EPSG:4326, `ne/gisco_cntr_01m.geojson`. |
| [Copernicus GLO-30](https://registry.opendata.aws/copernicus-dem/) and [ESA WorldCover v200](https://esa-worldcover.org/en/data-access) | The census fetches tiles as needed. The study lookup selects `overview_level=1`, the second overview with four times the native angular pixel spacing. See [WorldCover modes](WORLDCOVER_MODES.md) before changing this rule. |
| [GloRESatE v2](https://doi.org/10.5281/zenodo.11078865) | Extract the 0.1° global annual erosivity grid `rfac/GloRESatE/GloRESatE.tif` from the merged-product ZIP. |
| [SoilGrids 1 km aggregates](https://files.isric.org/soilgrids/latest/data_aggregated/1000m/) | Inputs `soil/{clay,sand,silt,soc}.tif` are the corresponding `*_0-5cm_mean_1000.tif` files on the interrupted Goode homolosine grid. Texture values are divided by 10, organic carbon by 100, to obtain percentages in the EPIC equation. |
| [CROPGRIDS v1.08](https://doi.org/10.6084/m9.figshare.22491997.v9) | Read 12 NetCDF files from Figshare file 44950942 in `cropgrids/`. Their 0.05° `croparea` variable gives physical area in hectares. The cover factor is weighted by the positive crop areas for these 12 crops. If their sum is zero, the fallback is 0.32. |
| [Overture Maps transportation](https://docs.overturemaps.org/blog/2026/12/16/release-notes/) | Release 2026-12-16.0, segment type, queried in `roadlib.py`. |
| [Harmonized field maps](https://source.coop/ftw/harmonized-field-data) and imagery | See Table S1 for sources and terms. URLs with `latest` and online image services can change. Preserve the exact source metadata and access dates for new runs. |

For soil-loss modeling run `python prepare_inputs.py --erosion`. The extra data include about 810 MB of soil rasters. The program supports resuming incomplete soil downloads. It requests selected CROPGRIDS archive members via HTTP byte ranges. If the file service cannot return ranges reliably, obtain `CROPGRIDSv1.08_NC_maps.zip` from the linked Figshare record and place the intact archive in `cropgrids/` before running the command again. The script checks the local archive against Figshare's file checksum. The soil and crop inputs require access to the external services or the corresponding local files. Original data vintages, particularly the moving SoilGrids `latest` path, cannot be inferred from matching dimensions alone.

## Running upstream stages

These are stage commands for an online reconstruction. Do not combine outputs from different mask rules or reuse cached results after changing any arguments. The current source order, access failures or changed image coverage may alter a fresh draw. Verify the number of candidate and accepted fields against the released tables before interpreting differences.

### Global census

~~~sh
python prepare_inputs.py
python job_census.py 2025 4
python job_wc.py 2025 1
python run_results.py fin_census,fin_country_se,fin_us,fin_grid,fin_mask
python job_natb.py points
python soil_groups_download.py
~~~

The second argument to `job_wc.py` sets idle minutes. For a completed census, wait until the last chunk is older than 20 seconds before starting this step. Compare chunk names and record counts in `census2025` and `census2025_wc` before analyzing results. The original division was 1,168 chunks of up to 24 row groups. Look for missing DEM values and unknown mask classes. In particular, do not assume that zero denotes cropland. Use the strict modes for the sensitivity analysis. The soil-group script requires `curl` and the completed `fin_census.pkl`.

### Matched field, erosion and road samples

~~~sh
python prepare_inputs.py --erosion
python job_turn.py 1
python job_road2.py 3
python job_rusle.py
python run_results.py fin_roads,road_geometry
python job_dem3.py 1
~~~

`job_turn.py` selects a single row group per chunk with NumPy seed 7. The number of final nonempty blocks may differ from the number of attempted draws. Inspect `turn2025.log` and `road2b.log`. `job_dem3.py` takes a monitoring window in hours and uses available US 3DEP tiles. Compare the resulting records against the study sample. The block weighting uses the actual number of row groups in each chunk. The more expensive erosion and path summaries require the empirical row model and local point grids.

### Parcel maps and photographs

~~~sh
python job_official.py fr,at,cz,sk,hr,si,it_1,de_th,de_by,de_he,de_sax,de_bw,pt,es,bg,pl,be_wal,lt,lv,ee,jp,ec_ro 110
python job_rowdir.py study
python job_usrows.py 330 2700 1800
python job_uscurve.py 700
python job_maxar.py 900 Brazil-Flooding-May24,Kahramanmaras-turkey-earthquake-23,Morocco-Earthquake-Sept-2023,southafrica-flooding22
python job_rowroad2.py 3
python run_results.py fin_valid,fin_borders,fin_usrows,fin_uscurve,us_survey_test
~~~

The `study` argument sets the released draw sizes for Austria and the Czech Republic (1,500 each) and the other 13 European or Japanese collections (1,200 each). US fields are handled separately. `job_usrows.py` takes the initial number of candidate row groups, the rectangular-survey draw and the irregular-division draw. `job_uscurve.py` uses the 700-field control sample, and separately selects 160 photographs from fields without a single row direction. `fin_ustest.py` additionally assumes the correct original chip indices and files.

### Later stages and remaining dependencies

`python run_results.py --list` displays the analysis tasks in dependency order. Use a comma-separated subset while rebuilding. The launcher rejects unknown job names and exits on the first failed child process. Check the per-job logs as some image services represent missing data in returned records. Do not interpret an exit code as a completeness test.

- **US compact fields.** `job_ussmp.py` reads the USDA parcel collection. `job_naip.py N` takes a draw size from those candidates. The separate compact subset used by `fin_rowmodel.py` comprised 230 accepted records, additional to the 3,593 US records with a single row direction in `rows_in_photographs.csv`. Its original input draw size and individual records are not in the distributed field tables. The count 230 is a filtered count and cannot be used as the original argument.
- **French validation.** `job_frman.py` expects the [Lonjou et al. data](https://doi.org/10.5281/zenodo.8316341) under `lonjou/x/paper_data` and `cal_fr_in.pkl` for the calibration-overlap check. `job_rows.py cal_fr_in.pkl cal_fr_out.pkl 6` measures directions for that calibration set. The original calibration identifiers and `val_france.pkl` for `fin_misc.py` are not in the archive. Use `france_rows_by_hand.csv` for checking the released angular errors. The overlap with the calibration set is unresolved.
- **Historical imagery.** Run `python job_steer.py 0 16`, `python hist_smp.py 1000`, and then `python job_hist.py KS 0 8` and `python job_hist3.py KS 7` for KS, MN, KY and PA. The original image service vintages may no longer be available. Follow with `python run_results.py fin_steer,fin_hist3`.
- **Soil and path models.** Once the row samples, `dem3.parquet`, complete turn arrays and rainfall, soil and crop inputs are present, run `python run_results.py fin_rowmodel,fin_erosion`. For the layout sample run `python job_path.py 240 15 2`, `python job_path2.py 240 15 6`, then `python run_results.py fin_path`. The two grid aggregation partitions execute in order with `python run_results.py p_factor_within_fields,p_factor_all_fields,p_factor_soil_groups,p_factor_results`.
- **Illustrations and additional sensitivity analyses.** Scene-specific inputs for the Austrian–Czech inset (including `scene_atcz.npz`, `scene_comp.npy`, `scene_dem.npz` and `scene_parcels.pkl`) and the exact original regional curved-row subsampling settings are unavailable. `job_eucurve.py` takes the counts without and with a single direction and the chip count. Do not substitute arbitrary values. Published figure source tables and finished figures are supplied separately.
- **Export.** Once the respective intermediates have been regenerated, use `python figures_main.py figures`, `python figures_supplement.py figures` and `python figure_data.py figures`. For field tables use `python field_tables.py field_data rows`, `python field_tables.py field_data time`, `python field_tables_blocks.py field_data roads` and `python field_tables_blocks.py field_data soil`. Keep new outputs in separate paths until cross-checked.


## Script index

### 1 Libraries

- `homelib.py`: Shared imports; range reads of Parquet files over the internet
- `tilelib.py`: Names and outlines of image tiles
- `censuslib.py`: Index of the global field map; slope from the elevation model; one file block to one table of fields
- `fieldgeom.py`: Area, centroid, long axis, elongation and edge direction of polygons
- `agglib.py`: Reading of the census files; country of a field
- `wclib.py`: Land-cover class at points
- `turnlib.py`: For a random sample of fields: soil loss (RUSLE P factor) and row length for 36 possible working directions of the SAME field,
- `roadlib.py`: Nearest road of every sampled hillslope field: its direction and distance (Overture Maps transportation, release 2026-12-16)
- `rusle.py`: Soil loss of the sampled hillslope fields as worked now, worked the other way, and worked in the best direction; and the extra field time
- `natborder.py`: Field direction on either side of every land border: distance of each hillslope cropland field to the nearest border line
- `borderlib.py`: Names of image tiles and helper functions for borders
- `officiallib.py`: Official parcel maps to the same table of fields
- `orthlib.py`: Services for aerial photographs
- `rowlib.py`: Direction of rows in a photograph
- `curvelib.py`: Local direction of rows against the local contour: finds rows that bend with the hill
- `maxarlib.py`: Row directions of hillslope fields in 0.3-0.6 m open satellite photos (Maxar Open Data Program) for countries without open aerial photos
- `naiplib.py`: Row directions of US fields from NAIP aerial photos (0.3-0.6 m, public domain) on the open Planetary Computer archive
- `ana.py`: Analysis functions shared by the notebook cells and the figure scripts
- `figstyle.py`: One look for every figure of the paper

### 2 Jobs that read the public data

- `country_grid.py`: Countries of Natural Earth on a grid of 0.02 degrees, with the list that gives the number of each country
- `job_census.py`: All fields of the global map, in 1168 parts
- `job_wc.py`: Land-cover class of all fields
- `job_turn.py`: Random blocks: support-practice factor and row length for 36 directions
- `job_road2.py`: Random blocks: nearest road, measured from the boundary of the field
- `job_natb.py`: Border lines; fields near borders
- `job_official.py`: Official parcel maps
- `job_ussmp.py`: random hillslope crop fields of the USDA crop sequence boundaries, slope from small windows of the elevation model (the file is not sorted by place)
- `job_rowdir.py`: Rows in photographs of official parcels
- `job_naip.py`: Rows in photographs of a sample of the United States with outlines from the crop sequence boundaries (compact fields; example in Fig. 4a)
- `job_maxar.py`: Rows in satellite photographs of Türkiye, Morocco, southern Brazil and South Africa
- `job_usrows.py`: Direction of rows in US hillslope fields drawn at random from the global map, read from NAIP photographs, with the state of each field
- `job_rowroad2.py`: Nearest road of photographed fields
- `job_uscurve.py`: Do rows curve with the contour in fields where no single row direction could be read? Local direction of rows against the local contour, American sample
- `job_maxcurve.py`: Do rows curve with the contour in the fields photographed by satellite? Southern Brazil, South Africa, Morocco, Turkiye
- `job_eucurve.py`: Do rows curve with the contour in the photographed fields of Europe and Japan? A sample of fields that gave no single direction, and of fields that did
- `job_curveex.py`: Photographs of Fig. S4e
- `job_rows.py`: Row detector on French parcels with recorded rows
- `job_frroad.py`: Nearest road of French parcels
- `job_dem3.py`: Is the weak pull of the slope a product of noise in the global elevation model? Repeat slope and aspect with the 10-m US elevation model (lidar based)
- `job_chips.py`: Photographs of Fig. 4a
- `job_rusle.py`: Collects the random blocks and adds rainfall, soil and crop factors
- `job_frman.py`: The detector against directions that Lonjou et al. drew by hand on French photographs, and the overlap of those parcels with the 685 used for calibration
- `job_steer.py`: Have rows left the edges of fields as satellite steering spread? The same American fields in photographs of 2010-2013 and of 2019 or later.
- `hist_smp.py`: Hillslope crop fields of four American states with open archives of photographs from before satellite steering
- `job_hist.py`: Rows of hillslope fields before satellite steering (1990s to 2004) and in 2019 or later, from the open photograph services of four American states; pixels of 1 m, same detector as in the main test
- `job_hist3.py`: Rows measured cell by cell against the local contour also in photographs in which one direction was read, so that both periods are treated alike
- `job_path.py`: One and the same drivable path for soil and time: straight rows in 36 directions, rows parallel to one contour line, and rows laid out anew below every grass strip.
- `job_path2.py`: Layouts along the contour in the fields of job_path.py: parallel to one contour line, to the strip above, and to the nearer of two strips. The length of a pass leaves out what its guide line does outside the field. From straight rows in 36 directions, rows parallel to one contour line, and rows laid out anew below every grass strip.
- `soil_groups_download.py`: World Reference Base classes at 250 m (SoilGrids): the tiles that hold hillslope cropland fields

### 3 Results

- `fin_census.py`: One pass over the whole census: world, region, country, slope and size tables, angle histogram, maps and robustness variants
- `fin_country_se.py`: Standard errors of the contour alignment of each country, clustered on cells of 1 degree
- `fin_us.py`: United States: land divided by the rectangular survey against land divided piece by piece
- `fin_valid.py`: The global field map against official parcel maps, in cells of 0.1 degree, and by field size and slope
- `fin_borders.py`: Field direction across every land border, at placebo lines, and across the former Iron Curtain with official parcel maps
- `fin_roads.py`: Field direction against the nearest road and against the slope: all numbers and curves with block-bootstrap intervals. Distances are from the edge of the field.
- `fin_rowmodel.py`: Which way rows run in fields of a given shape: angle between rows and long axis, positive towards the contour, from photographs, by part of the world
- `fin_erosion.py`: Soil loss of the world's hillslope cropland as it is worked now, at random, in the best straight direction and along the contour; field time of the change
- `fin_misc.py`: Row detector against the French register, rows against long sides, and a second elevation model against the global one
- `fin_usrows.py`: American rows read from photographs: compass directions, slope and survey
- `fin_grid.py`: The test of the American survey repeated with all fields of the global map, and in Canada, whose prairies were divided by a similar survey from 1871
- `fin_uscurve.py`: Contour rows that curve: how many American fields have them, and what they change in the comparison of surveyed and older states
- `fin_ustest.py`: The American survey test in classes of 15 degrees, for straight rows alone and with rows that curve along the contour (two sortings of 160 photographs)
- `us_survey_test.py`: Rows on the contour in surveyed and older American states, by the bearing of the slope; rows that curve along the contour are found by the automatic test alone
- `fin_curves.py`: Rows that curve with the contour in all photographed regions, and what counting them as fully protected would change in the soil results
- `fin_mask.py`: What the land-cover mask removes on slopes of 2 % and more, where alone land cover was looked up, and how much land lies flatter
- `fin_rowse.py`: Standard errors of the contour alignment of rows in each photographed region, clustered on map blocks or cells of 0.1 degree
- `road_geometry.py`: How much of the contrast beside roads is geometry: observed contrast minus that of fields blind to the hill, on the same bootstrap samples of blocks
- `row_grade.py`: Hillslope area whose fields would meet the American design limit for contour farming: row grade no more than half the slope and no more than 4 % (NRCS code 330, 2017)
- `fin_edge.py`: The two American ways of dividing land where they meet: hillslope fields on both sides of the border between states surveyed in squares and states divided by metes and bounds
- `fin_vmd.py`: Inside one state: the Virginia Military District of Ohio, sold by metes and bounds, against the surveyed land on its other sides (as in Libecap and Lueck 2011)
- `fin_steer.py`: The same fields in early and late photographs: have rows left the edges of fields, and have they turned to the contour, while satellite steering spread?
- `fin_hist3.py`: Have rows that follow the hill become fewer? Every field measured cell by cell against the local contour in both periods
- `fin_path.py`: Soil loss and field time on one and the same path: today's straight rows, rows parallel to one contour line, and rows laid out anew below every grass strip
- `p_factor_within_fields.py`: How much the bending of slopes inside a field lowers the protection by straight rows: per-field factor from about 30 points against the factor from one mean slope direction
- `p_factor_all_fields.py`: Support-practice factor of all hillslope fields
- `p_factor_soil_groups.py`: Hillslope cropland by World Reference Base soil group and country
- `p_factor_results.py`: Joins the two parts of the pass over all hillslope cropland fields: support-practice factor by country, quarter-degree cell and Reference Soil Group, and the alignment expected from the countries
- `check_paths.py`: Independent check of the passes: vector geometry (buffers of contour lines) instead of the distance raster of job_path2.py
- `check_paths2.py`: Straight rows along the long axis counted by the raster of job_path.py and by clipped lines, for the fields of check_paths.py
- `run_results.py`: Runs the scripts of part 3 in order

### 4 Figures and data

- `parts_map.py`: Parts of Figures 1 and 2: scene at the border of Austria and the Czech Republic, world map
- `parts_us.py`: Parts of Figure 5: map of the United States, survey sketch, Virginia Military District
- `parts_roads.py`: Part of Figure 6: road sketch; table of photographed fields beside roads
- `parts_passes.py`: Parts of Figure 8: field on a metric grid, passes, drawing of rows
- `figures_main.py`: Figures 1-8
- `figures_supplement.py`: Figures S1-S8
- `figure_data.py`: Data behind the figures and the 0.25-degree grid
- `field_tables.py`: Crop rows in photographs by field, as CSV files: `field_tables.py <folder> rows` (photographs) and `field_tables.py <folder> time` (early and late photographs)
- `field_tables_blocks.py`: Nearest road and modeled soil loss by field in the random blocks, as CSV files: `field_tables_blocks.py <folder> roads` and `field_tables_blocks.py <folder> soil`
