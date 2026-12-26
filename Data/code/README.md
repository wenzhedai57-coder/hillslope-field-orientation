# Code of "Global orientation of hillslope fields relative to the contour: influence of land surveys and roads and effects on soil erosion"

Python 3.13.18; packages in `requirements.txt`. All scripts are run from this folder. They read the public data over the internet and keep intermediate files in subfolders of this folder (about 12 GB). The complete calculation takes about ten hours on two processor cores, most of it for reading elevation tiles.

Order: `country_grid.py`, `job_census.py 2025 4` (all fields), `job_wc.py 2025 60` (land cover), `job_turn.py 1` and `job_road2.py 3` (random blocks: soil loss and roads), the other jobs of part 2 for parcel maps and photographs, `soil_groups_download.py`, `run_results.py`, then `figures_main.py <folder>`, `figures_supplement.py <folder>` and `figure_data.py <folder>`. Three groups of jobs need results of part 3 first: the early and late photographs (`job_steer.py 0 16`, `hist_smp.py 1000`, `job_hist.py KS 0 8` and `job_hist3.py KS 7`, and the same for MN, KY and PA), the rows digitized by hand in France (`job_frman.py`), and the machine passes (`job_path.py 240 15 2` and `job_path2.py 240 15 6`). Afterwards `run_results.py` is run again for the steps that use them, for example `run_results.py fin_path`.

`us_curve_sortings.csv` contains the two visual sortings of 160 photographs described in Text S2, and `us_curve_eye.json` the first of them in the form read by `fin_ustest.py`. `road_explore.txt` and `road_r4_explore.txt` list the first of the random blocks.

## 1 Libraries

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

## 2 Jobs that read the public data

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

## 3 Results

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
- `fin_path.py`: Soil loss and field time on one and the same path: today's straight rows, the best straight rows, rows parallel to one contour line, and rows laid out anew below every grass strip
- `p_factor_within_fields.py`: How much the bending of slopes inside a field lowers the protection by straight rows: per-field factor from about 30 points against the factor from one mean slope direction
- `p_factor_all_fields.py`: Support-practice factor of all hillslope fields
- `p_factor_soil_groups.py`: Hillslope cropland by World Reference Base soil group and country
- `p_factor_results.py`: Joins the two parts of the pass over all hillslope cropland fields: support-practice factor by country, quarter-degree cell and Reference Soil Group, and the alignment expected from the countries
- `check_paths.py`: Independent check of the passes: vector geometry (buffers of contour lines) instead of the distance raster of job_path2.py
- `check_paths2.py`: Straight rows along the long axis counted by the raster of job_path.py and by clipped lines, for the fields of check_paths.py
- `run_results.py`: Runs the scripts of part 3 in order

## 4 Figures and data

- `parts_map.py`: Parts of Figures 1 and 2: scene at the border of Austria and the Czech Republic, world map
- `parts_us.py`: Parts of Figure 5: map of the United States, survey sketch, Virginia Military District
- `parts_roads.py`: Part of Figure 6: road sketch; table of photographed fields beside roads
- `parts_passes.py`: Parts of Figure 8: field on a metric grid, passes, drawing of rows
- `figures_main.py`: Figures 1-8
- `figures_supplement.py`: Figures S1-S8
- `figure_data.py`: Data behind the figures and the 0.25-degree grid
- `field_tables.py`: Crop rows in photographs by field, as CSV files: `field_tables.py <folder> rows` (photographs) and `field_tables.py <folder> time` (early and late photographs)
- `field_tables_blocks.py`: Nearest road and modeled soil loss by field in the random blocks, as CSV files: `field_tables_blocks.py <folder> roads` and `field_tables_blocks.py <folder> soil`
