Data of "Global orientation of hillslope fields relative to the contour: influence of land surveys and roads and effects on soil erosion"
Author: Wenzhe Dai, Universiti Teknologi Malaysia
Version 1.1.0. Use the full GitHub release to reproduce field-level estimates.
Run python reproduce_release.py from Data/code for offline checks.

orientation_and_P_factor_0p25deg.csv
  One row for each cell of 0.25 degrees with fields on slopes of 3-40% (ESA WorldCover 2021 v200, second overview, with code 0 retained where unresolved).
  lat, lon                    center of the cell (WGS 84)
  hillslope_fields            number of all hillslope cropland fields of the global field map
  hillslope_cropland_ha       their area
  P_present_rows              area-weighted support-practice factor of the RUSLE for the present row directions, without the correction for long slopes
  P0_contour_rows             area-weighted value for rows exactly on the contour
  fields_with_clear_axis      number of fields with an elongation of at least 1.5
  area_with_clear_axis_ha     their area
  A                           contour alignment index: area-weighted mean of cos 2*theta (1: along the contour, 0: random orientation, -1: along the fall line)
  share_theta_below_30        share of the area with an angle of less than 30 degrees between field and contour
  share_theta_above_60        share of the area with an angle of more than 60 degrees
  Values of cells with little hillslope cropland are uncertain; Figs. 2 and S7 show cells above the limits given in their captions.
  Empty values: no field with a clear long axis, or no cropland field, in the cell.

field_data
  Data by field. Row directions, long axes, slopes and distances to roads were measured in photographs and maps.
  Soil loss and the support-practice factor in soil_loss_by_field.csv are results of the RUSLE, not measurements.
  Section and text numbers refer to the paper and its Supplementary Material.
  Azimuths are in degrees clockwise from north: 0-360 for the fall line (downslope), 0-180 for long axes, rows and roads.
  Angle between a line and the contour = 90 - |((azimuth of the line - azimuth of the fall line + 90) mod 180) - 90|.
  lon and lat give the center of the field (WGS 84); slope_percent is the slope gradient from the 30 m elevation model.

  rows_in_photographs.csv (26,700 fields in 20 regions; Section 2.3, Text S2)
    row_azimuth                 direction of the crop rows detected in the photograph
    clarity                     share of the weight of local orientations within 8 degrees of the maximum
    row_direction_accepted      1 if clarity exceeds 0.5; only these directions are used in the paper
    15,672 fields have an accepted direction and an elongation of at least 1.5.

  united_states_rows.csv (4500 fields; Section 2.4, Text S3)
    land_division               rectangular survey or irregular division
    block                       block of the global map from which the field was drawn (unit of the bootstrap)
    curved_rows_along_contour   1 if the automatic test found rows that curve along the contour, 0 if the rows have a single direction, empty if the rows were not legible
    worked_on_contour           1 if rows are within 15 degrees of the contour or curve along it, 0 if not, empty if the rows were not legible

  france_rows_by_hand.csv (1069 parcels; Text S2)
    row_azimuth_by_hand         rows digitized by Lonjou et al. (2023), https://doi.org/10.5281/zenodo.8316341
    row_azimuth_detected        direction found by the method of this study

  united_states_early_and_late.csv (4500 fields, photographs of 2010-2013 and 2019-2025; Text S3)
  four_states_early_and_late.csv (4000 fields, photographs of 1991-2004 and 2017-2024; Text S3)
    early_..., late_...         year, row direction (empty if none was accepted) and curved rows in the two periods
    curved rows                 1: yes, 0: no; empty: rows not legible (United States) or field not compared (four states, 3033 fields compared)
    long_side_azimuth           direction of the long side of the field

  fields_and_roads.csv (756,750 fields within 1000 m of a road, elongation of at least 1.5; Section 2.5, Text S4)
    block                       sampled block of the global map (unit of the bootstrap)
    distance_to_road_m          from the boundary of the field to the nearest road or track
    road_azimuth                direction of this road

  soil_loss_by_field.csv (modeled with the RUSLE; 1,126,739 fields in 1120 blocks; Section 2.6, Text S5)
    sampling_weight             number of blocks of the global map represented by the sampled block
    slope_length_m              slope length within the field
    soil_loss_downslope_t_ha_yr modeled soil loss for rows along the fall line (product of R, K, L, S and C)
    P_present, P_random, P_long_axis, P_best_straight, P_contour
                                support-practice factor for present rows, random orientation, rows along the long axis, the best straight direction and rows exactly on the contour
    P_present_long_slopes, P_contour_long_slopes
                                the same with the correction for long slopes (Eq. 6)
    Weight for means over soil loss: area_ha x sampling_weight x soil_loss_downslope_t_ha_yr.
    The file has more rows than a spreadsheet program can open (1,048,576); use R, Python or a GIS.

  The 3465 fields in which machine passes were laid out are listed in figure_data/Table3_fields.csv (modeled soil loss and field time).
  Sources and licenses of the field map, parcel maps, photographs, elevation models and roads are listed in Table S1 (Supplementary_Tables.xlsx).

figure_data
  Data behind the figures, including the data for multiple panels where indicated; list_of_files.csv describes the files.
  Shares are given as fractions unless the column name says otherwise; lower and upper are the limits of 95% confidence intervals.
  Figs. S2a and S2e are based on Table S4, Fig. S5 on Table S6 and Fig. S7 on orientation_and_P_factor_0p25deg.csv.
  Fig. 1a is a drawing. The photographs in Figs. 1b, 4a and S4e come from the services named in the captions and in Table S1;
  Fig4a.csv and FigS4e.csv give the position of the fields shown.

code
  Python code of the analysis and the figures; see README.md in the folder.
  us_curve_sortings.csv contains the visual sortings of photographs described in Text S2.

sensitivity
  paired_cells.csv contains the two-way comparison of 12 selected cells for Table S7.
  Figure7_check.csv and Elongation_sensitivity.csv compare the plotted results with the released erosion records.
  See sensitivity/README.md for filters, exact units and examples.

worldcover
  Pixel lookups, counts, conditional estimates and block reconstruction for Table S8.
  See worldcover/README.md. Original land-cover flags were not archived.

Values by country and Reference Soil Group appear in Tables S2 and S3 (Supplementary_Tables.xlsx).
Table S2 has 6,755 fewer fields than the grid (4,769 fewer with clear axes). The country
pipeline excludes unassigned country codes. These differences are not additional field rows.
The two US photographic comparisons use different denominators. Fig. 5a uses 3,593
single-direction fields. Fig. 5b includes 179 more fields with curved contour rows.
US soil-loss calibration also used 230 compact USDA fields (Table S1) for which the
original individual photographic records are not part of the archive.
