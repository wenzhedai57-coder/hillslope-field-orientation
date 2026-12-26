# Sensitivity of the released samples to the WorldCover screen

These tables compare land-cover filters on records already present in the released United States, field-layout, erosion and road samples. The four tables overlap. The analysis cannot recover excluded candidates or the original missing-tile log. In particular, it does not rebuild the census of 27 million fields. All checks condition on the published geometry, values of P, row classifications and sampling weights.

## Inputs and attribution

The class values come from [ESA WorldCover 10 m 2021 v200, Zanaga et al. (2022)](https://doi.org/10.5281/zenodo.7254221), available through the [ESA WorldCover data service](https://esa-worldcover.org/en/data-access) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The supplied products report pixel samples, classifications of coordinate neighborhoods, and statistical summaries derived from that layer.

The input products have 36,000 pixels per axis in a three-degree tile. The original processing reads the second embedded overview (GDAL overview index 1), containing 9,000 pixels per axis. Its pixel spacing is four times the native spacing along each axis. The analysis reads both grids directly from the same 633 public GeoTIFFs, without an additional interpolation. The containing pixel is obtained by dividing the positive offsets from the upper left corner by the angular pixel size and truncating, as in the field pipeline. A fresh query returned no unresolved tile reads or zero-valued centre pixels in these four tables. Historical lookup failures cannot be inferred from the fresh reads.

## Reproduction

Use the complete data release. The smaller journal supplement omits the field-level tables. From the Data/code directory, run the following commands.

```text
python worldcover_summary.py
python worldcover_check.py --workers 8
python worldcover_summary.py
```

The first command recomputes the estimates offline using the distributed masks. The second downloads the required byte ranges from ESA WorldCover and rebuilds the masks. A full run transferred about 1.9 GB. The third recomputes the estimates after the new reads. The default cache retains the four output flags per record by geographic tile, keyed by the released coordinates and their rounding precision. To refresh all remote reads, point --cache to a new empty directory. Both scripts accept --data for the input Data directory and --out for the worldcover output directory. The first script in the sequence needs NumPy, pandas, SciPy and requests. The tested versions were 2.4.6, 3.0.3, 1.17.1 and 2.34.2, respectively.

## Files

| Prefix | Table in Data | Rows | Decimals in lon and lat |
|---|---|---:|---:|
| US | field_data/united_states_rows.csv | 4,500 | 5 |
| paths | figure_data/Table3_fields.csv | 3,465 | 5 |
| soil | field_data/soil_loss_by_field.csv | 1,126,739 | 4 |
| roads | field_data/fields_and_roads.csv | 756,750 | 4 |

- Each compressed file ending in _mask.csv.gz uses exactly the row order of its source. The summary script also supports gzip-compressed source CSVs. The coordinate_checksums.csv file gives the row counts and SHA-256 of adjacent longitude and latitude pairs as little-endian 64-bit floats in row order.
- The two centre class codes are overview and native. Cropland is code 40. The two columns ending in _stable40 indicate that every tested cell in the rounding neighborhood has code 40 at that resolution. For each coordinate we examined the centre and both ends of the interval extending half the last decimal unit on each axis (plus a numerical tolerance of 10⁻¹² degrees), in all nine combinations. This covers every pixel in the box at the two stated precisions. Points at tile seams are conservatively excluded from the stable screen. These tests address coordinate rounding only.
- class_pairs.csv cross-tabulates centre class codes at both resolutions. mask_coverage.csv gives retained counts and fractions. The area fraction uses sampling weights in the erosion and layout samples and the reported field area alone in the US and road samples. The potential loss fraction applies only to the erosion and layout samples and also weights by loss per hectare under downslope cultivation.
- mask_estimates.csv reports point estimates, percentile limits (lower and upper) and paired differences from the released-sample estimates (change, change_lower and change_upper). All shares and relative changes use a unit scale. Multiply by 100 to express them as percentages, and multiply differences in shares by 100 to express percentage points. The n column counts the rows entering each statistic, which can be smaller than the retained sample.
- path_blocks.csv records links to the erosion table and the reconstructed bootstrap clusters used for the layout analysis. It preserves the original field_number and flags inferred assignments separately.

## Screens

| Value of screen | Records retained |
|---|---|
| released | All rows in the corresponding released table |
| overview40 | Class 40 at the released coordinate on the second overview |
| native40 | Class 40 at the released coordinate on the native grid |
| both40 | Class 40 at the released coordinate on both grids |
| stable_both40 | Class 40 throughout the rounding box on both grids, excluding seams |
| matched_blocks_only | Only layout records with a direct unique match to the erosion table, with no additional land-cover screen |

Rounding alone can alter the centre pixel. Original filters also handled unavailable land cover differently between analyses. A mismatch at a published coordinate is not an estimate of the classification error of WorldCover or of the original procedure. These diagnostics cannot quantify which additional records would have entered a new candidate sample under a different screen.

## Statistics

- In the US table, survey and irregular name the two land divisions. Suffixes 0, 1 and 2 indicate fall-line angles of [0, 15), [15, 30) and [30, 45] degrees to the nearest cardinal direction. Shares use classified fields. The contrast difference subtracts the irregular group's first-minus-last contrast from the rectangular-survey group's contrast. Its n counts classified fields in those four cells. Classifiable is the share of all retained fields with a reported outcome.
- In the road table, within500 measures parallel or perpendicular alignment within 15 degrees for distances less than 500 m. The adjacent metrics count fields within 15 degrees of the contour where road distance is less than 30 m. Low and high refer to road angles below 15 or at least 30 degrees to the nearer of the contour and fall line.
- In the erosion table, sample_A and sample_lt30 use area times sampling weight for fields whose reported elongation is at least 1.5. These diagnostics use rounded field axes in the erosion sample. They cannot replace the full census. Other erosion estimates use sampling weight times area times downslope erosion per hectare. Overestimation uses the current modeled loss as denominator. Protection compares a layout’s reduction from downslope erosion to the reduction achievable by exact contour rows.
- Layout reductions use current rows without strips as the baseline. Time changes use the same baseline and area times sampling weight. Time per retained cropped hectare divides the relative total time of the grass-strip layout by the cropped-area fraction before subtracting one.

Whole blocks were resampled with replacement using NumPy's default random generator and multinomial counts, with 2,000 draws for the US comparison (seed 5), and 1,000 each for layouts (seed 5), roads (seed 2026) and erosion (seed 1). The same draws are used for the reference and each screen. The intervals are the 2.5th and 97.5th percentiles. These intervals condition on the released row-direction model. They do not include a second round of resampling the photographs.

## Layout block reconstruction

The path table omits the original block identifier. A direct link requires a unique erosion record within 0.000055 degrees on each axis and agreement within 0.005005 units on area, slope and downslope erosion per hectare, accounting for both tables' reported precision. This gives 3,402 links. For the other 63 records, erosion_block is blank. These fields were spread among blocks represented in the erosion sample, with different land-cover inclusion rules in the layout and erosion pipelines.

The bootstrap_block column reconstructs block membership by using the source ordering in job_path.py. Its field_number indexes the concatenated block files. Each sampled block has one within-block sampling weight. Within each uninterrupted run of equal released weights in field-number order, a missing label is propagated from the nearest matched record in each available direction. The procedure rejects conflicting labels or unanchored runs. All 240 reconstructed clusters were ordered, had at least one direct link and contained at most 15 fields. The four modeled reduction estimates for the single contour, each strip and the two exact-contour scenarios reproduced the eight corresponding confidence limits in FigS8b.csv to five decimal places. The matched_blocks_only check excludes the 63 inferred assignments. The inferred labels are analytical reconstructions, not original identifiers.
