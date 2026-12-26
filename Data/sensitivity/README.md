# Sensitivity analyses for the released field tables

Use the complete [v1.1.0 release](https://github.com/wenzhedai57-coder/hillslope-field-orientation/releases/tag/v1.1.0) and the [environment instructions](../code/README.md). Run commands in `Data/code`.

## Recalculation from the archived tables

Run `python reproduce_release.py` without network access. The script creates a separate verification directory. It checks the photo linkage, machine-pass sample and erosion estimates, plots Figure 7 and recomputes the conditional land-cover comparisons using the archived pixel lookups. See [the mask documentation](../worldcover/README.md) for the four samples, including the uncertainty in rounded coordinates, and [the strict modes](../code/WORLDCOVER_MODES.md) for changing the upstream filter.

- `Figure7_check.csv` compares the plotted values with estimates from the rounded field tables. Panel a reports the dimensionless support-practice factor by slope class (percent slope). Panel b reports the fraction of potential contour protection realized by each layout. The comparison uses the same fields in each layout. Block-only intervals condition on the estimated distribution of row directions. The original intervals can include uncertainty in that distribution.
- `Elongation_sensitivity.csv` repeats the soil-loss calculation with the fitted model held fixed. Requiring rounded elongation strictly greater than 1.50 excludes both compact fields and fields at the rounded boundary. The excess in percent is 100 times the difference between the reciprocal of the potential-loss-weighted mean P and one.
- `../figure_data/Table3_linkage.csv` and `Table3_sensitivity.csv` document the direct matches to erosion blocks and the estimates in the linked subset. Of 3,465 fields, 3,402 were matched directly. All 240 blocks are represented. Inferred memberships for the other 63 records in the separate WorldCover analysis are flagged. The point estimates for the full sample do not require block assignment.

## Two-way comparison of cropland screens in Table S7

To repeat the upstream experiment, work in a fresh copy. Run `python prepare_inputs.py` followed by `python paired_cells.py` with internet access. The second command reads [Fields of The World](https://source.coop/ftw/global-data-2e) 2025 polygon row groups, [Copernicus GLO-30](https://registry.opendata.aws/copernicus-dem/) and [ESA WorldCover v200](https://doi.org/10.5281/zenodo.7254221). It caches intermediate arrays in `cell_cache` and replaces `../sensitivity/paired_cells.csv` on completion.

Each row of `paired_cells.csv` represents a 0.25° cell centered at lon, lat (degrees, WGS 84). For each of 12 reference locations in the script we selected the densest mapped hillslope cell within 2° in both coordinates, with its center more than 0.5° from a nominal UTM zone boundary. The cells were selected to check changes in membership in both directions. They do not provide a global misclassification rate.

- `groups` counts intersecting source row groups. `candidates` counts fields passing the area, geometry and slope tests (3% inclusive to 40% exclusive) before land-cover screening. `archived_n` is the original grid count.
- `unknown_coarse` and `unknown_native` count code 0 at the centroid on the respective grids. `lost` and `gained` count departures and entries when moving from class 40 in the second overview to class 40 at native resolution.
- The prefixes `overview_or_zero`, `overview` and `native` correspond to classes 40 or 0 in the second overview, class 40 in that overview and class 40 at native resolution. The suffixes `n` and `ha` give counts and hectares. The `axis` subset has elongation of at least 1.50 after rounding to two decimals.
- For each screen, pool A (mean cosine of twice the angular deviation) and within30 (area fraction below 30°) using its own `axis_ha` weights. There were 81,256 candidates and no unresolved pixels in these cells. The overview reproduced all 12 archived counts. Native screening removed 1,396 and added 1,848 fields. These local results cannot recover historical lookup failures in the original global run.
