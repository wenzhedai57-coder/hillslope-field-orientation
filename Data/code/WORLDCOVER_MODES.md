# WorldCover processing choices

## Recalculate the sensitivity tables in this release

Use the full data release. Run `python worldcover_summary.py` from Data/code to re-estimate results from the published field tables and pixel samples. See [the sensitivity documentation](../worldcover/README.md) for the optional online query and the interval definitions. These computations condition on fields already present in the release.

## Select a mode for new work from the raw inputs

The original code directory keeps the historical masks for reproducibility. The following commands create separate code directories. Choose the mode you want to run and a new output path outside the source directory.

```text
python worldcover_mode.py legacy ../run_legacy
python worldcover_mode.py overview40 ../run_overview40
python worldcover_mode.py native40 ../run_native40
```

| Mode | WorldCover layer | Eligibility in analyses using the cropland screen |
|---|---|---|
| legacy | Second overview, 9,000 × 9,000 | Preserves the study's branch-specific rules below |
| overview40 | Second overview, 9,000 × 9,000 | Only class 40 |
| native40 | Original grid, 36,000 × 36,000 | Only class 40 |

**Historical rules.** The original lookup could leave a zero when no class was returned. Some analyses also substituted zeros for absent masks or unmatched coordinates. The census, road and layout filters allowed zero and 40. The erosion and within-field analyses admitted zeros only when fewer than 95% of records had a positive class. The US row and historical-image sampling routines required 40. A zero does not establish that a field was cropped. The explicit no-mask comparison is a separate control. The original auxiliary area tabulation includes sub-2% slopes without screening.

**Strict rules.** The generator reads known source files, changes the selection expressions for the census, erosion, roads, regional comparisons and layout runs, and substitutes a windowed reader for direct lookups. Changes in the expected legacy statements cause the generator to stop. The original files and prior results stay in place. The general code-only source copy excludes analysis caches, results and the initial block check, which expects the original overview reader. Inspect worldcover_mode.txt to confirm the selected mode.

Start from the generated directory, prepare source inputs there and run the full census before the land-cover step. Follow the input instructions in README.md. Do not mix masks, candidate draws, photograph matches, row-direction models, road caches, turn tables or layout files between modes. Input products independent of land cover can be shared if the census record order, versions and contents are identical. These changes affect the field-centroid workflow. They do not modify unrelated source layers or the independent photographic references in the original analysis.

For the two strict modes, run the following commands **after the census has completed**.

```text
python job_wc.py 2025
python job_wc.py 2025 --verify
```

The strict mask job is a single pass over the census files present. It covers valid slopes of at least 2% using the archived slope values, with 65,000 and larger integer codes reserved for no data. Lower slopes and unknown slopes are outside the strict screen. Strict area counts should therefore not be used as the original unmasked descriptive total for land below 2%. The explicit no-mask comparison remains available.

The strict job writes worldcover_counts_2025.csv with chunk counts, observed zero codes among queried points, and SHA-256 digests of the input and output arrays. Rerun the verification command before downstream processing. Missing tile or mask files, unreadable tiles, invalid arrays and mismatched files or checksums cause errors. A zero-valued pixel is recorded and excluded. Unmatched joins are also ineligible. The manifest verifies the chunks supplied to the job. It cannot detect candidates that were never obtained from the upstream census. Validate the upstream inventory separately.

A changed selection can change the photographs drawn. Manual labels in the study archive apply only to their original images. Keep those labels tied to the original identifiers and arrange a new independent manual assessment if images change.

## Tests

From the original code directory run `python test_worldcover_mode.py -v`. Set the environment variable WC_ONLINE_TEST to 1 to add a public raster read at two released US coordinates. Tests cover mode isolation, source transformation, missing and invalid masks, simulated tile-read failure, checksum integrity, zero-class exclusion, and optional live pixel agreement. They do not execute a full global census.
