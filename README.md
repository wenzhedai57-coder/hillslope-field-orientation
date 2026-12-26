# Hillslope field orientation and soil erosion

Data and Python code for *Global orientation of hillslope fields relative to the contour: influence of land surveys and roads and effects on soil erosion* by Wenzhe Dai, Universiti Teknologi Malaysia.

The data describe the direction of fields and crop rows relative to the local contour. They include measurements from maps and photographs, comparisons with nearby roads, and estimates of soil loss from the Revised Universal Soil Loss Equation (RUSLE). Soil loss values are model estimates.

## Where to start

| File or directory | Contents |
| --- | --- |
| [Data dictionary](Data/README.txt) | Column definitions, units, angle conventions, weighting and missing values |
| [0.25° grid](Data/orientation_and_P_factor_0p25deg.csv) | 72,670 cells with field counts, area, contour alignment and support-practice factors |
| [Field records](Data/field_data/) | Seven tables covering crop rows, historical photographs, proximity to roads and modeled soil loss |
| [Figure and table data](Data/figure_data/list_of_files.csv) | Index of 40 source tables with descriptions and row counts |
| [Supplementary Tables S1–S8](Supplementary_Tables.xlsx) | Input sources, country and soil group summaries, border comparisons, crop row measurements and land-cover sensitivity |
| [Analysis code](Data/code/README.md) | Python environment, data retrieval, processing order and figure scripts |
| [Two-way mask and erosion checks](Data/sensitivity/README.md) | 12 selected grid cells, Figure 7 and layout comparisons |
| [WorldCover lookup tables](Data/worldcover/README.md) | Four overlapping field samples and conditional block-bootstrap estimates |

## Reproduce the estimates

For the full set of tables download **Hillslope_field_orientation_v1.1.0.zip** from the [release page](https://github.com/wenzhedai57-coder/hillslope-field-orientation/releases/tag/v1.1.0) or clone this repository. Set up the [Python environment](Data/code/README.md) and run `python reproduce_release.py` from `Data/code`. This offline check recalculates key results from the derived tables. It writes a separate directory with the comparison tables, logs and Figure 7.

Version 1.1.0 uses a common sample for Figure 7 and documents the linked subset for Table 3. It adds a linkage between the two rounds of manual ratings and the US sample. The raw-input example covers one Austrian block. The two-way land-cover experiment reprocesses candidates in 12 selected cells. A separate check uses 633 WorldCover tiles to rescreen the released coordinates. These tests cannot recover historical missing values or reproduce all original choices for the global inventory. See the [upstream instructions and limitations](Data/code/README.md) for details.

## Reading the data

The field coordinates are in WGS 84. The file `fields_and_roads.csv` contains 756,750 fields. The soil loss table contains 1,126,739 fields, more than a single Excel sheet can display. The repository stores this table as a gzip-compressed CSV. The [version 1.1.0 download](https://github.com/wenzhedai57-coder/hillslope-field-orientation/releases/tag/v1.1.0) also provides the original CSV in a single ZIP with the other study files.

To read the soil loss table in batches from the repository root or the extracted data ZIP, use Python with pandas.

```python
from pathlib import Path

import pandas as pd

path = Path("Data/field_data/soil_loss_by_field.csv")
if not path.exists():
    path = path.with_suffix(".csv.gz")

rows = sum(len(batch) for batch in pd.read_csv(path, chunksize=100_000))
print(rows)  # 1126739
```

The [SHA256SUMS](SHA256SUMS) file covers the 178 study files as stored in this repository. The release ZIP includes a separate checksum list for the original files. The uncompressed soil loss CSV has SHA-256 digest `c27f173bd06dc44c44a5ca3dfadb632982fe4fdf3fa2401f7bffb2a02f62a27f`.

## Sources and reuse

See Table S1 in the [supplementary workbook](Supplementary_Tables.xlsx) for input providers, links and source licenses. The upstream scripts access external imagery, maps and model inputs. Some historical caches and individual calibration records are unavailable. The analysis tables do not include the original photographs.

The global field map is from [Fields of The World](https://source.coop/ftw/global-data-2e). The French reference directions are from [Lonjou et al. (2023)](https://doi.org/10.5281/zenodo.8316341). Both sources are credited under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

Road measurements use the [Overture Maps Foundation transportation theme](https://docs.overturemaps.org/attribution/#transportation), release 2026-12-16.0, including data from © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright) and TomTom. The source database is available under the [Open Database License](https://opendatacommons.org/licenses/odbl/1-0/).
