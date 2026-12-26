"""A sensitivity analysis of machine-pass estimates using the released CSVs.

Match Table 3 fields to the larger soil-loss file using rounding-compatible
coordinates and attributes.  The linked subsample uses the *same* model values
as Table 3.  Nonmatches do not establish why an observation was excluded.
This analysis does not reconstruct the original individual machine paths.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree


def link(data):
    cols = ["block", "lon", "lat", "area_ha", "slope_percent",
            "soil_loss_downslope_t_ha_yr"]
    path = data / "field_data/soil_loss_by_field.csv"
    if not path.exists():
        path = path.with_suffix(".csv.gz")
    erosion = pd.read_csv(path, usecols=cols)
    routes = pd.read_csv(data / "figure_data/Table3_fields.csv")
    if not routes.field_number.is_unique:
        raise ValueError("Repeated Table 3 field identifier")
    # Two coordinates: four and five decimal places, respectively.
    # Area, slope and potential soil loss: two and five decimal places.
    xy = ["lon", "lat"]
    r = routes[["ha", "slope_percent", "soil_loss_downslope_rows_t_per_ha"]].values
    e = erosion[cols[3:]].values
    index = cKDTree(erosion[xy].values)
    matches = index.query_ball_point(routes[xy].values, r=0.000055 + 1e-10, p=np.inf)
    result = []
    for i, candidates in enumerate(matches):
        good = [j for j in candidates if np.all(np.abs(e[j] - r[i]) <= 0.005005 + 1e-10)]
        if len(good) > 1:
            raise ValueError("Ambiguous match to a Table 3 field")
        result.append(good[0] if good else -1)
    sel = np.array(result)
    if len(np.unique(sel[sel >= 0])) != (sel >= 0).sum():
        raise ValueError("Multiple Table 3 fields assigned the same soil-loss record")
    routes["erosion_block"] = pd.array(erosion.block.reindex(sel), dtype="Int64")
    return routes


def estimates(f, resample):
    # Table 3 input factors are dimensionless. Erosion is aggregated using
    # weighted hectares times the downslope annual loss per hectare.
    a = f.sampling_weight.to_numpy() * f.ha.to_numpy()
    w = a * f.soil_loss_downslope_rows_t_per_ha.to_numpy()
    present = f.relative_loss_present_rows.to_numpy()
    time = f.relative_time_present_rows.to_numpy()
    results = []
    if resample:
        block = pd.factorize(f.erosion_block)[0]
        if (block < 0).any():
            raise ValueError("No resampling without a linked block")
        n = block.max() + 1
        draws = np.random.default_rng(5).multinomial(n, np.ones(n) / n, size=1000)

    def ratio(metric, num, den):
        row = dict(sample="linked subset" if resample else "all machine-pass fields",
                   fields=len(f), blocks=n if resample else None, metric=metric,
                   estimate_pct=100 * num.sum() / den.sum())
        if resample:
            x = draws @ np.bincount(block, weights=num, minlength=n)
            y = draws @ np.bincount(block, weights=den, minlength=n)
            row["lower_pct"], row["upper_pct"] = np.percentile(100 * x / y, [2.5, 97.5])
        results.append(row)

    for name in ["one_contour", "each_strip", "exact_contour", "exact_contour_with_strips"]:
        after = f["relative_loss_" + name].to_numpy()
        ratio("reduction_" + name, w * (present - after), w * present)
    for name in ["one_contour", "each_strip"]:
        after = f["relative_time_" + name].to_numpy()
        ratio("extra_time_" + name, a * (after - time), a * time)
    ratio("area_in_strips", a * f.share_of_strips.to_numpy(), a)
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=Path(__file__).resolve().parents[1])
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    f = link(args.data)
    valid = f.erosion_block.notna()
    result = pd.DataFrame(estimates(f, False) + estimates(f[valid], True))
    result["blocks"] = result.blocks.astype("Int64")
    args.out.mkdir(exist_ok=True, parents=True)
    f[["field_number", "erosion_block"]].to_csv(args.out / "Table3_linkage.csv", index=False)
    result.round(6).to_csv(args.out / "Table3_sensitivity.csv", index=False)
    print(f"Linked {valid.sum()} of {len(f)} fields, {f.erosion_block.nunique()} blocks.")
    print(result.round(5).to_string(index=False))


if __name__ == "__main__":
    main()

