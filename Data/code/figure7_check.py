"""Check Figure 7 using the complete public field table and the two plot tables.

Input values in the public field table were rounded after model fitting.
The checks hold fitted row-direction distributions fixed. They therefore
cannot reproduce the joint photographic and block interval for present rows
in panel b. See fin_erosion.py for the original joint bootstrap.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


P_FIELDS = {
    "present rows": "P_present",
    "best straight direction": "P_best_straight",
    "random orientation": "P_random",
    "exact contour rows": "P_contour",
}


def check(data):
    source = data / "field_data" / "soil_loss_by_field.csv"
    if not source.exists():
        source = source.with_suffix(".csv.gz")
    tables = data / "figure_data"
    panel_a = pd.read_csv(tables / "Fig7a_FigS8a.csv")
    panel_a = panel_a[panel_a.correction_for_long_slopes.eq(0)]
    panel_b = pd.read_csv(tables / "Fig7b.csv")
    fields = ["block", "area_ha", "sampling_weight", "soil_loss_downslope_t_ha_yr",
              "slope_percent", "elongation", "P_present_long_slopes"] + list(P_FIELDS.values())
    f = pd.read_csv(source, usecols=fields)
    if not np.isfinite(f.to_numpy()).all() or (f.block < 0).any():
        raise ValueError("The soil-loss table has missing observations or block labels")
    weight = (f.area_ha * f.sampling_weight * f.soil_loss_downslope_t_ha_yr).values
    block = pd.factorize(f.block)[0]
    n = block.max() + 1
    if len(f) != 1126739 or n != 1120 or np.any(weight <= 0):
        raise ValueError("The release has changed. Check sample count and weights.")
    vectors, meta = [], []
    slope = f.slope_percent.to_numpy()
    for row in panel_a.itertuples(index=False):
        # All original slopes were <40. A value rounded up to 40 belongs
        # in the final class. Movement across interior cutoffs is possible.
        mask = (slope >= row.slope_from) & ((slope < row.slope_to) | (row.slope_to == 40))
        w = weight[mask]
        p = f[P_FIELDS[row.rows]].values[mask]
        vectors.append([np.bincount(block[mask], z, minlength=n) for z in (w * p, w)])
        meta.append(["a", row.rows, row.slope_from, row.slope_to, int(mask.sum()),
                     row.P, row.lower, row.upper, "block"])
    for row in panel_b.itertuples(index=False):
        p = f[P_FIELDS.get(row.rows, "P_contour")].values
        if row.rows not in P_FIELDS and row.rows != "exactly on the contour":
            raise ValueError("Unknown Figure 7b layout")
        den = weight * (1 - f.P_contour.to_numpy())
        vectors.append([np.bincount(block, z, minlength=n) for z in (weight * (1-p), den)])
        kind = {"present rows": "joint photograph and block",
                "exactly on the contour": "fixed reference"}.get(row.rows, "block")
        meta.append(["b", row.rows, None, None, len(f), row.realized_contour_protection,
                     row.lower, row.upper, kind])
    values = np.asarray(vectors)
    draws = np.random.default_rng(1).multinomial(n, np.ones(n)/n, size=1000)
    q = draws @ values.reshape(-1, n).T
    low, high = np.percentile(q[:, ::2] / q[:, 1::2], [2.5, 97.5], axis=0)
    out = pd.DataFrame(meta, columns=[
        "panel", "layout", "slope_from", "slope_to", "fields_from_rounded_slope",
        "figure_value", "figure_lower", "figure_upper", "figure_interval_type"])
    out["field_table_value"] = values[:, 0].sum(1) / values[:, 1].sum(1)
    out["field_table_lower_block_only"] = low
    out["field_table_upper_block_only"] = high
    out["absolute_difference"] = abs(out.field_table_value - out.figure_value)
    # Exclude all fields with rounded elongation <=1.50, including the
    # ambiguous boundary. Binning of the fitted row model is unchanged.
    checks = []
    for sample, keep in [
        ("all fields", np.ones(len(f), dtype=bool)),
        ("rounded elongation > 1.50", f.elongation.values > 1.5),
    ]:
        w = weight[keep]
        b = block[keep]
        for col in ("P_present", "P_present_long_slopes"):
            loss = w * f[col].values[keep]
            numer = np.bincount(b, w, minlength=n)
            denom = np.bincount(b, loss, minlength=n)
            lo, hi = np.percentile(100 * ((draws @ numer) / (draws @ denom) - 1),
                                    [2.5, 97.5])
            checks.append(dict(sample=sample, factor=col, fields=int(keep.sum()),
                               blocks=int(np.unique(b).size),
                               potential_loss_share_pct=100 * w.sum() / weight.sum(),
                               mean_P=loss.sum()/w.sum(),
                               overestimation_pct=100*(w.sum()/loss.sum()-1),
                               lower_pct_block_only=lo, upper_pct_block_only=hi))
    return out, pd.DataFrame(checks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    result, checks = check(args.data)
    args.out.mkdir(parents=True, exist_ok=True)
    result.to_csv(args.out / "Figure7_check.csv", index=False, float_format="%.9g")
    checks.to_csv(args.out / "Elongation_sensitivity.csv", index=False, float_format="%.9g")
    print("Maximum absolute point-estimate difference per panel, fractional units")
    print(result.groupby("panel").absolute_difference.max())
    print(result[result.panel.eq("b")].round(7).to_string(index=False))
    print("Overestimation from omitting field orientation, keeping the fitted row model fixed")
    print(checks.round(7).to_string(index=False))


if __name__ == "__main__":
    main()

