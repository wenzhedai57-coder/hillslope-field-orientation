"""Recover the link from the two rating rounds to the released US table.

The row order, block labels and published coordinates must remain as released.
This reconstructs positions in the analysis. It does not authenticate the
photographs, dates or the identity of the rater.
"""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd

BASE=Path(__file__).resolve().parent
READ_SAMPLE=700


def link(path, search=False):
    u=pd.read_csv(path)
    a=pd.read_csv(BASE/"us_curve_sortings.csv")
    eye=json.loads((BASE/"us_curve_eye.json").read_text("utf8"))
    valid={"curved along the contour","unclear","not"}
    if sorted(a.number.tolist())!=list(range(1,161)) or not a.number.is_monotonic_increasing:
        raise ValueError("Unexpected rating row order")
    if not set(a.first_sorting).union(a.second_sorting)<=valid: raise ValueError("Unknown category")
    if len(u)!=4500 or u.row_azimuth.notna().sum()!=3593 or not (u.row_azimuth.notna()==(u.clarity>.5)).all():
        raise ValueError("Unexpected row order or classification in the US table")
    if ((u.lon%1==0)|(u.lat%1==0)).any():
        raise ValueError("Rounded coordinates may be on a tile edge")
    ok=u.row_azimuth.notna().to_numpy()
    tiles=(np.floor(u.lat)*1000+np.floor(u.lon)).to_numpy()
    order=np.lexsort((np.arange(len(u)),tiles))
    # job_uscurve.py samples from fields with a single row direction before
    # sorting both subsets by tile and by original record number.
    control=np.random.RandomState(5).permutation(np.flatnonzero(ok))
    # The visual check drew 160 fields without a single row direction.
    positions=np.sort(np.random.RandomState(1).choice((~ok).sum(),160,replace=False))
    yes=a.first_sorting.to_numpy()=="curved along the contour"
    maybe=a.first_sorting.to_numpy()=="unclear"
    def mapping(n):
        keep=~ok
        keep[control[:n]]=True
        sorted_rows=order[keep[order]]
        chips=np.flatnonzero(~ok[sorted_rows])[positions]
        return chips,sorted_rows[chips]
    def matches(n):
        chips,_=mapping(n)
        return (chips[yes].tolist()==sorted(eye["yes"]) and
                chips[maybe].tolist()==sorted(eye["maybe"]))
    if search:
        matches_n=[n for n in range(80,len(control)+1) if matches(n)]
        if matches_n!=[READ_SAMPLE]: raise ValueError(f"Unexpected matching parameters: {matches_n}")
        print("Unique control size matching first-round photo IDs:",matches_n)
    if not matches(READ_SAMPLE):raise ValueError("Published first-round IDs do not match")
    chips,field=mapping(READ_SAMPLE)
    auto=u.curved_rows_along_contour.iloc[field].fillna(0).to_numpy().astype(int)
    r2=(a.second_sorting.to_numpy()=="curved along the contour")
    counts=[auto.sum(),auto[yes].sum(),auto[r2].sum()]
    if counts!=[34,30,28]: raise ValueError(f"Check automatic detections and agreements {counts}")
    a["chip_index_zero_based"]=chips
    a["us_table_row_one_based"]=field+1
    a["state"]=u.state.iloc[field].to_numpy()
    a["block"]=u.block.iloc[field].to_numpy()
    a["automatic_curved_positive"]=auto
    print("Number, automatic positives and overlap with each rating:",len(a),*counts)
    for method in ("rectangular survey","irregular division"):
        for b in range(3):
            angle=u.fall_line_azimuth%90
            group=(u.land_division==method)&(np.digitize(np.minimum(angle,90-angle),[15,30])==b)
            q=((yes.astype(float)+r2.astype(float))/2.0)[group.to_numpy()[field]].mean()
            successes=u.worked_on_contour[group&u.row_azimuth.notna()].sum()
            reads=(group&ok).sum()
            positives=(group&~ok).sum()*q
            print(method,b,"rating-based share",round((successes+positives)/(reads+positives),4))
    return a


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--table",type=Path,default=BASE.parent/"field_data"/"united_states_rows.csv")
    p.add_argument("--output",type=Path,default=BASE/"us_curve_linkage.csv")
    p.add_argument("--search",action="store_true",help="verify uniqueness over all feasible sample sizes")
    args=p.parse_args()
    link(args.table,args.search).to_csv(args.output,index=False,lineterminator="\n")

