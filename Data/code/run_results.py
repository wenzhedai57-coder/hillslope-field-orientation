"""Run selected calculations in dependency order, stopping on any nonzero exit."""
import argparse
from pathlib import Path
import subprocess
import sys
import time

JOBS = [
    ['job_rusle.py'],
    ['fin_census.py'],
    ['fin_country_se.py'],
    ['fin_us.py'],
    ['fin_valid.py'],
    ['fin_borders.py', 'collect'],
    ['fin_roads.py'],
    ['fin_rowmodel.py'],
    ['fin_erosion.py'],
    ['fin_usrows.py'],
    ['fin_grid.py'],
    ['fin_misc.py'],
    ['fin_uscurve.py'],
    ['fin_ustest.py'],
    ['us_survey_test.py'],
    ['fin_curves.py'],
    ['fin_mask.py'],
    ['fin_rowse.py'],
    ['road_geometry.py'],
    ['row_grade.py'],
    ['fin_edge.py'],
    ['fin_vmd.py'],
    ['fin_steer.py', 'us', 'KS', 'MN', 'KY', 'PA'],
    ['fin_hist3.py'],
    ['fin_path.py'],
    ['p_factor_within_fields.py'],
    ['p_factor_all_fields.py', '0', '2'],
    ['p_factor_all_fields.py', '1', '2'],
    ['p_factor_soil_groups.py', '0', '2'],
    ['p_factor_soil_groups.py', '1', '2'],
    ['p_factor_results.py'],
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jobs", nargs="?", help="comma-separated task names without .py")
    parser.add_argument("--list", action="store_true", help="display the ordered jobs without running them")
    args = parser.parse_args()
    root=Path(__file__).resolve().parent
    known={Path(j[0]).stem for j in JOBS}
    selected=set(x.strip() for x in args.jobs.split(",")) if args.jobs is not None else known
    if selected-known:
        parser.error(f"Unknown jobs {sorted(selected-known)}")
    for j in JOBS:
        if Path(j[0]).stem not in selected:continue
        if args.list:
            print(" ".join(j))
            continue
        name="_".join([Path(j[0]).stem]+j[1:])+".out"
        print("Running",*j,"log",name,flush=True)
        start=time.monotonic()
        with (root/name).open("wb") as stream:
            result = subprocess.run([sys.executable,*j],stdout=stream,stderr=subprocess.STDOUT,cwd=root)
        if result.returncode:
            raise SystemExit(f"{j[0]} failed with exit {result.returncode}. See {name}. Later jobs were not started.")
        print("Completed",*j,round(time.monotonic()-start,2),"s",flush=True)


if __name__=="__main__":
    main()
