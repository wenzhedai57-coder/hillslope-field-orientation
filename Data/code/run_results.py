# Runs the scripts of part 3 in order; names given as arguments (without .py, separated by commas) run alone
import sys, subprocess, time; S = [['job_rusle.py'], ['fin_census.py'], ['fin_country_se.py'], ['fin_us.py'], ['fin_valid.py'], ['fin_borders.py', 'collect'], ['fin_roads.py'], ['fin_rowmodel.py'], ['fin_erosion.py'], ['fin_usrows.py'], ['fin_grid.py'], ['fin_misc.py'], ['fin_uscurve.py'], ['fin_ustest.py'], ['us_survey_test.py'], ['fin_curves.py'], ['fin_mask.py'], ['fin_rowse.py'], ['road_geometry.py'], ['row_grade.py'], ['fin_edge.py'], ['fin_vmd.py'], ['fin_steer.py', 'us', 'KS', 'MN', 'KY', 'PA'], ['fin_hist3.py'], ['fin_path.py'], ['p_factor_within_fields.py'], ['p_factor_all_fields.py', '0', '2'], ['p_factor_all_fields.py', '1', '2'], ['p_factor_soil_groups.py', '0', '2'], ['p_factor_soil_groups.py', '1', '2'], ['p_factor_results.py']]
pick = sys.argv[1].split(',') if len(sys.argv) > 1 else None
for s in S:
    if pick and s[0][:-3] not in pick: continue
    t = time.time(); r = subprocess.run([sys.executable, s[0]] + s[1:], stdout=open(s[0][:-3] + '.out', 'w'), stderr=subprocess.STDOUT); print(s[0], 'exit', r.returncode, round(time.time() - t), 's', flush=True)
