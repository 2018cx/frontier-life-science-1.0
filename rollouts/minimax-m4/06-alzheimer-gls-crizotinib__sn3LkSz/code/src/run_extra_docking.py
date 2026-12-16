"""Extra dockings after the main queue: L-glutamate redock into the GLS active site (box validation)
and the crizotinib active-site run that failed because a stale output file existed."""
import os, sys, json
sys.path.insert(0,'/app/analysis/src')
from run_docking_native import job, RECEPTORS
import run_docking_native as R
DOCK="/app/analysis/dock"
paths=json.load(open(DOCK+"/ligand_paths.json"))
jobs=[("GLS_active_site","crizotinib",paths["crizotinib"],8,42,1),
      ("GLS_active_site","L-glutamate",paths["L-glutamate"],8,42,1),
      ("GLS_allosteric_site","L-glutamate",paths["L-glutamate"],8,42,1)]
for j in jobs:
    print(job(j), flush=True)
