import os, sys, json, subprocess, time
from concurrent.futures import ThreadPoolExecutor
DOCK="/app/analysis/data/dock"; VINA="/app/analysis/code/vina"
boxes=json.load(open("/app/analysis/out/dock_boxes.json"))
receptors={"SGLT2":f"{DOCK}/SGLT2_8HEZ.pdbqt","SGLT1":f"{DOCK}/SGLT1_7YNI.pdbqt","GLUT1":f"{DOCK}/GLUT1_4PYP.pdbqt"}
jobs=[("SGLT2","sotagliflozin"),("SGLT2","canagliflozin"),("SGLT2","empagliflozin"),("SGLT2","5F_glucose"),
      ("SGLT2","decoy_atorvastatin"),("SGLT2","decoy_celecoxib"),
      ("SGLT1","dapagliflozin"),("SGLT1","sotagliflozin"),("SGLT1","canagliflozin"),("SGLT1","empagliflozin"),
      ("SGLT1","phlorizin"),("SGLT1","5F_glucose"),("SGLT1","decoy_atorvastatin"),("SGLT1","decoy_celecoxib"),
      ("GLUT1","dapagliflozin"),("GLUT1","5F_glucose")]
def run(job):
    rec,lig=job
    out=f"{DOCK}/out_{rec}_{lig}.pdbqt"
    if os.path.exists(out) and os.path.getsize(out)>500: return rec,lig,"cached",0
    c=boxes[rec]["center"]; s=boxes[rec]["size"]
    cmd=[VINA,"--receptor",receptors[rec],"--ligand",f"{DOCK}/lig_{lig}.pdbqt","--out",out,
         "--center_x",f"{c[0]:.3f}","--center_y",f"{c[1]:.3f}","--center_z",f"{c[2]:.3f}",
         "--size_x",str(s[0]),"--size_y",str(s[1]),"--size_z",str(s[2]),
         "--exhaustiveness","2","--num_modes","3","--cpu","2","--seed","42"]
    t=time.time(); p=subprocess.run(cmd, capture_output=True, text=True)
    return rec,lig,p.returncode,round(time.time()-t,1)
print("jobs:",len(jobs),flush=True)
res={}
with ThreadPoolExecutor(max_workers=3) as ex:
    for rec,lig,rc,dt in ex.map(run, jobs):
        out=f"{DOCK}/out_{rec}_{lig}.pdbqt"
        best=None
        if os.path.exists(out):
            for line in open(out):
                if line.startswith("REMARK VINA RESULT"):
                    best=float(line.split()[3]); break
        res[f"{rec}|{lig}"]=best
        print(f"{rec:6s} {lig:22s} rc={rc} {dt}s score={best}", flush=True)
        json.dump(res, open("/app/analysis/out/dock_scores_partial.json","w"), indent=1)
print("DONE", json.dumps(res, indent=1))
