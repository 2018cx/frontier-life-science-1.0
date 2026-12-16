import os, sys, json, subprocess, glob, time
from concurrent.futures import ThreadPoolExecutor
DOCK="/app/analysis/data/dock"; VINA="/app/analysis/code/vina"
boxes=json.load(open("/app/analysis/out/dock_boxes.json"))
receptors={"SGLT2":f"{DOCK}/SGLT2_8HEZ.pdbqt","SGLT1":f"{DOCK}/SGLT1_7YNI.pdbqt","GLUT1":f"{DOCK}/GLUT1_4PYP.pdbqt"}
all_ligs=sorted([os.path.basename(p)[4:-6] for p in glob.glob(f"{DOCK}/lig_*.pdbqt")])
key=["dapagliflozin","sotagliflozin","canagliflozin","empagliflozin","phlorizin","TA1887","methyl_glucoside","5F_glucose"]
decoys=[l for l in all_ligs if l.startswith("decoy_")]
decoys=[d for d in decoys if d in ("decoy_atorvastatin","decoy_celecoxib","decoy_losartan","decoy_simvastatin","decoy_omeprazole","decoy_valsartan")]
EXH=2
jobs=[]
for rec in ["SGLT2","SGLT1"]:
    for lig in key+decoys:
        jobs.append((rec,lig))
for lig in ["dapagliflozin","5F_glucose","methyl_glucoside"]+decoys[:3]:
    jobs.append(("GLUT1",lig))
def run(job):
    rec,lig=job
    out=f"{DOCK}/out_{rec}_{lig}.pdbqt"
    if os.path.exists(out) and os.path.getsize(out)>500: return rec,lig,"cached",0
    c=boxes[rec]["center"]; s=boxes[rec]["size"]
    cmd=[VINA,"--receptor",receptors[rec],"--ligand",f"{DOCK}/lig_{lig}.pdbqt","--out",out,
         "--center_x",f"{c[0]:.3f}","--center_y",f"{c[1]:.3f}","--center_z",f"{c[2]:.3f}",
         "--size_x",str(s[0]),"--size_y",str(s[1]),"--size_z",str(s[2]),
         "--exhaustiveness",str(EXH),"--num_modes","3","--cpu","1","--seed","42"]
    t=time.time()
    p=subprocess.run(cmd, capture_output=True, text=True)
    return rec,lig,p.returncode,round(time.time()-t,1)
print("jobs:",len(jobs),flush=True)
res={}
with ThreadPoolExecutor(max_workers=6) as ex:
    for rec,lig,rc,dt in ex.map(run, jobs):
        print(f"{rec:6s} {lig:22s} rc={rc} {dt}s", flush=True)
        out=f"{DOCK}/out_{rec}_{lig}.pdbqt"
        if os.path.exists(out):
            best=None
            for line in open(out):
                if line.startswith("REMARK VINA RESULT"):
                    parts=line.split()
                    best=float(parts[3]); break
            res[f"{rec}|{lig}"]=best
json.dump(res, open("/app/analysis/out/dock_scores.json","w"), indent=1)
print("DONE", json.dumps(res, indent=1))
