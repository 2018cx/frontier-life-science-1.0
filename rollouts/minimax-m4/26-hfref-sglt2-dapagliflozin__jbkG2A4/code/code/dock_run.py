import os, sys, json, subprocess, glob, time
DOCK="/app/analysis/data/dock"; VINA="/app/analysis/code/vina"
boxes=json.load(open("/app/analysis/out/dock_boxes.json"))
receptors={"SGLT2":f"{DOCK}/SGLT2_8HEZ.pdbqt","SGLT1":f"{DOCK}/SGLT1_7YNI.pdbqt","GLUT1":f"{DOCK}/GLUT1_4PYP.pdbqt"}
ligs=sorted([os.path.basename(p)[4:-6] for p in glob.glob(f"{DOCK}/lig_*.pdbqt")])
exh = int(sys.argv[1]) if len(sys.argv)>1 else 4
only = sys.argv[2].split(",") if len(sys.argv)>2 else None
jobs=[]
for rec, rp in receptors.items():
    for lig in ligs:
        if only and lig not in only: continue
        out=f"{DOCK}/out_{rec}_{lig}.pdbqt"
        if os.path.exists(out): continue
        c=boxes[rec]["center"]; s=boxes[rec]["size"]
        cmd=[VINA,"--receptor",rp,"--ligand",f"{DOCK}/lig_{lig}.pdbqt","--out",out,
             "--center_x",f"{c[0]:.3f}","--center_y",f"{c[1]:.3f}","--center_z",f"{c[2]:.3f}",
             "--size_x",str(s[0]),"--size_y",str(s[1]),"--size_z",str(s[2]),
             "--exhaustiveness",str(exh),"--num_modes","3","--cpu","1","--seed","42"]
        jobs.append((rec,lig,cmd))
print("jobs:", len(jobs), flush=True)
from concurrent.futures import ThreadPoolExecutor
def run(job):
    rec,lig,cmd=job
    t=time.time()
    p=subprocess.run(cmd, capture_output=True, text=True)
    return rec,lig,p.returncode,round(time.time()-t,1),p.stdout[-400:]
with ThreadPoolExecutor(max_workers=6) as ex:
    for rec,lig,rc,dt,tail in ex.map(run, jobs):
        print(f"{rec:6s} {lig:22s} rc={rc} {dt}s", flush=True)
