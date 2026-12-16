"""Native (aarch64) AutoDock Vina 1.2.4 via the Python API. Run with /app/analysis/py39/python/bin/python3.9."""
import os, sys, json, time
from concurrent.futures import ProcessPoolExecutor
from vina import Vina

DOCK="/app/analysis/dock"
OUT="/app/analysis/tables/"
RECEPTORS={
 "GLS_active_site": ("rec_active_3CZD.pdbqt", [19.03,-6.74,-13.59], [22,22,22]),
 "GLS_allosteric_site": ("rec_allo_5HL1.pdbqt", [-18.29,-42.66,2.11], [24,24,18]),
 "ALK_control": ("rec_alk_2XP2.pdbqt", [29.92,47.07,8.54], [24,24,24]),
}

def job(args):
    rec, name, ligpath, exh, seed, cpu = args
    out=os.path.join(DOCK,"runs",f"{rec}__{name}.pdbqt")
    log=os.path.join(DOCK,"runs",f"{rec}__{name}.json")
    if os.path.exists(log):
        try:
            return json.load(open(log))
        except Exception:
            pass
    recpdbqt, center, size = RECEPTORS[rec]
    t0=time.time()
    try:
        v=Vina(sf_name="vina", cpu=cpu, seed=seed, verbosity=0)
        v.set_receptor(os.path.join(DOCK, recpdbqt))
        v.set_ligand_from_file(ligpath)
        v.compute_vina_maps(center=center, box_size=size)
        v.dock(exhaustiveness=exh, n_poses=9)
        v.write_poses(out, n_poses=9)
        e=v.energies(n_poses=9)
        aff=[float(x[0]) for x in e]
        res=dict(receptor=rec, ligand=name, best=aff[0], mean_top3=float(sum(aff[:3])/min(3,len(aff))),
                 n_modes=len(aff), seconds=round(time.time()-t0,1), seed=seed, exhaustiveness=exh)
    except Exception as ex:
        res=dict(receptor=rec, ligand=name, error=repr(ex)[:200])
    json.dump(res, open(log,"w"), indent=1)
    return res

if __name__=="__main__":
    paths=json.load(open(DOCK+"/ligand_paths.json"))
    ACTIVE=["crizotinib","telaglenastat","BPTES","compound 968","UPGL_5XX","UPGL_Q9A",
            "erlotinib","imatinib","dasatinib","gefitinib","sorafenib","pazopanib","sunitinib","vandetanib",
            "ceritinib","alectinib","lorlatinib","memantine","donepezil","levetiracetam","aspirin","metformin"]
    ALLO=["crizotinib","telaglenastat","BPTES","compound 968","UPGL_5XX","UPGL_Q9A",
          "erlotinib","imatinib","dasatinib","memantine","donepezil","metformin"]
    ALK=["crizotinib","telaglenastat","erlotinib","imatinib","dasatinib"]
    jobs=[]
    for name in ACTIVE:
        if name in paths: jobs.append(("GLS_active_site",name,paths[name],8,42,1))
    for name in ALLO:
        if name in paths: jobs.append(("GLS_allosteric_site",name,paths[name],8,42,1))
    for name in ALK:
        if name in paths: jobs.append(("ALK_control",name,paths[name],8,42,1))
    print("jobs:", len(jobs), flush=True)
    t0=time.time(); done=0
    with ProcessPoolExecutor(max_workers=2) as ex:
        for r in ex.map(job, jobs):
            done+=1
            if done%10==0 or "error" in r:
                print(f"[{done}/{len(jobs)}] {r.get('receptor')} {r.get('ligand')} best={r.get('best')} {r.get('seconds','?')}s elapsed={time.time()-t0:.0f}s", flush=True)
    print("ALL DONE", round(time.time()-t0), "s", flush=True)
