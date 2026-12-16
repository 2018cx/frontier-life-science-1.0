"""AutoDock Vina 1.2.5 docking. Box centred on the nicotinamide (donor) subsite of the ART
catalytic site, defined by structural residues only (never by CVL218, which has no public PARP1
structure): backbone/side-chain atoms of Gly863, Ser864, Gly872, Tyr896, Lys903, Ser904, Tyr907.
Usage: python3 05_dock.py panel      (CVL218 + 4 inhibitors on all receptors, exhaustiveness 16)
       python3 05_dock.py decoys     (25 property-neighbouring decoys on apo 7AAA and 7AAC)
       python3 05_dock.py seeds      (CVL218 on 7AAA and 7AAC with 5 alternative seeds)
"""
import json, os, re, subprocess, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from Bio.PDB import PDBParser

PREP = "/app/data/prepared"
OUTD = "/app/data/docking"
VINA = "/app/tools/vina_1.2.5_x86_64_linux"
os.makedirs(OUTD + "/poses", exist_ok=True)
NI_SITE = {863, 864, 872, 896, 903, 904, 907}

def box_center(rec_name):
    st = PDBParser(QUIET=True).get_structure("r", f"{PREP}/receptors/{rec_name}.pdb")[0]
    xyz = [a.coord for a in st.get_atoms() if a.get_parent().id[1] in NI_SITE]
    if xyz:                       # PARP1 numbering: nicotinamide-site residues
        c = np.mean(xyz, axis=0)
    else:                         # other numbering (PARP2): centre on the crystal ligand of that structure
        import glob
        lig = [l for l in open(glob.glob(f"{PREP}/ligands/{rec_name}_crystal.pdb")[0]) if l.startswith("HETATM")]
        c = np.mean([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in lig], axis=0)
        return c, np.zeros(3)
    return c, np.max(np.ptp(np.array(xyz), axis=0))

def dock(job):
    rec, lig, exh, seed, tag = job
    c, _ = box_center(rec)
    out = f"{OUTD}/poses/{tag}.pdbqt"
    log = f"{OUTD}/poses/{tag}.log"
    cmd = [VINA, "--receptor", f"{PREP}/receptors/{rec}.pdbqt", "--ligand", f"{PREP}/ligands/{lig}.pdbqt",
           "--center_x", f"{c[0]:.3f}", "--center_y", f"{c[1]:.3f}", "--center_z", f"{c[2]:.3f}",
           "--size_x", "18", "--size_y", "18", "--size_z", "18",
           "--exhaustiveness", str(exh), "--num_modes", "10", "--seed", str(seed),
           "--cpu", "1", "--out", out]
    if not os.path.exists(out):
        with open(log, "w") as fh:
            subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, check=True)
    scores = [float(x) for x in re.findall(r"REMARK VINA RESULT:\s+([-0-9.]+)", open(out).read())]
    return dict(rec=rec, lig=lig, exh=exh, seed=seed, tag=tag, scores=[float(x) for x in scores],
                center=[float(x) for x in c])

if __name__ == "__main__":
    mode = sys.argv[1]
    recs = ["PARP1_7AAA_apo", "PARP1_7AAC_veliparib", "PARP1_7KK4_olaparib", "PARP1_6BHV_BAD", "PARP2_4ZZY_D7N"]
    jobs = []
    if mode == "panel":
        for r in recs:
            for l in ["CVL218", "veliparib"]:
                jobs.append((r, l, 8, 42, f"panel_{r}__{l}"))
    elif mode == "decoys":
        decoys = [x[:-6] for x in os.listdir(f"{PREP}/ligands") if x.startswith("decoy_") and x.endswith(".pdbqt")]
        for r in ["PARP1_7AAA_apo"]:
            for l in decoys:
                jobs.append((r, l, 4, 42, f"decoy_{r}__{l}"))
    elif mode == "seeds":
        for r in ["PARP1_7AAA_apo"]:
            for s in [7, 123]:
                jobs.append((r, "CVL218", 8, s, f"seed_{r}__CVL218_s{s}"))
    print(len(jobs), "jobs", flush=True)
    res = []
    with ProcessPoolExecutor(1) as ex:
        for r in ex.map(dock, jobs):
            res.append(r); print(r["tag"], r["scores"][:3], flush=True)
    json.dump(res, open(f"{OUTD}/results_{mode}.json", "w"), indent=1)
