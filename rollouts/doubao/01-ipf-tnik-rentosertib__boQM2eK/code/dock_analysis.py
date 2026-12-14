import warnings; warnings.filterwarnings("ignore")
import numpy as np
from scipy.optimize import linear_sum_assignment
from Bio.PDB import MMCIFParser

AD4 = {"A":"C","C":"C","N":"N","NA":"N","OA":"O","O":"O","SA":"S","S":"S",
       "F":"F","CL":"Cl","BR":"Br","I":"I","P":"P","HD":"H","HS":"H","H":"H"}
def parse_pdbqt_models(path):
    models = {}
    cur = None
    for line in open(path):
        if line.startswith("MODEL"):
            cur = int(line.split()[1]); models[cur] = []
        elif line.startswith(("ATOM", "HETATM")) and cur:
            ad4 = line[77:79].strip()
            element = AD4.get(ad4, ad4.rstrip("0123456789"))
            if element == "H":
                continue
            x = float(line[30:38]); y = float(line[38:46]); z = float(line[46:54])
            name = line[12:16].strip()
            models[cur].append((name, element, np.array([x, y, z])))
    return models

def parse_pdb_heavy(path):
    out = []
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")):
            el = line[76:78].strip()
            if el == "H":
                continue
            out.append((line[12:16].strip(), el,
                        np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
    return out

def matched_rmsd(ref, pose):
    # element-constrained Hungarian matching
    cost = np.full((len(ref), len(pose)), 1e6)
    for i, (_, er, _) in enumerate(ref):
        for j, (_, ep, _) in enumerate(pose):
            if er == ep:
                cost[i, j] = np.linalg.norm(ref[i][2] - pose[j][2])
    ri, pj = linear_sum_assignment(cost)
    d = np.array([np.linalg.norm(ref[i][2] - pose[j][2]) for i, j in zip(ri, pj)])
    return np.sqrt((d**2).mean()), d

from Bio.PDB import MMCIFParser as _M
_st = _M(QUIET=True).get_structure("x", "pdb/8ZML.cif")
_lr = [r for r in _st[0]["A"] if r.resname == "A1D8H"][0]
crystal = [(a.name, a.element, a.coord.copy()) for a in _lr if a.element != "H"]
models = parse_pdbqt_models("dock/rentosertib_redock.pdbqt")
print("crystal heavy atoms:", len(crystal), "| pose heavy atoms:", len(models[1]))
rmsd1, d1 = matched_rmsd(crystal, models[1])
print("BEST-pose RMSD vs crystal (element-matched): %.2f A" % rmsd1)
print("max atom displacement %.2f A; within 2A: %d/%d" % (d1.max(), (d1 < 2).sum(), len(d1)))
rmsds = []
for k in sorted(models):
    r, _ = matched_rmsd(crystal, models[k])
    rmsds.append((k, round(r, 2)))
print("RMSD per mode:", rmsds)

# contacts of best pose with receptor (crystal structure coords)
p = MMCIFParser(QUIET=True); s = p.get_structure("8ZML", "pdb/8ZML.cif"); ch = s[0]["A"]
pose_coords = [a[2] for a in models[1]]
hb = []
near = []
for res in ch:
    if res.id[0] != " ":
        continue
    for atom in res:
        if atom.element not in ("N", "O"):
            continue
        for (name, el, pc) in models[1]:
            if el not in ("N", "O"):
                continue
            dd = np.linalg.norm(atom.coord - pc)
            if dd <= 3.5:
                hb.append((res.resname, res.id[1], atom.name, name, round(float(dd), 2)))
        for (name, el, pc) in models[1]:
            dd = np.linalg.norm(atom.coord - pc)
            if dd <= 3.6:
                near.append((res.resname, res.id[1], atom.name, name, round(float(dd), 2)))
print("best-pose N/O contacts <=3.5A:")
for x in sorted(set(hb), key=lambda t: t[4]):
    print("  ", x)
