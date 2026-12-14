import glob, os, re, numpy as np, pandas as pd
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment

def ad4(t):
    if t.startswith('H'): return None
    if t in ('Cl','Br','Si'): return t[:2]
    if t=='A': return 'C'
    return t[0]
def pdbqt_xyz(path, model=1):
    coords=[]; els=[]; cur=1
    for ln in open(path):
        if ln.startswith('MODEL'): cur=int(ln.split()[1])
        if cur!=model: continue
        if ln.startswith('ENDMDL'): break
        if ln.startswith(('ATOM','HETATM')):
            el=ad4(ln[77:79].strip())
            if el is None: continue
            coords.append([float(ln[30:38]),float(ln[38:46]),float(ln[46:54])]); els.append(el)
    return np.array(coords), els
def native_xyz(pdb,res,chains):
    coords=[]
    for ln in open(pdb):
        if ln.startswith('HETATM') and ln[17:20].strip()==res and ln[21] in chains and ln[76:78].strip() not in ('','H'):
            coords.append([float(ln[30:38]),float(ln[38:46]),float(ln[46:54])])
    return np.array(coords)

heavy={'crizotinib':30,'BPTES':35,'CB839':40,'DON':10}
rows=[]
for log in sorted(glob.glob('/app/analysis/link2/docking/log_*.txt')):
    tag=os.path.basename(log)[4:-4]
    score=None
    for ln in open(log):
        m=re.match(r'\s+1\s+(-?\d+\.\d+)',ln)
        if m: score=float(m.group(1)); break
    lig=tag.split('__')[0]; rec=tag.split('__')[1]; site=tag.split('__')[2]
    pdbqt='/app/analysis/link2/docking/'+tag+'.pdbqt'
    if not os.path.exists(pdbqt): pdbqt='/app/analysis/link2/docking/CB839_redock5HL1.pdbqt'
    dc,_=pdbqt_xyz(pdbqt); center=dc.mean(axis=0)
    # native center
    if '5HL1' in rec: nc=native_xyz('/app/data/raw/pdb/5HL1.pdb','63J',['A'])
    elif '3VOZ' in rec: nc=native_xyz('/app/data/raw/pdb/3VOZ.pdb','04A',['A'])
    else: nc=native_xyz('/app/data/raw/pdb/4O7D.pdb','ONL',['A'])
    d_native=float(np.linalg.norm(center-nc.mean(axis=0)))
    rows.append(dict(ligand=lig, receptor=rec, site=site, top_affinity=score,
                     heavy=heavy.get(lig), ligand_efficiency=round(score/heavy.get(lig,1),3),
                     pose_center_dist_to_native_A=round(d_native,2)))
res=pd.DataFrame(rows).sort_values(['site','receptor','top_affinity'])
res.to_csv('/app/analysis/link2/results/docking_summary.csv',index=False)
print(res.to_string(index=False))
