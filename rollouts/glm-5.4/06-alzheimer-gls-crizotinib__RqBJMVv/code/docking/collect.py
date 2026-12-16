# Collect Vina scores; redocking RMSD to crystal pose via element-wise optimal atom matching (Hungarian), heavy atoms only
import glob, re, numpy as np, pandas as pd
from scipy.optimize import linear_sum_assignment
rows=[]
for f in sorted(glob.glob('out/*.pdbqt')):
    m=re.match(r'out/(\w+)__(.+)\.pdbqt',f); rec,lig=m.group(1),m.group(2)
    txt=open(f).read(); best=float(re.search(r'REMARK VINA RESULT:\s+([-\d.]+)',txt).group(1))
    rows.append(dict(receptor=rec,ligand=lig,vina_kcal=best))
R=pd.DataFrame(rows); R.to_csv('/app/analysis/tables/docking_scores.csv',index=False)
pd.set_option('display.width',200)
print(R.pivot(index='ligand',columns='receptor',values='vina_kcal').round(2).to_string())
def heavy(f):
    out=[]
    for l in open(f):
        if l.startswith('MODEL') and out: break   # first pose only
        if l.startswith(('ATOM','HETATM')):
            e=l[77:79].strip() if len(l)>78 else l[12:16].strip()
            el=re.match(r'[A-Za-z]+',l[12:16].strip()).group(0) if l.startswith('ATOM') else re.match(r'[A-Za-z]+',l[76:78].strip()).group(0)
            el=el.capitalize() if len(el)>1 else el
            if el!='H': out.append((el,np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])))
    return out
def rmsd(posef,xtalf):
    p=heavy(posef); x=heavy(xtalf)
    if len(p)!=len(x): return np.nan, len(p), len(x)
    tot=0
    for el in set(e for e,_ in p):
        A=np.array([c for e,c in p if e==el]); B=np.array([c for e,c in x if e==el])
        r,c=linear_sum_assignment(((A[:,None,:]-B[None,:,:])**2).sum(-1))
        tot+=((A[r]-B[c])**2).sum()
    return np.sqrt(tot/len(p)), len(p), len(x)
for rec,xf,lig in [('ALK_2XP2','rec/2XP2_lig_VGH.pdb','crizotinib'),('MET_2WGJ','rec/2WGJ_lig_VGH.pdb','crizotinib')]:
    print(rec,'crizotinib top-pose RMSD to crystal (A), n_pose, n_xtal:',rmsd(f'out/{rec}__{lig}.pdbqt',xf))
# BPTES: crystal ligand from 3VP1 (04A) vs docked BPTES
import subprocess
cr=[l for l in open('/app/data/raw/structures/dock/ligands_crystal.pdb') if l[17:20].strip()=='04A']
open('rec/3VP1_lig_04A.pdb','w').writelines(cr)
print('GLS BPTES-site: BPTES top-pose RMSD to crystal BPTES (A):',rmsd('out/GLS_bptes__BPTES.pdbqt','rec/3VP1_lig_04A.pdb'))
# contacts of crizotinib top pose in GLS sites: receptor atoms within 4 A
def contacts(posef,recf,cut=4.0):
    P=np.array([c for _,c in heavy(posef)]); res=set()
    cur=None
    for l in open(recf):
        if l.startswith(('ATOM','HETATM')):
            if l[12:16].strip()=='H': continue
            xyz=np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])
            if ((P-xyz)**2).sum(1).min()<cut**2: res.add((l[17:20].strip(),l[21],l[22:26].strip()))
    return sorted(res)
for rec,recf in [('GLS_bptes','/app/data/raw/structures/dock/glsA.pdbqt'),('GLS_cat','/app/data/raw/structures/dock/glsA.pdbqt')]:
    print(rec,'crizotinib contacts (<4A):',contacts(f'out/{rec}__crizotinib.pdbqt',recf))
    print(rec,'BPTES contacts (<4A):',contacts(f'out/{rec}__BPTES.pdbqt',recf))
