import numpy as np, pandas as pd, re
from scipy.optimize import linear_sum_assignment
from Bio.PDB.MMCIFParser import MMCIFParser
m=MMCIFParser(QUIET=True).get_structure('6NZP','data/struct/6NZP.cif')[0]
lig=[r for r in m['A'] if r.resname=='LB7'][0]
ref_els=[a.element for a in lig if a.element!='H']
ref_xyz=np.array([a.coord for a in lig if a.element!='H'])
def parse_modes(path):
    modes=[]; cur=[]
    for line in open(path):
        if line.startswith('MODEL'): cur=[]
        elif line.startswith('ENDMDL'): modes.append(cur)
        elif line.startswith(('ATOM','HETATM')):
            el=line[77:79].strip()
            el={'A':'C','OA':'O','NA':'N','N':'N','SA':'S','S':'S'}.get(el,el)
            if el in ('H','HD'): continue
            cur.append((el,np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])))
    return modes
def sym_rmsd(mode):
    cost=np.full((len(ref_els),len(mode)),1e6)
    for i,e in enumerate(ref_els):
        for j,(e2,_) in enumerate(mode):
            if e==e2: cost[i,j]=np.linalg.norm(ref_xyz[i]-mode[j][1])**2
    ri,ci=linear_sum_assignment(cost)
    return np.sqrt(cost[ri,ci].mean())
rows=[]
for name in ('tyk2_jh2','jak1_jh2','jak2_jh2','jak3_jh2_af','tyk2_jh1'):
    modes=parse_modes(f'work/dock/out/{name}.dock.pdbqt')
    log=[]
    for line in open(f'work/dock/out/{name}.log'):
        mt=re.match(r'\s*(\d+)\s+(-?\d+\.\d+)\s+(-?\d+(?:\.\d+)?)\s+(-?\d+(?:\.\d+)?)\s*$',line)
        if mt: log.append((int(mt[1]),float(mt[2]),float(mt[3]),float(mt[4])))
    log=pd.DataFrame(log,columns=['mode','affinity','rmsd_lb','rmsd_ub'])
    rmsds=[sym_rmsd(md) for md in modes] if name=='tyk2_jh2' else [np.nan]
    rows.append((name,log.affinity.iloc[0],log.affinity.iloc[1],min(rmsds),rmsds[0],len(modes)))
out=pd.DataFrame(rows,columns=['receptor','top_aff_kcal_mol','second_aff','best_RMSD_any_mode','top_pose_RMSD','n_modes'])
print(out.to_string(index=False))
out.to_csv('work/dock/docking_summary.tsv',sep='\t',index=False)
print('\nDelta vs TYK2 JH2 (kcal/mol):')
b=out.iloc[0].top_aff_kcal_mol
for _,r in out.iloc[1:].iterrows(): print(r.receptor, round(r.top_aff_kcal_mol-b,2))
