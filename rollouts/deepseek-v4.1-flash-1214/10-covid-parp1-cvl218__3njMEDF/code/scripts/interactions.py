import sys,json,math
import numpy as np
from gemmi import read_pdb
from rdkit import Chem

def crystal_contacts(pdb,ligand_name,cut=4.0):
    s=read_pdb(pdb);m=s[0];lig=[];contacts={};polar=[]
    for r in m[0]:
        if r.name!=ligand_name:continue
        for a in r:
            if a.element.name!='H':lig.append(np.array([a.pos.x,a.pos.y,a.pos.z]))
    for res in m[0]:
        if res.name in ('HOH',ligand_name):continue
        best=(99,None,None)
        for a in res:
            if a.element.name=='H':continue
            p=np.array([a.pos.x,a.pos.y,a.pos.z]);ds=np.linalg.norm(np.array(lig)-p,axis=1);i=int(np.argmin(ds));d=float(ds[i])
            if d<best[0]:best=(d,a.name,i)
            if a.element.name in ('N','O','S') and d<=3.5:
                polar.append({'protein':f'{res.name}{res.seqid.num}:{a.name}','protein_element':a.element.name,'ligand_atom':i,'distance':round(d,2),'resid':int(res.seqid.num)})
        if best[0]<=cut:contacts[f'{res.name}{res.seqid.num}']={'distance':round(best[0],2),'protein_atom':best[1],'ligand_atom':best[2]}
    return np.array(lig),contacts,polar

def dock_contacts(pdb,sdf,cut=4.0):
    mol=Chem.SDMolSupplier(sdf,removeHs=False)[0];conf=mol.GetConformer();atoms=[]
    for a in mol.GetAtoms():
        if a.GetAtomicNum()>1:
            p=conf.GetAtomPosition(a.GetIdx());atoms.append({'idx':a.GetIdx(),'element':a.GetSymbol(),'xyz':np.array([p.x,p.y,p.z])})
    s=read_pdb(pdb);m=s[0];contacts={};polar=[]
    for res in m[0]:
        if res.name=='HOH' or res.name=='09L':continue
        best=(99,None,None)
        for pa in res:
            if pa.element.name=='H':continue
            p=np.array([pa.pos.x,pa.pos.y,pa.pos.z])
            for la in atoms:
                d=float(np.linalg.norm(p-la['xyz']))
                if d<best[0]:best=(d,pa.name,la['idx'])
                if pa.element.name in ('N','O','S') and la['element'] in ('N','O','S') and d<=3.5:
                    polar.append({'protein':f'{res.name}{res.seqid.num}:{pa.name}','protein_element':pa.element.name,'ligand_atom':la['idx'],'ligand_element':la['element'],'distance':round(d,2),'resid':int(res.seqid.num)})
        if best[0]<=cut:contacts[f'{res.name}{res.seqid.num}']={'distance':round(best[0],2),'protein_atom':best[1],'ligand_atom':best[2]}
    return np.array([a['xyz'] for a in atoms]),contacts,polar

if __name__=='__main__':
    pdb='/app/analysis/structures/5DS3.pdb';refpdb='/app/analysis/structures/5DS3.pdb'
    c0,refc,refp=crystal_contacts(refpdb,'09L')
    for sdf in sys.argv[1:]:
        d,c,p=dock_contacts(pdb,sdf)
        shared=sorted(set(c)&set(refc),key=lambda x:refc[x]['distance'])
        union=set(c)|set(refc)
        frac5=float(np.mean([np.min(np.linalg.norm(c0-x,axis=1))<=5 for x in d]))
        out={'sdf':sdf,'heavy_atoms':len(d),'contacts_4A':c,'shared_with_crystal_contacts':shared,
             'jaccard_contacts':round(len(shared)/len(union),3),'centroid_distance_A':round(float(np.linalg.norm(d.mean(0)-c0.mean(0))),2),
             'fraction_atoms_within_5A_reference':round(frac5,3),
             'polar_proximities_3.5A':sorted(p,key=lambda z:z['distance'])}
        print(json.dumps(out,indent=2))
