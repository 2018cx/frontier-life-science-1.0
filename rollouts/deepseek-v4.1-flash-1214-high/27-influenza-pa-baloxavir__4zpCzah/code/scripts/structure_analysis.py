from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.SASA import ATOMIC_RADII
from Bio.PDB.StructureBuilder import StructureBuilder
from copy import deepcopy
from math import dist
import csv, re, json, os
P=PDBParser(QUIET=True)
FILES=['6FS6','6FS7','6FS8','6FS9','7K0W','7KAF','7KBC','8T5V','8T5W']
KEY_AC={'H41','E80','D108','E119','I120','K134','I38','Y24','Y130'}

def heavy_atoms(res): return [a for a in res.get_atoms() if a.element!='H' and not a.is_disordered() or (a.is_disordered() and a.element!='H')]
# Biopython may expose only selected altloc through get_atoms; filter H

def min_dist(lig,res):
    return min(dist(a.coord,b.coord) for a in lig.get_atoms() if a.element!='H' for b in res.get_atoms() if b.element!='H')

def residue_label(r): return r.get_resname()+str(r.id[1])

def choose_ligand(model):
    best=None
    for lc in model:
      for lig in lc:
       if lig.get_resname()!='E4Z': continue
       bychain={}
       contacts=[]
       key=[]
       for c in model:
        for r in c:
         if r.id[0]!=' ': continue
         d=min_dist(lig,r)
         if d<=4.0:
          contacts.append((c.id,r,d))
          bychain[c.id]=bychain.get(c.id,0)+1
          if residue_label(r) in KEY_AC: key.append((residue_label(r),d))
       score=(len({(c,r.id[1]) for c,r,d in contacts}),len(key),min((d for _,d in key),default=99))
       chain=max(bychain,key=bychain.get) if bychain else None
       if best is None or score>best[0]: best=(score,lc.id,lig,chain,contacts,key)
    if best is None or best[1]!=best[3]: raise RuntimeError('ligand/protein chain assignment failed')
    return best

def _sasa_atoms(residues,n_points=100,probe=1.4):
    import numpy as np
    atoms=[a for r in residues for a in r.get_atoms() if a.element!='H']
    xyz=np.array([a.coord for a in atoms],float)
    rad=np.array([ATOMIC_RADII.get(a.element.capitalize(),1.7)+probe for a in atoms])
    # deterministic near-uniform Fibonacci sphere
    k=np.arange(n_points)+0.5
    phi=np.arccos(1-2*k/n_points); theta=np.pi*(1+5**0.5)*k
    dirs=np.column_stack([np.cos(theta)*np.sin(phi),np.sin(theta)*np.sin(phi),np.cos(phi)])
    vals=[]
    for i in range(len(atoms)):
        ds=np.linalg.norm(xyz-xyz[i],axis=1)
        nei=np.where((ds<(rad[i]+rad)) & (np.arange(len(atoms))!=i))[0]
        pts=xyz[i]+rad[i]*dirs
        if len(nei)==0:
            vals.append(4*np.pi*rad[i]**2)
        else:
            blocked=np.zeros(n_points,dtype=bool)
            for j in nei:
                blocked |= np.sum((pts-xyz[j])**2,axis=1)<rad[j]**2
            vals.append((1-blocked.mean())*4*np.pi*rad[i]**2)
    return np.array(vals)

def sasa_burial(model,chain_id,lig):
    import numpy as np
    prot=[r for r in model[chain_id] if r.id[0]==' ' and any(a.element!='H' for a in r)]
    lig_n=sum(a.element!='H' for a in lig.get_atoms())
    cplx_atoms=_sasa_atoms(prot+[lig]); lig_exposed=float(cplx_atoms[-lig_n:].sum())
    lig_iso=float(_sasa_atoms([lig]).sum())
    return float(cplx_atoms.sum()), lig_exposed, lig_iso, lig_iso-lig_exposed

# meta
meta={}
for pdb in FILES:
 s=P.get_structure(pdb,f'/app/analysis/raw/{pdb}.pdb'); model=s[0]
 score,lc,lig,chain,contacts,key=choose_ligand(model)
 resolution=None; title=[]
 for l in open(f'/app/analysis/raw/{pdb}.pdb',errors='ignore'):
  if l.startswith('REMARK   2 RESOLUTION.') and resolution is None:
   m=re.search(r'(\d+\.\d+) ANGSTROMS',l); resolution=float(m.group(1)) if m else None
  if l.startswith('TITLE'): title.append(l[10:].strip())
 # contact by unique residue, prefer chain
 uniq={}
 for c,r,d in contacts:
  if c==chain: uniq[str(r.id[1])]=(residue_label(r),d)
 residue_contacts=sorted(uniq.items(),key=lambda x:int(x[0]))
 # short polar pairs
 polar=[]; hydrophobic=[]
 ligat=[a for a in lig.get_atoms() if a.element!='H']
 protres=[r for r in model[chain] if r.id[0]==' ']
 for r in protres:
  for a in r.get_atoms():
   if a.element=='H': continue
   for b in ligat:
    d=dist(a.coord,b.coord)
    if a.element in ('N','O','S') and b.element in ('N','O','S') and d<=3.5:
      polar.append((f'{residue_label(r)}.{a.name}',b.name,round(d,2)))
    if a.element=='C' and b.element=='C' and d<=4.0:
      hydrophobic.append((f'{residue_label(r)}.{a.name}',b.name,round(d,2)))
 # metals: all MN in chain
 metals=[]
 for r in model[chain]:
  if r.get_resname() in ('MN','MG'):
   for ma in r.get_atoms():
    lmins=[(dist(ma.coord,la.coord),la.name) for la in ligat if la.element in ('N','O') and dist(ma.coord,la.coord)<=3.2]
    pmins=[]
    for rr in protres:
     for aa in rr.get_atoms():
      if aa.element in ('N','O') and dist(ma.coord,aa.coord)<=3.0: pmins.append((dist(ma.coord,aa.coord),f'{residue_label(rr)}.{aa.name}'))
    metals.append({'resid':r.id[1],'ligand':[(round(d,2),n) for d,n in sorted(lmins)],'protein':[(round(d,2),n) for d,n in sorted(pmins)]})
 sc,le,sl,bur=sasa_burial(model,chain,lig)
 meta[pdb]={'resolution':resolution,'ligand_heavy_atom_occupancy_range':[min(a.occupancy for a in lig if a.element!='H'),max(a.occupancy for a in lig if a.element!='H')],'ligand_chain':lc,'protein_chain':chain,'ligand_resid':lig.id[1],
  'n_contacts':len(residue_contacts),'contacts':[(v[0],round(v[1],2)) for k,v in residue_contacts],
  'polar_pairs_le3.5A':polar,'hydrophobic_pairs_le4.0A':hydrophobic,'metals':metals,
  'sasa_complex_total':round(sc,1),'sasa_ligand_in_complex':round(le,1),'sasa_ligand_isolated':round(sl,1),'buried_sasa':round(bur,1),'buried_fraction':round(bur/sl,3) if sl else None}
 print(pdb,resolution,'chain',chain,'contacts',len(residue_contacts),'buried',round(bur,1),round(bur/sl,3),'metals',metals)

# pose comparisons
def pose_compare(a,b):
 sa=P.get_structure(a,f'/app/analysis/raw/{a}.pdb')[0]; sb=P.get_structure(b,f'/app/analysis/raw/{b}.pdb')[0]
 _,_,la,ca,_,_=choose_ligand(sa); _,_,lb,cb,_,_=choose_ligand(sb)
 # use 5A ligand pocket CAs, excluding variant sites and residue 38
 pocket=[]
 for candidate in (sa[ca],sb[cb]):
  d={}
  for r in candidate:
   if r.id[0]==' ' and r.id[1] not in (36,38,119) and 'CA' in r and min_dist(la if candidate is sa[ca] else lb,r)<=5.5: d[r.id[1]]=r['CA']
  pocket.append(d)
 common=sorted(set(pocket[0])&set(pocket[1]))
 sup=Superimposer(); sup.set_atoms([pocket[0][i] for i in common],[pocket[1][i] for i in common])
 fixed=[]
 atoms_a={x.name:x for x in la.get_atoms() if x.element!='H'}
 atoms_b=[x for x in lb.get_atoms() if x.element!='H' and x.name in atoms_a]
 import numpy as np
 rm=sup.rotran[0]; tr=sup.rotran[1]
 diffs=[np.linalg.norm((x.coord.dot(rm)+tr)-atoms_a[x.name].coord) for x in atoms_b]
 return {'pairs':a+'/v'+b,'matched_pocket_CA':len(common),'pocket_CA_rmsd_A':round(sup.rms,3),'matched_ligand_heavy_atoms':len(diffs),'ligand_rmsd_A':round((sum(x*x for x in diffs)/len(diffs))**0.5,3),'max_atom_shift_A':round(max(diffs),3)}
comparisons=[pose_compare(a,b) for a,b in [('6FS6','6FS7'),('7K0W','7KAF'),('7K0W','7KBC'),('6FS8','6FS9'),('7K0W','8T5V'),('7K0W','8T5W')]]
json.dump({'structures':meta,'pose_comparisons':comparisons},open('/app/analysis/processed/structural_metrics.json','w'),indent=2)
print('\nPOSE COMPARISONS')
for x in comparisons: print(x)
