#!/usr/bin/env python3
"""Quantify ligand/protein structure quality, variant structural sensitivity, and sequence conservation controls.
Also summarize sequence/structure evidence for essentiality via published database annotations only as annotations (not conclusions).
"""
import gzip,re,glob,json,csv,collections,statistics
import numpy as np
from Bio.PDB import PDBParser
OUT='/app/analysis/outputs'
# 1. Extract validation stats (resolution, Rfree, clashscore, ligand RSCC) where available
val=[]
for f in sorted(glob.glob('/app/analysis/data/*_validation.xml.gz')):
 s=gzip.open(f,'rt').read(); pid=re.search(r'pdbid="([^"]+)"',s).group(1)
 def att(name):
  m=re.search(name+r'="([^"]+)"',s); return m.group(1) if m else None
 # ligand RSCC: modelledsubgroup with resname=E4Z
 lig_rscc=[]
 for m in re.finditer(r'<ModelledSubgroup[^>]*>',s):
  t=m.group(0)
  if 'resname="E4Z"' in t:
   z=re.search(r'rscc="([^"]+)"',t); lig_rscc.append(float(z.group(1)) if z else None)
 val.append({'pdb':pid,'resolution_A':float(att('PDB-resolution')),'Rfree':float(att('PDB-Rfree')) if att('PDB-Rfree') else None,'clashscore':float(att('clashscore')),'ligand_rscc_values':lig_rscc})
print('Validation metrics:')
for z in val: print(z)
# 2. Compute all-atom angle/layout comparison? We'll compute local backbone CA RMSD between matched WT/mutant PDB chains, and ligand contact differences.
def ca_coords(pid,chainid,resrange=None):
 s=PDBParser(QUIET=True).get_structure(pid,f'/app/analysis/data/{pid}.pdb')[0][chainid]
 out={}
 for r in s:
  if r.id[0]==' ' and 'CA' in r and (resrange is None or resrange[0]<=r.id[1]<=resrange[1]): out[r.id[1]]=r['CA'].coord
 return out
def rmsd(ca,cb,sel,fit=True):
 keys=sorted(set(ca)&set(cb)&set(sel))
 if not keys:return 0,None
 A=np.array([ca[k] for k in keys],dtype=float); B=np.array([cb[k] for k in keys],dtype=float)
 if fit:
  Ac=A-A.mean(0); Bc=B-B.mean(0)
  U,S,Vt=np.linalg.svd(Ac.T@Bc)
  R=Vt.T@U.T
  if np.linalg.det(R)<0: Vt[-1]*=-1; R=Vt.T@U.T
  A=Ac@R.T
  B=Bc
 return len(keys),float(np.sqrt(np.mean(np.sum((A-B)**2,axis=1))))
pairs=[('6FS6','A','6FS7','A'),('7K0W','A','7KAF','A'),('6FS8','A','6FS9','A'),('7K0W','A','7KBC','A'),('8T5V','A','8T5W','A')]
print('\nCA RMSD matched pairs (full endonuclease 1-198 and pocket-neighborhood residues 1-145):')
for p1,c1,p2,c2 in pairs:
 ca,cb=ca_coords(p1,c1),ca_coords(p2,c2)
 n,r=rmsd(ca,cb,range(1,199)); n2,r2=rmsd(ca,cb,range(1,146))
 print(p1,p2,'full',n,round(r,3),'local1-145',n2,round(r2,3))
# 3. Estimate variant mapping via residue typing at sites 36,38,119,120,134 for all PDB entries
print('\nStructure residue check at variant/contact positions:')
for pid in ['6FS6','6FS7','6FS8','6FS9','7K0W','7KAF','7KBC','8T5V','8T5W']:
 s=PDBParser(QUIET=True).get_structure(pid,f'/app/analysis/data/{pid}.pdb')[0]
 ch=next(c for c in s if any(r.resname=='E4Z' for r in c))
 aa={r.id[1]:r.resname for r in ch if r.id[0]==' '}
 print(pid,{p:aa.get(p) for p in [36,38,41,80,108,119,120,134]})
# 4. H3N2 pre-drug heterotrimer comparison pocket conservation composition
from Bio.PDB import MMCIFParser
for pid in ['6QNW','6RR7']:
 s=MMCIFParser(QUIET=True).get_structure(pid,f'/app/analysis/data/{pid}.cif')[0]
 ch=s['A']; aa={r.id[1]:r.resname for r in ch if r.id[0]==' '}
 print(pid,'H3N2 PA positions', {p:aa.get(p) for p in [20,21,24,26,34,37,38,41,80,81,108,119,120,121,130,134]})

# Ligand geometry after protein (residues 1-145 CA) alignment
print('\nLigand RMSD after protein CA alignment (matched complex pairs):')
for p1,p2 in [('6FS6','6FS7'),('7K0W','7KAF'),('6FS8','6FS9'),('7K0W','7KBC'),('8T5V','8T5W')]:
    def load(pid):
        ss=PDBParser(QUIET=True).get_structure(pid,f'/app/analysis/data/{pid}.pdb')[0]
        ch=next(c for c in ss if any(r.resname=='E4Z' for r in c))
        lig=next(r for r in ch if r.resname=='E4Z')
        return [r for r in ch if r.id[0]==' '],lig
    pa,la=load(p1); pb,lb=load(p2)
    da={r.id[1]:r['CA'].coord for r in pa if 'CA' in r}; db={r.id[1]:r['CA'].coord for r in pb if 'CA' in r}
    keys=sorted(set(da)&set(db)&set(range(1,146)))
    A=np.array([da[k] for k in keys]); B=np.array([db[k] for k in keys])
    Ac=A-A.mean(0); Bc=B-B.mean(0); U,S,Vt=np.linalg.svd(Ac.T@Bc); R=Vt.T@U.T
    if np.linalg.det(R)<0: Vt[-1]*=-1; R=Vt.T@U.T
    lda={x.name:x.coord for x in la if x.element!='H'}; ldb={x.name:x.coord for x in lb if x.element!='H'}
    names=sorted(set(lda)&set(ldb))
    LA=(np.array([lda[n] for n in names])-A.mean(0))@R.T; LB=np.array([ldb[n] for n in names])-B.mean(0)
    print(p1,p2,'common at',len(names),'RMSD',round(float(np.sqrt(np.mean(np.sum((LA-LB)**2,axis=1)))),3))
