#!/usr/bin/env python3
"""Exact DGJ contacts in non-GLA structures, especially human glycosidases."""
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB import NeighborSearch
import numpy as np,pandas as pd,os,re
parser=MMCIFParser(QUIET=True)
OUT='/app/analysis/results'
# UniProt catalytic residue annotations fetched as raw flat files.
targets={'3THD':('GLB1','P16278',[188,268]),'4DO5':('NAGA','P17050',[156,217]),
         '7QQG':('MYORG','Q6NSJ0',[463,520]),'4UFM':('Galc_mouse','P54818',[198,274])}
rows=[]; contacts=[]; residues=[]
for eid,(gene,acc,act) in targets.items():
 s=parser.get_structure(eid,f'/app/analysis/raw/rcsb_dgj_cif/{eid}.cif'); m=s[0]
 atoms=list(m.get_atoms()); ns=NeighborSearch(atoms)
 protein=[r for r in m.get_residues() if r.id[0]==' ']
 for chain in m:
  for lig in chain:
   if lig.resname!='DGJ': continue
   la=[a for a in lig.get_atoms() if a.element!='H']
   # nearest distances to annotated catalytic residues
   for pos in act:
    ds=[]
    for pr in protein:
     if pr.id[1]==pos:
      for pa in pr.get_atoms():
       if pa.element!='H':
        for a in la: ds.append(float(np.linalg.norm(a.coord-pa.coord)))
    rows.append(dict(entry=eid,gene=gene,uniprot=acc,ligand_chain=chain.id,ligand_resid=lig.id[1],
                     catalytic_residue=pos,min_distance_A=min(ds) if ds else None))
   # direct contacts
   seen=set()
   for a in la:
    for pa in ns.search(a.coord,4.0,level='A'):
     pr=pa.get_parent()
     if pr.id[0]!=' ': continue
     key=(chain.id,lig.id[1],pr.get_parent().id,pr.id[1],pr.resname,a.name,pa.name)
     if key in seen: continue
     seen.add(key)
     d=float(np.linalg.norm(a.coord-pa.coord))
     contacts.append(dict(entry=eid,gene=gene,ligand_chain=chain.id,ligand_resid=lig.id[1],ligand_atom=a.name,
      protein_chain=pr.get_parent().id,protein_resid=pr.id[1],protein_resname=pr.resname,protein_atom=pa.name,distance_A=d,
      polar_3p5=bool(a.element in {'N','O','S'} and pa.element in {'N','O','S'} and d<=3.5)))
   for pr in protein:
    ds=[float(np.linalg.norm(a.coord-pa.coord)) for a in la for pa in pr.get_atoms() if pa.element!='H']
    if ds and min(ds)<=4:
     residues.append(dict(entry=eid,gene=gene,ligand_chain=chain.id,ligand_resid=lig.id[1],protein_chain=pr.get_parent().id,
                          protein_resid=pr.id[1],protein_resname=pr.resname,min_distance_A=min(ds)))
pd.DataFrame(rows).to_csv(f'{OUT}/offtarget_DGJ_catalytic_distances.tsv',sep='\t',index=False)
summary=pd.DataFrame(rows).groupby(['entry','gene','catalytic_residue']).agg(
    n_copies=('min_distance_A','size'),min_A=('min_distance_A','min'),
    mean_A=('min_distance_A','mean'),max_A=('min_distance_A','max')).reset_index()
summary.to_csv(f'{OUT}/offtarget_DGJ_catalytic_distance_summary.tsv',sep='\t',index=False)
pd.DataFrame(contacts).to_csv(f'{OUT}/offtarget_DGJ_atom_contacts.tsv',sep='\t',index=False)
pd.DataFrame(residues).to_csv(f'{OUT}/offtarget_DGJ_residue_contacts.tsv',sep='\t',index=False)
for eid,(gene,acc,act) in targets.items():
 print('\n###',eid,gene)
 x=pd.DataFrame(rows); print(x[x.entry==eid].to_string(index=False))
 r=pd.DataFrame(residues); x=r[r.entry==eid]
 for (lc,lr),g in x.groupby(['ligand_chain','ligand_resid']):
  print('ligand',lc,lr,'contacts',sorted(set(zip(g.protein_chain,g.protein_resid,g.protein_resname))))
 c=pd.DataFrame(contacts); x=c[(c.entry==eid)&c.polar_3p5]
 print('polar <=3.5 A')
 print(x[['ligand_chain','ligand_resid','ligand_atom','protein_chain','protein_resid','protein_resname','protein_atom','distance_A']].to_string(index=False))
