#!/usr/bin/env python3
"""Prediction only: transfer the experimentally observed lanadelumab pose to
closely related protease structures and count steric clashes/contacts."""
import json, numpy as np, pandas as pd
from Bio.PDB import PDBParser, Superimposer
from Bio.Align import PairwiseAligner
from Bio.SeqUtils import seq1
ROOT='/app/analysis'; parser=PDBParser(QUIET=True)
kl=json.load(open(f'{ROOT}/uniprot_P03952.json'))['sequence']['value']; domain=kl[390:638]

def std(ch):return [r for r in ch if r.id[0]==' ']
def atoms(ch):return [(r,a) for r in std(ch) for a in r.get_atoms() if (a.element or a.get_name()[0]).upper()!='H']
def cdist(a,b):return np.sqrt(((a[:,None,:]-b[None,:,:])**2).sum(axis=2))
def map_chain(chain):
 rs=std(chain);seq=''.join(seq1(r.resname) for r in rs)
 al=PairwiseAligner();al.mode='global';al.match_score=3;al.mismatch_score=-1;al.open_gap_score=-8;al.extend_gap_score=-1
 a=al.align(domain,seq)[0];mp={}
 for (ts,te),(qs,qe) in zip(*a.aligned):
  for k in range(te-ts):mp[391+ts+k]=rs[qs+k]
 return mp
def metrics(target,ab):
 ta=atoms(target);aa=atoms(ab);tx=np.array([a.coord for _,a in ta]);ax=np.array([a.coord for _,a in aa]);d=cdist(ax,tx)
 return dict(min_distance=float(d.min()),antibody_atom_pairs_lt_2A=int((d<2).sum()),antibody_atom_pairs_lt_3A=int((d<3).sum()),antibody_atom_pairs_lt_4p5A=int((d<4.5).sum()),antibody_atoms_within_4p5=int((d.min(axis=1)<4.5).sum()),target_atoms_within_4p5=int((d.min(axis=0)<4.5).sum()),antibody_residues_within_4p5=len(set(r.id for i,(r,a) in enumerate(aa) if d[i].min()<4.5)),target_residues_within_4p5=len(set(r.id for i,(r,a) in enumerate(ta) if d[:,i].min()<4.5)))
def main():
 rows=[];details=[]
 native=parser.get_structure('4OGY',f'{ROOT}/4OGY.pdb')[0]
 # native control, combining H and L atom sets
 class Combined:
  pass
 m=metrics(native['A'],native['H']);n=metrics(native['A'],native['L'])
 native_contacts,_,_,native_atom_contacts=__import__('structure_interface').contact_analysis('4OGY',['A'],['H','L'])
 rows.append(dict(target='KLKB1_native_4OGY',structure='4OGY',chain='A',ca_rmsd=0.0,aligned_ca=239,min_distance=min(m['min_distance'],n['min_distance']),antibody_atom_pairs_lt_2A=sum(1 for *_,d0 in native_atom_contacts if d0<2.0),antibody_atom_pairs_lt_3A=sum(1 for *_,d0 in native_atom_contacts if d0<3.0),antibody_atom_pairs_lt_4p5A=len(native_atom_contacts),antibody_residues_within_4p5=native_contacts.partner_res.nunique(),target_residues_within_4p5=native_contacts.antigen_res.nunique()))
 for pdb,chain,gene in [('1XX9','A','F11'),('1XX9','B','F11'),('4XDE','A','F12')]:
  target=parser.get_structure(pdb,f'{ROOT}/rcsb_selectivity/{pdb}.pdb')[0];ref=parser.get_structure('4OGY_'+pdb,f'{ROOT}/4OGY.pdb')[0]
  mp=map_chain(target[chain]);fixed=[];moving=[];keys=[]
  # Local active-site fit: target C-alpha atoms within 6 A of the mapped
  # catalytic triad. This avoids interpreting divergent distal loops as epitope.
  inverse={v.id:k for k,v in mp.items()}
  catalytic=[mp[p] for p in (434,483,578)]
  for r in std(target[chain]):
   if 'CA' not in r or r.id not in inverse:continue
   if min(float(np.linalg.norm(r['CA'].coord-a.coord)) for c in catalytic for a in c.get_atoms())>6.0:continue
   q=[x for x in std(ref['A']) if x.id[1]==inverse[r.id] and 'CA' in x]
   if q:fixed.append(r['CA']);moving.append(q[0]['CA']);keys.append(inverse[r.id])
  sup=Superimposer();sup.set_atoms(fixed,moving);sup.apply(ref)
  # combine antibody chains
  ta=atoms(target[chain]);aa=atoms(ref['H'])+atoms(ref['L']);tx=np.array([a.coord for _,a in ta]);ax=np.array([a.coord for _,a in aa]);d=cdist(ax,tx)
  row=dict(target=f'{gene}_{pdb}_{chain}',structure=pdb,chain=chain,ca_rmsd=float(sup.rms),aligned_ca=len(keys),min_distance=float(d.min()),antibody_atom_pairs_lt_2A=int((d<2).sum()),antibody_atom_pairs_lt_3A=int((d<3).sum()),antibody_atom_pairs_lt_4p5A=int((d<4.5).sum()),antibody_residues_within_4p5=len(set((r.get_parent().id,r.id) for i,(r,a) in enumerate(aa) if d[i].min()<4.5)),target_residues_within_4p5=len(set(r.id for i,(r,a) in enumerate(ta) if d[:,i].min()<4.5)))
  rows.append(row)
  # key contact distances after transfer
  def abatom(ch,seq,name):
   for r in std(ref[ch]):
    if r.id[1]==seq and name in r:return r[name]
  for label,abch,abseq,abname,klpos in [('H3_R105_to_catalytic_Asp','H',105,'NH1',483),('H3_R106_to_S1_Asp','H',106,'NH1',572)]:
   a=abatom(abch,abseq,abname);tr=mp.get(klpos);best=None
   if a is not None and tr is not None:
    for an in ('OD1','OD2'):
     if an in tr:best=min(best or 1e9,float(np.linalg.norm(a.coord-tr[an].coord)))
   details.append(dict(target=row['target'],comparison=label,target_residue=f'{seq1(tr.resname)}{tr.id[1]}' if tr is not None else None,distance=best))
 pd.DataFrame(rows).to_csv(f'{ROOT}/tables/selectivity_pose_transfer.tsv',sep='\t',index=False)
 pd.DataFrame(details).to_csv(f'{ROOT}/tables/selectivity_pose_transfer_key_contacts.tsv',sep='\t',index=False)
 print(pd.DataFrame(rows).to_string(index=False));print('\n',pd.DataFrame(details).to_string(index=False))
if __name__=='__main__':main()
