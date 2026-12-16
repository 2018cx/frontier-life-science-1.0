import json
from Bio.PDB import PDBParser,NeighborSearch,ShrakeRupley
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
from Bio.PDB.Residue import Residue
from Bio.Align import PairwiseAligner, substitution_matrices
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
def seq_chain(c): return ''.join(AA3[r.resname] for r in c if r.resname in AA3)
def get_chain_res(c): return [r for r in c if r.resname in AA3]
def align_map(seq,full):
 a=PairwiseAligner();a.mode='global';a.substitution_matrix=substitution_matrices.load('BLOSUM62');a.open_gap_score=-10;a.extend_gap_score=-0.5
 al=a.align(seq,full)[0]; qs,fs=str(al[0]),str(al[1]); mp={};i=0
 for q,f in zip(qs,fs):
  if q!='-':
   if f!='-': mp[i]=fs[:0] # marker
   i+=1
 # redo with full target coordinate
 mp={};i=0;j=0
 for q,f in zip(qs,fs):
  if q!='-':
   if f!='-': mp[i]=j
   i+=1
  if f!='-': j+=1
 return mp
def contact_data(pdbpath,ag_chains,peptide_chains,ag_full,pep_full,cut=4.5):
 s=PDBParser(QUIET=True).get_structure('x',pdbpath); m=s[0]
 ag=[]; pp=[]; ag_chains_obj=[]; pep_chains_obj=[]
 for cid in ag_chains:
  c=m[cid]; ag_chains_obj.append(c); rs=get_chain_res(c)
  cseq=seq_chain(c); mp=align_map(cseq,ag_full)
  for i,r in enumerate(rs): ag.append((cid,r,mp.get(i)))
 for cid in peptide_chains:
  c=m[cid]; pep_chains_obj.append(c); rs=get_chain_res(c)
  cseq=seq_chain(c); mp=align_map(cseq,pep_full)
  for i,r in enumerate(rs): pp.append((cid,r,mp.get(i)))
 atom_pep={}
 for c0,r0,p0 in pp:
  for a0 in r0:
   if a0.altloc in (' ','A'): atom_pep[a0]=(c0,r0,p0)
 ns=NeighborSearch(list(atom_pep)); pairs=set()
 for c1,r1,p1 in ag:
  for a1 in r1:
   if a1.altloc not in (' ','A'): continue
   for a2 in ns.search(a1.coord,cut):
    c2,r2,p0=atom_pep[a2]
    pairs.add(((r1.id[1],p1,r1.resname),(c2,r2.id[1],p0,r2.resname)))
 # simple SASA on isolated vs whole via fresh constructed structures
 def mk(chains):
  st=Structure('x'); mo=Model(0);st.add(mo)
  for c in chains:
   nc=Chain(c.id); mo.add(nc)
   for r in c:
    if r.resname not in AA3: continue
    nr=Residue(r.id,r.resname,r.segid); nc.add(nr)
    for a in r:
     if a.altloc in (' ','A'): nr.add(a.copy())
  ShrakeRupley(n_points=960).compute(st,level='R')
  return sum(r.sasa for c in st[0] for r in c)
 a0=mk(ag_chains_obj); p0=mk(pep_chains_obj); c0=mk(ag_chains_obj+pep_chains_obj)
 return {'pairs':len(pairs),'ag_contact_n':len({x[0] for x in pairs}),'pep_contact_n':len({x[1] for x in pairs}),'ag_pdb':sorted({x[0][0] for x in pairs}),'ag_UniProt':sorted({x[0][1] for x in pairs if x[0][1] is not None}),'pep_pdb':sorted({x[1][1] for x in pairs}),'pep_UniProt':sorted({x[1][2] for x in pairs if x[1][2] is not None}),'bsa_total':a0+p0-c0,'sasa_ag':a0,'sasa_peptide':p0,'sasa_complex':c0}
kl=json.load(open('/app/analysis/raw/uniprot/KLKB1_P03952.json'))['sequence']['value']
f11=json.load(open('/app/analysis/raw/uniprot/F11_P03951.json'))['sequence']['value']
kng=json.load(open('/app/analysis/raw/uniprot/KNG1_P01042.json'))['sequence']['value']
res={}
res['7QOX_A_C']=contact_data('/app/analysis/raw/pdb/7QOX.pdb',['A'],['C'],kl,kng)
res['7QOX_B_D']=contact_data('/app/analysis/raw/pdb/7QOX.pdb',['B'],['D'],kl,kng)
res['7QOT_A_C']=contact_data('/app/analysis/raw/pdb/7QOT.pdb',['A'],['C'],f11,kng)
res['7QOT_B_D']=contact_data('/app/analysis/raw/pdb/7QOT.pdb',['B'],['D'],f11,kng)
json.dump(res,open('/app/analysis/processed/cascade_interfaces.json','w'),indent=2)
for k,v in res.items():
 print(k,'pairs',v['pairs'],'KLKB1/FXI contacts',v['ag_contact_n'],'peptide contacts',v['pep_contact_n'],'BSA',round(v['bsa_total']))
 print(' antigen UniProt',v['ag_UniProt'])
 print(' kininogen UniProt',v['pep_UniProt'])
