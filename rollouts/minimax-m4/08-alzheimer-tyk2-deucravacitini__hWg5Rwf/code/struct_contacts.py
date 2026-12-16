"""Independent contact analysis of TYK2 JH2 ligand complexes from RCSB coordinates."""
import os,json,math
import numpy as np,pandas as pd
from Bio.PDB import PDBParser
from Bio import SeqIO
OUT='/app/analysis/tables';os.makedirs(OUT,exist_ok=True)
AA3={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
u=str(SeqIO.read('/app/data/raw/P29597.fasta','fasta').seq)
parser=PDBParser(QUIET=True)
rows=[];atomrows=[];hrows=[]
for acc,lig in [('6NZP','LB7'),('6NZQ','LB4'),('6NZR','LAJ')]:
 s=parser.get_structure(acc,f'/app/data/raw/pdb/{acc}.pdb')
 for chain in s.get_chains():
  ligres=[r for r in chain if r.resname==lig]
  if not ligres:continue
  prot=[r for r in chain if r.id[0]==' ' and r.resname in AA3]
  for lr in ligres:
   latoms=[a for a in lr.get_atoms() if a.element!='H']
   patoms=[a for r in prot for a in r.get_atoms() if a.element!='H']
   # distances
   contacts={}; hb=[]
   for la in latoms:
    for pa in patoms:
     d=np.linalg.norm(la.coord-pa.coord)
     if d<=4.0:
      key=(pa.get_parent().id[1],pa.get_parent().resname,pa.get_parent().get_parent().id)
      contacts.setdefault(key,[]).append((d,la.get_name(),pa.get_name()))
      atomrows.append({'pdb':acc,'chain':chain.id,'ligand':lig,'lig_atom':la.get_name(),'lig_element':la.element,'protein_chain':key[2],'protein_resnum':key[0],'protein_resname':key[1],'protein_atom':pa.get_name(),'distance_A':d})
     if d<=3.5 and la.element in ['N','O','S'] and pa.element in ['N','O','S']:
      hb.append({'pdb':acc,'chain':chain.id,'ligand':lig,'lig_atom':la.get_name(),'lig_element':la.element,'protein_chain':key[2] if d<=4 else pa.get_parent().get_parent().id,'protein_resnum':pa.get_parent().id[1],'protein_resname':pa.get_parent().resname,'protein_atom':pa.get_name(),'distance_A':d})
   for key,vals in contacts.items():
    vals=sorted(vals)
    rows.append({'pdb':acc,'chain':chain.id,'ligand':lig,'protein_chain':key[2],'protein_resnum':key[0],'protein_resname':key[1],'n_contact_atom_pairs':len(vals),'min_distance_A':vals[0][0],'lig_atoms':';'.join(sorted(set(x[1] for x in vals))),'protein_atoms':';'.join(sorted(set(x[2] for x in vals)))})
   hrows.extend(hb)
   # ligand geometry summary
   coords=np.array([a.coord for a in latoms]);print(acc,chain.id,lig,'lig atoms',len(latoms),'contacts',len(contacts),'hb candidates',len(hb),'centroid',coords.mean(0))
pd.DataFrame(rows).to_csv(OUT+'/pdb_contact_residues.csv',index=False)
pd.DataFrame(atomrows).to_csv(OUT+'/pdb_contact_atoms.csv',index=False)
pd.DataFrame(hrows).to_csv(OUT+'/pdb_hbond_candidates.csv',index=False)
# union contacts per structure and exact residue list
r=pd.DataFrame(rows)
print('\nCONTACT RESIDUES');print(r.groupby(['pdb','chain','ligand']).apply(lambda x: ','.join(f"{a}{b}" for a,b in zip(x.protein_resname,x.protein_resnum))).to_string())
print('\nHBOND');print(pd.DataFrame(hrows).to_string(index=False))
# sequence comparison at contact positions using UniProt sequences
seqs={}
for acc in ['P29597','P23458','O60674','P52333']:
 seqs[acc]=str(SeqIO.read(f'/app/data/raw/{acc}.fasta','fasta').seq)
from Bio.Align import PairwiseAligner
aligner=PairwiseAligner();aligner.mode='global';aligner.match_score=2;aligner.mismatch_score=-1;aligner.open_gap_score=-5;aligner.extend_gap_score=-1
maps={}
for other in ['P23458','O60674','P52333']:
 a=aligner.align(seqs['P29597'],seqs[other])[0];mp={}
 for (us,ue),(os_,oe) in zip(*a.aligned):
  for i in range(ue-us):mp[us+i+1]=os_+i+1
 maps[other]=mp
contact_pos=sorted(set(int(x) for x in r.protein_resnum))
seqrows=[]
for pos in contact_pos:
 row={'TYK2_pos':pos,'TYK2_aa':seqs['P29597'][pos-1]}
 for other in maps:
  q=maps[other].get(pos);row[other+'_pos']=q;row[other+'_aa']=seqs[other][q-1] if q else None
 seqrows.append(row)
pd.DataFrame(seqrows).to_csv(OUT+'/contact_sequence_comparison.csv',index=False);print('\nSEQ COMP');print(pd.DataFrame(seqrows).to_string(index=False))
