import os,json,gzip,xml.etree.ElementTree as ET,collections,re
from pathlib import Path
os.chdir(Path(__file__).resolve().parent)
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors
import gemmi as g,numpy as np,pandas as pd
from scipy.spatial.distance import cdist,pdist
from Bio import SeqIO
from scipy.spatial.transform import Rotation
pub,via=[Chem.MolFromMolFile(f+'.sdf') for f in ['sildenafil','VIA']];key=Chem.MolToInchiKey(pub)
for mol in [pub,via]: print(Chem.MolToInchiKey(mol),Chem.MolToSmiles(mol),rdMolDescriptors.CalcMolFormula(mol),mol.GetNumHeavyAtoms())
assert Chem.MolToSmiles(pub)==Chem.MolToSmiles(via)
T=pd.DataFrame(json.load(open('tau_structures.json'))['P10636']);V=pd.DataFrame(json.load(open('via_list.json'))['VIA']);tau=set(T.pdb_id);drug=set(V.pdb_id);hum=set(T.loc[T.tax_id==9606,'pdb_id']);print('all tau, taxonomy 9606, VIA, joint',len(tau),len(hum),sorted(drug),tau&drug);print('taxonomy labels',T.groupby('tax_id').pdb_id.nunique());print(T[T.tax_id==9606].groupby('experimental_method').pdb_id.nunique());print('non9606-only',tau-hum)
def load(x):return g.cif.read('cifs/'+x+'.cif.gz').sole_block()
rec=[];alllig=set();seq=str(SeqIO.read('P10636-8.fasta','fasta').seq);core=seq[305:378];print(len(seq),core)
for x in sorted(tau|drug):
 b=load(x);assert b.name.lower()==x;comp=set(b.find_values('_atom_site.label_comp_id'));lig=comp.intersection(b.find_values('_pdbx_entity_nonpoly.comp_id'))-{'HOH','DOD'};alllig|=lig
 rec.append([x,x in tau,x in hum,x in drug,'VIA' in comp,','.join(sorted(lig)),','.join(b.find_values('_struct_ref.pdbx_db_accession')),g.cif.as_string(b.find_value('_struct.title')).replace('\n',' ')])
I=pd.DataFrame(rec,columns='pdb tau human via_index via_atoms ligands uniprot title'.split());I.to_csv('tables/pdb_index.csv',index=False);assert (I.via_index==I.via_atoms).all();print('modeled VIA, tau and VIA, human tau with non-water nonpolymer',I.via_atoms.sum(),(I.tau&I.via_atoms).sum(),(I.human&I.ligands.ne('')).sum());print('human via structures');print(I[I.via_index].to_string(index=False));print('tau ligands',sorted(set(','.join(I[I.tau].ligands).split(','))))
# check alternative component IDs (including exact connectivity) against CCD
hits=set();n=0;seen=set()
with gzip.open('components.cif.gz','rb') as f:
 for line in f:
  if line.startswith(b'data_'):code=line[5:].strip().decode();seen.add(code)
  if key[:14].encode() in line or b'sildenafil' in line.lower():hits.add(code)
print('CCD',len(seen),'candidates',sorted(hits),'unrecognized nonpolymers',sorted(alllig-seen));assert hits=={'VIA'}
fold='5o3l 5o3t 6hre 6hrf 6nwp 6nwq 6gx5 6tjo 6tjx 7p65 7p66 7p6d 7mkg 8fug'.split();coor={};
for x in fold:
 b=load(x);m=g.make_structure_from_block(b)[0];aa=[r for r in m['A'] if 306<=r.seqid.num<=378 and r.get_ca()];assert ''.join(g.find_tabulated_residue(r.name).one_letter_code for r in aa)==core;coor[x]=np.array([r.get_ca().pos.tolist() for r in aa]);print(x,b.find_value('_em_3d_reconstruction.resolution'),I.loc[I.pdb==x,'title'].item())
def rmsd(a,b):
 a=a-a.mean(0);b=b-b.mean(0);return Rotation.align_vectors(a,b)[1]/np.sqrt(len(a))
mask=pdist(np.arange(len(core))[:,None])>=5
rows=[]
for x,a in coor.items():
 for y,b in coor.items():
  c1=(pdist(a)<8)&mask;c2=(pdist(b)<8)&mask;rows.append([x,y,rmsd(a,b) if x!=y else 0,np.sqrt(((pdist(a)-pdist(b))**2).mean()),sum(c1&c2)/sum(c1|c2)])
M=pd.DataFrame(rows,columns=['ref','mobile','CA_RMSD','distance_RMSD','contact_Jaccard']);M.to_csv('tables/folds.csv',index=False);print(M[M.ref=='5o3l'].round(3).to_string(index=False));print('AD among first four max',M[M.ref.isin(fold[:4])&M.mobile.isin(fold[:4])].CA_RMSD.max());
rows=[];site=[]
for x in sorted(drug)+['8fug']:
 b=load(x);m=g.make_structure_from_block(b)[0];ligand='VIA' if x in drug else 'Y9H';valid={}
 if x in drug:
  valid={(t.get('chain'),t.get('resnum')):t.attrib for t in ET.parse(gzip.open(x+'_validation.xml.gz')).iter('ModelledSubgroup') if t.get('resname')=='VIA'}
 prot=[(c.name,r.name,str(r.seqid),a.name,a.pos.tolist()) for c in m for r in c if r.entity_type==g.EntityType.Polymer for a in r if not a.is_hydrogen() and a.occ>0 and a.altloc in ('\x00','A')];pcoord=np.array([t[-1] for t in prot])
 for c in m:
  for r in c:
   if r.name!=ligand:continue
   atoms=[a for a in r if not a.is_hydrogen() and a.occ>0 and a.altloc in ('\x00','A')];dist=cdist([a.pos.tolist() for a in atoms],pcoord);pairs=np.argwhere(dist<=4.0);near=sorted(set(prot[j][:3] for i,j in pairs));v=valid.get((c.name,str(r.seqid)),{})
   rows.append([x,ligand,c.name,r.seqid.num,b.find_value('_refine.ls_d_res_high') or b.find_value('_em_3d_reconstruction.resolution'),len(atoms),min(a.occ for a in atoms),len(near),len(pairs),dist.min(),v.get('rscc'),v.get('ligand_geometry_outlier',''),','.join(''.join(e) for e in near)])
   for i,j in pairs:site.append([x,c.name,r.seqid.num,atoms[i].name,*prot[j][:-1],dist[i,j]])
 if x in ['1udt','1tbf','2h42','1xos']:
  acc=b.find_value('_struct_ref.pdbx_db_accession');fasta=SeqIO.read(acc+'.fasta','fasta');rs=list(m[0].get_polymer());print(x,fasta.description,'exact PDB-number matches',sum(g.find_tabulated_residue(r.name).one_letter_code==fasta.seq[r.seqid.num-1] for r in rs),'/',len(rs))
C=pd.DataFrame(rows,columns='pdb lig chain num resolution heavy min_occ n_res n_pairs mindist rscc geom_flag contacts'.split());C.to_csv('tables/complexes.csv',index=False);print(C[C.pdb!='8fug'].round(3).to_string(index=False));print('8FUG',len(C[C.pdb=='8fug']));print(C[C.pdb=='8fug'].head(1).to_string(index=False));pd.DataFrame(site,columns='pdb ligand_chain ligand_num atom chain aa position atom_p distance'.split()).to_csv('tables/contacts.csv',index=False)
