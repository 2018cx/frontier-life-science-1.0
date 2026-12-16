from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from scipy.spatial.distance import cdist
from rdkit import Chem
from rdkit.Chem import Descriptors,inchi
import numpy as np,csv,gzip,xml.etree.ElementTree as ET
from pathlib import Path
p=Path('data/raw'); ccd=MMCIF2Dict(str(p/'68H.cif')); desc=dict(zip(ccd['_pdbx_chem_comp_descriptor.type'],ccd['_pdbx_chem_comp_descriptor.descriptor'])); a=Chem.SDMolSupplier(str(p/'sdf2'))[0]; b=inchi.MolFromInchi(desc['InChI']); print('identity',inchi.MolToInchiKey(a),inchi.MolToInchiKey(b),Chem.FindMolChiralCenters(a,includeUnassigned=True),Chem.FindMolChiralCenters(b), 'g/mol',round(Descriptors.MolWt(a),3));
for m in [a,b]: Chem.RemoveStereochemistry(m)
assert Chem.MolToSmiles(a)==Chem.MolToSmiles(b)
seqs={n:str(SeqIO.read(p/(n+'.fasta'),'fasta').seq) for n in ['adrb2','adrb1']};
aligner=PairwiseAligner();aligner.substitution_matrix=substitution_matrices.load('BLOSUM62');aligner.open_gap_score=-10;aligner.extend_gap_score=-.5
aln=aligner.align(seqs['adrb2'],seqs['adrb1'])[0]; beta1={i+1:(j+1,seqs['adrb1'][j]) for i,j in zip(*aln.indices) if min(i,j)>=0}
keys=['label_entity_id','label_asym_id','auth_asym_id','auth_seq_id','label_comp_id','label_atom_id','type_symbol','Cartn_x','Cartn_y','Cartn_z']; allhits=[]
for pdb,lig,receptor in [('7DHI','68H','P07550'),('7DHR','5FW','P07550'),('6H7M','68H','P07700'),('2Y04','68H','P07700')]:
 d=MMCIF2Dict(str(p/(pdb+'.cif'))); ent=d['_struct_ref.entity_id'][d['_struct_ref.pdbx_db_accession'].index(receptor)];
 atoms=[r for r in zip(*(d['_atom_site.'+k] for k in keys)) if r[6] not in ('H','D')]; rec=[r for r in atoms if r[0]==ent]; l=[r for r in atoms if r[4]==lig];
 print(pdb,d['_exptl.method'],d.get('_em_3d_reconstruction.resolution',d['_refine.ls_d_res_high']),'receptor',ent,sorted(set(r[2] for r in rec)), 'ligands',sorted(set((r[1],r[2],r[3]) for r in l)))
 for chain in sorted(set(r[2] for r in rec)):
  pr=[r for r in rec if r[2]==chain]; lc=[r for r in l if r[2]==chain];dist=cdist(np.array([r[7:] for r in lc],float),np.array([r[7:] for r in pr],float)); closest={}
  for i,j in zip(*np.where(dist<=4)):
   num=int(pr[j][3]); key=(num,pr[j][4]); pair=(dist[i,j],pr[j][5],lc[i][5],pr[j][6]+lc[i][6]);
   if key not in closest or pair<closest[key]: closest[key]=pair
  for (num,aa),payload in sorted(closest.items()):
   x=[pdb,chain,num,aa,*payload,beta1.get(num) if receptor=='P07550' else None];allhits.append(x); print(*x[:4],f'{x[4]:.2f}',*x[5:]);
  if receptor=='P07550': print('contacts identical in aligned human ADRB1',sum(seqs['adrb2'][n-1]==beta1.get(n,(None,None))[1] for n,a in closest),'/',len(closest))
with open('analysis/tables/structure_contacts.csv','w') as f:
 w=csv.writer(f);w.writerow(['pdb','chain','auth_number','residue','A','residue_atom','ligand_atom','elements','aligned_human_ADRB1']);w.writerows(allhits)
r=ET.fromstring(gzip.open(p/'7dhi_validation.xml.gz').read());print('EM validation global', {k:r.find('Entry').get(k) for k in ['Q_score','contour_level_primary_map']});print('ligand',[(e.get('residue_inclusion'),e.get('Q_score')) for e in r.iter('ModelledSubgroup') if e.get('resname')=='68H'])
