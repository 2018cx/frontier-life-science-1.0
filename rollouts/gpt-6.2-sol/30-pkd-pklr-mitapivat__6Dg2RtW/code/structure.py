import json, gzip
from xml.etree import ElementTree as ET
from pathlib import Path
from collections import Counter
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import numpy as np
from scipy.spatial.distance import cdist
from rdkit import Chem
import requests
P=Path('data')
key=json.loads((P/'drug').read_text())['PropertyTable']['Properties'][0]
chem=requests.get('https://data.rcsb.org/rest/v1/core/chemcomp/WV2',timeout=20); chem.raise_for_status(); chem=chem.json()['rcsb_chem_comp_descriptor']
print('PubChem',key['CID'],key['InChIKey'],'PDB WV2',chem['InChIKey'],'same canonical molecule by RDKit',Chem.MolToInchiKey(Chem.MolFromSmiles(key['SMILES']))==Chem.MolToInchiKey(Chem.MolFromSmiles(chem['SMILES_stereo'])))
seq=str(SeqIO.read(P/'protein','fasta').seq)
refs={k: next(f.qualifiers['translation'][0] for f in SeqIO.read(P/f'pk_{k}.gb','genbank').features if f.type=='CDS') for k in ('r','l')}
a=PairwiseAligner();a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-5;a.extend_gap_score=-.1
cols='group_PDB type_symbol label_comp_id auth_asym_id auth_seq_id label_seq_id Cartn_x Cartn_y Cartn_z occupancy B_iso_or_equiv label_alt_id label_asym_id'.split()
for entry in ['8xfd','9wdo','9wdq','9wdr','9wdt','2vgb','4ip7']:
 d=MMCIF2Dict(str(P/(entry+'.cif')))
 pol=''.join(d['_entity_poly.pdbx_seq_one_letter_code_can'][0].split());aln=a.align(seq,pol)[0]; indexes=aln.indices; mapping={q+1:t+1 for t,q in zip(*indexes) if t>=0 and q>=0}; diffs=[f'{seq[t]}{t+1}{pol[q]}' for t,q in zip(*indexes) if t>=0 and q>=0 and seq[t]!=pol[q]]
 print('\n',entry,'method',d['_exptl.method'][0],'resolution',d['_refine.ls_d_res_high'][0],'uniprot',d.get('_struct_ref.pdbx_db_accession'),'alignment',aln.counts().identities,len(mapping),'UniProt length',len(seq),'construct length',len(pol),'construct differences',diffs,'exact RefSeq isoform match',[k for k,t in refs.items() if t==pol])
 rows=[r for r in zip(*(d['_atom_site.'+c] for c in cols)) if r[1] not in ('H','D') and r[11] in ('.','A')]
 atom=lambda rr: np.array([r[6:9] for r in rr],float)
 prot=[r for r in rows if r[0]=='ATOM' and r[5].isdigit()]; xyz=atom(prot)
 pockets=[]
 for lid in ['WV2','FBP','PGA','ADN','MG']:
  lrows=[r for r in rows if r[2]==lid]; groups={r[12] for r in lrows}
  if lrows: print(lid,'copies',len(groups),'occupancy',sorted(set(r[9] for r in lrows)), 'B-factor median',round(float(np.median([float(r[10]) for r in lrows])),1))
  for g in sorted(groups):
   sub=[r for r in lrows if r[12]==g]; dist=cdist(atom(sub),xyz).min(axis=0)
   contacts={(r[3],mapping.get(int(r[5])),r[2]) for r,x in zip(prot,dist) if x<=4}
   pockets.append((lid,g,{i[1] for i in contacts}))
   if lid=='WV2':
    sep={k:round(float(cdist(atom(sub),atom(rr)).min()),2) for k in ['FBP','MG'] if (rr:=[r for r in rows if r[2]==k])}
    print('WV2',g,len(sub),'heavy atoms, nearest protein',round(float(dist.min()),2),'4A contacts',sorted(contacts),'nearest FBP/Mg',sep)
 if entry=='8xfd': ref=set.union(*(p[2] for p in pockets if p[0]=='WV2'))
 if entry=='9wdo':
  rref=set.union(*(p[2] for p in pockets if p[0]=='WV2'))
  print('PK-R / PK-L contact overlap',len(rref&ref),len(rref),len(ref))
  for pos in (479,486,488,510):
   rp=[r for r in prot if mapping.get(int(r[5]))==pos]; lig=[r for r in rows if r[2]=='WV2']; print('nearest WV2 to WT residue',pos,round(float(cdist(atom(rp),atom(lig)).min()),2) if rp else 'not modeled')
 if entry in ('8xfd','2vgb','4ip7'):
  for typ in {p[0] for p in pockets}-{'WV2'}:
   ctrl=set.union(*(p[2] for p in pockets if p[0]==typ)); print('8XFD WV2 pocket vs',typ,'overlap',sorted(ref&ctrl),'control positions',sorted(ctrl))
   if entry!='8xfd': print('9WDO WV2 pocket vs',typ,'overlap',sorted(rref&ctrl))

for e,stat in [("8xfd","rscc"),("9wdo","Q_score")]:
 tree=ET.parse(gzip.open(P/f"{e}_validation.xml.gz"))
 tags=list(tree.iter("ModelledSubgroup"))
 print(e,stat,"drug values",[float(z.get(stat)) for z in tags if z.get("resname")=="WV2"],"protein median",np.median([float(z.get(stat)) for z in tags if z.get("seq") and z.get(stat) and z.get("resname")!="WV2"]))
