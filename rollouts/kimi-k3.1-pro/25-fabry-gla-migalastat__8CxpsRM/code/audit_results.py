from pathlib import Path
import json, hashlib, collections
import numpy as np,pandas as pd,gemmi
# Header counts finalized before geometry
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from Bio import Align
from rdkit import Chem
ROOT=Path('/app');RAW=ROOT/'data/raw';DER=ROOT/'data/derived'
# independent genomic/meta checks
seq=''.join((RAW/'uniprot_P06280.fasta').read_text().splitlines()[1:])
ref=SeqIO.read(RAW/'NM_000169.3.gb','genbank')
cds=next(f for f in ref.features if f.type=='CDS')
print('identity_NP_P06280',cds.qualifiers['translation'][0]==seq,'aa',len(seq),'nt',len(str(cds.extract(ref.seq))))
# ClinVar duplicates from different gene transcript fields de-dup on accession itself protein projections retained only canonical matching
records=[]
for b in json.loads((RAW/'clinvar_gla_esummary.json').read_text()):
 for uid in b.get('result',{}).get('uids',[]):
  r=b['result'][uid]
  if any(g['symbol']=='GLA' and g['geneid']=='2717' for g in r['genes']):records.append(r)
print('GLA_records',len(records),'review',collections.Counter(r['germline_classification']['review_status'] for r in records if r['germline_classification']['description'] in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']))
print('P/LP',sum(r['germline_classification']['description'] in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'] for r in records),'Fabry_named',sum('fabr' in ';'.join(t['trait_name'].lower() for t in r['germline_classification']['trait_set']) for r in records))
miss=pd.read_csv(DER/'ClinVar_GLA_missense_all.tsv',sep='\t')
plp=miss[miss.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])]
# valid short polar group all geometric no H in coordinate file raw contacts both copies
pol=pd.read_csv(DER/'GLA_DGJ_short_polar_contacts.tsv',sep='\t')
print('same_chain_polar_atoms',len(pol));print(pol.to_csv(index=False))
# all pocket raw contacts measured and rare-positive mechanistically possible P/LP not direct rescue
ct=pd.read_csv(DER/'GLA_DGJ_contacts_le5_0A.tsv',sep='\t');same=ct[ct.ligand.str[0]==ct.protein_chain]
for rn in ['A','B']:
 print('pocket5A',rn,sorted(set(same[(same.distance<=5)&(same.ligand.str[0]==rn)].position)))
print('P/LP pocket 5A site counts',len(plp[plp.pos.isin(same[same.distance<=5].position)]),'positions',plp[plp.pos.isin(same[same.distance<=5].position)].pos.nunique())
# identity direct DGJ vs PubChem equal regular full Inchi not canonical string 001 variant
for path in ['pubchem_migalastat.sdf','DGJ_ideal.sdf']:
 mol=Chem.MolFromMolFile(str(RAW/path),removeHs=False)
 print(path,Chem.MolToSmiles(Chem.RemoveHs(Chem.Mol(mol))),Chem.MolToInchi(mol),Chem.MolToInchiKey(mol))
# identity search and sequential retrieval no curated target query
ids=[x['identifier'] for x in json.loads((RAW/'rcsb_DGJ_InChI_key_search.json').read_text())['result_set']]
print('PDB exact InChIKey IDs',ids)
for p in ids:
 st=gemmi.read_structure(str(RAW/f'{p}.cif'));st.setup_entities();m=st[0]
 print(p,'DGJ copies',sum(r.name=='DGJ' for ch in m for r in ch))
# resolutions auth complete transaction checks crypt space name asym 3pass.
for p in ['3S5Y','3TV8','3HG2','3GXN','3GXP','3GXT','4DO5']:
 b=gemmi.cif.read(str(RAW/f'{p}.cif')).sole_block()
 st=gemmi.read_structure(str(RAW/f'{p}.cif'));st.setup_entities();m=st[0]
 print(p,'resolution',b.find_value('_refine.ls_d_res_high'),'spacegroup',b.find_value('_symmetry.space_group_name_H-M'),'ligands',[(ch.name,r.name,r.seqid.num) for ch in m for r in ch if r.name in ['DGJ','NOJ','SO4']])
 if p=='3TV8':
  mutation=next(str(row[1]) for row in b.find('_entity.',['id','pdbx_mutation']) if str(row[0])=='1')
  residues=[r.name for ch in ['A','B'] for r in m[ch] if r.entity_type.name=='Polymer' and r.seqid.num==170]
  assert mutation=='D170A' and residues==['ALA','ALA']
  print('3TV8 engineered construct',mutation,'modeled residue 170 chains A/B',residues)
# align to authoritative ref sequence and retain no own direct inference
for p in ['3S5Y','3GXN','3HG2','1R46']:
 b=gemmi.cif.read(str(RAW/f'{p}.cif')).sole_block();t=b.find('_pdbx_poly_seq_scheme.',['mon_id','auth_seq_num','pdb_strand_id']);m=0;c=0
 for i in range(len(t)):
  r=[str(t[i][j]) for j in range(3)]
  if r[2]!='A' or r[1] in ['?','-']:continue
  c+=1
  if gemmi.find_tabulated_residue(r[0]).one_letter_code.upper()!=seq[int(r[1])-1]:m+=1
 print('PDB_reference_mismatch',p,c,m)
# enforced crystal all atom diffs only D direct apo vs bound matched same-number group
def load(p):
 s=gemmi.read_structure(str(RAW/f'{p}.cif'));s.setup_entities();return s[0]
def ca(p):
 m=load(p); return {r.seqid.num:r.find_atom('CA','*').pos for r in m['A'] if r.entity_type.name=='Polymer' and r.find_atom('CA','*')}
for other in ['3GXN','1R46','3HG2','3TV8']:
 p='3S5Y';a=ca(p);b=ca(other);sites=sorted(set(a)&set(b));p1=[a[x] for x in sites];p2=[b[x] for x in sites];sp=gemmi.superpose_positions(p1,p2)
 d=[(sp.transform.apply(p2[i])-p1[i]).length() for i in range(len(sites))]
 print('CA_aligned',p,other,'n',len(sites),'RMSD',sp.rmsd,'max',max(d),'max_residue',sites[np.argmax(d)])
 for site in [92,93,134,170,203,231]:
  rr1=next(r for r in load(p)['A'] if r.entity_type.name=='Polymer' and r.seqid.num==site);rr2=next(r for r in load(other)['A'] if r.entity_type.name=='Polymer' and r.seqid.num==site)
  for aname in ['CA','CB','OD1']:
   aa=rr1.find_atom(aname,'*');bb=rr2.find_atom(aname,'*')
   if aa and bb: print('local',other,site,aname,(sp.transform.apply(bb.pos)-aa.pos).length())
# core map constant-check potential automatic fails if raw changed dataset retrieval current versions
rho=pd.read_csv(DER/'GLA_3S5Y_electron_density_sample.csv')
print('map_linear_interpolation',rho.groupby('class').rho.agg(['min','mean','max']).to_string())
# Exposure putative only isolated monomer; H added BioPDB assigns value not PDB explicit H. clear not biological oligomer interface
sasa=pd.read_csv(DER/'GLA_pathogenic_site_monomerSASA.tsv',sep='\t')
print('monomer_chainA_surface_numeich',len(sasa),'P/LP sites via relASA <=.2,.2-.5,>.5',[len(sasa[(sasa.PLP_variants>0)&(sasa.ratio_reference_ASA<=.2)]),len(sasa[(sasa.PLP_variants>0)&(sasa.ratio_reference_ASA>.2)&(sasa.ratio_reference_ASA<=.5)]),len(sasa[(sasa.PLP_variants>0)&(sasa.ratio_reference_ASA>.5)])])
# NAGA raw sequence match map and coordinate counter-evidence shared measurement
q=seq;t=''.join((RAW/'uniprot_P17050.fasta').read_text().splitlines()[1:])
aln=PairwiseAligner(substitution_matrix=Align.substitution_matrices.load('BLOSUM62'),mode='global',open_gap_score=-11,end_gap_score=-1).align(q,t)[0]
pairs=[(aln.indices[0,i],aln.indices[1,i]) for i in range(aln.indices.shape[1]) if aln.indices[0,i]>=0 and aln.indices[1,i]>=0 and aln.indices[0,i]<len(q) and aln.indices[1,i]<len(t)]
ident=sum(q[x]==t[y] for x,y in pairs)
print('GLA_NAGA_global_aligned',len(pairs),'identity',ident,'fraction',ident/len(pairs),'aligningsites',[(x+1,y+1,q[x],t[y]) for x,y in pairs if x+1 in [92,93,134,170,203,227,231]])
for p in ['3S5Y','3TV8','4DO5']:
 st=gemmi.read_structure(str(RAW/f'{p}.cif'));st.setup_entities();m=st[0];print('NAGA/DGJ-selection',p,[(ch.name,r.name,r.seqid.num) for ch in m for r in ch if r.name=='DGJ'])
# manifest values nonConclusion gene ids statements source raw checksums
for path in ['uniprot_P06280.fasta','NM_000169.3.gb','pubchem_migalastat.sdf','DGJ_ideal.sdf','clinvar_gla_esummary.json','3S5Y.cif','3TV8.cif','4DO5.cif','3GXN.cif','3HG2.cif','3S5Y.ccp4']:
 p=RAW/path; print('sha256',path,hashlib.sha256(p.read_bytes()).hexdigest())
