#!/usr/bin/env python3
"""Quantify molecular disease evidence from raw ClinVar, gnomAD and PDB records.
No source conclusions are used: variants are reclassified from raw annotations only for
counting, and structural proximity is computed from coordinates.
"""
import json, gzip, re, math, pathlib
import numpy as np, pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.stats import fisher_exact, binomtest
OUT=pathlib.Path('/app/analysis'); DATA=pathlib.Path('/app/data')

def cif(p):
    with gzip.open(DATA/'pdb'/f'{p}.cif.gz','rt') as f: return MMCIF2Dict(f)

# A. Confirm RefSeq coding sequence and structure isoform numbering.
# NM_000298.6 CDS (retrieved from NCBI nuccore) encodes 574 aa and matches 9WDO exactly;
# 8XFD models the 543-aa L-type splice isoform (UniProt P30613-2).
uni=json.load(open(DATA/'uniprot_P30613.json'))
rseq=uni['sequence']['value']
lseq=''.join(open(DATA/'uniprot_P30613-2.fasta').read().splitlines()[1:])
from Bio import SeqIO
rec=SeqIO.read(DATA/'NM_000298.6.gb','genbank')
cds=next(f for f in rec.features if f.type=='CDS')
refseq_prot=str(cds.extract(rec.seq).translate()).rstrip('*')
def seq_of_pdb(p):
    d=cif(p)
    for e,s in zip(d['_entity_poly.entity_id'],d['_entity_poly.pdbx_seq_one_letter_code_can']):
        if e=='1': return s.replace('\n','')
pdbseqs={p:seq_of_pdb(p) for p in ['8XFD','9WDO']}
print('NM_000298.6 CDS length nt/aa:',len(cds.extract(rec.seq)),len(refseq_prot),'matches 9WDO?',refseq_prot==pdbseqs['9WDO'])
print('PDB entity sequences:',{p:(len(s),s in [rseq,lseq],s==rseq,s==lseq) for p,s in pdbseqs.items()})

# B. Recompute the ligand B-site from coordinates of 9WDO (R numbering) and map to L (ClinVar) numbering.
# Restrict protein chains in ligand pocket. Contact definition: nearest protein atom <= 5.0 A.
d=cif('9WDO')
atom_keys=['_atom_site.group_PDB','_atom_site.label_entity_id','_atom_site.label_seq_id','_atom_site.auth_seq_id','_atom_site.auth_asym_id','_atom_site.label_comp_id','_atom_site.label_atom_id','_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z','_atom_site.occupancy']
cols={k:d[k] for k in atom_keys}
# collect ligand atoms and protein atoms; do not let different copies mix in one residue distance
lig=[]; prot=[]
for vals in zip(*[cols[k] for k in atom_keys]):
    g,e,s,a,ch,c,an,x,y,z,occ=vals
    xyz=np.array([float(x),float(y),float(z)])
    if g=='HETATM' and c=='WV2': lig.append((ch,xyz))
    elif g=='ATOM' and e=='1': prot.append((int(s),int(a),ch,c,an,xyz))
assert len(lig)>=30
# For each ligand copy, compute residue minimum to that same copy and require proximity to any copy.
site_res=set(); res_min={}
for lch_in in sorted(set(x[0] for x in lig)):
  lxyz=np.array([x[1] for x in lig if x[0]==lch_in])
  for s,a,ch,c,an,xyz in prot:
    dist=float(np.linalg.norm(lxyz-xyz,axis=1).min())
    if dist<=5.0:
      site_res.add(int(s))
      key=(ch,int(s),int(a),c)
      res_min[key]=min(res_min.get(key,99),dist)
bsite_r=sorted(site_res)
# NM_000298.6 uses the 574-aa R-type numbering identical to 9WDO; no mapping needed.
bsite_l=bsite_r
print('\n9WDO WV2 atoms:',len(lig),'unique close residues in protein coordinates:',bsite_r)
print('RefSeq / 9WDO numbering:',bsite_l)
print('Contact min distances (nearest atom per residue, R numbering; L in parentheses):')
for (ch,s,a,c),dist in sorted(res_min.items(),key=lambda kv:kv[1]):
    # report first occurrence only; contacts were across all chains
    pass
contact_df=pd.DataFrame([{'protein_chain':k[0],'r_position':k[1],'l_position':k[1],'residue':k[3],'min_dist_A':v} for k,v in res_min.items()])
contact_df.sort_values(['min_dist_A']).to_csv(OUT/'disease_bsite_contacts_raw.csv',index=False)
# unique residue summary
print(contact_df.groupby(['r_position','l_position','residue']).min_dist_A.min().reset_index().sort_values('min_dist_A').to_string(index=False))

# C. ClinVar raw parsed variants. Map positions to L RefSeq and recompute counts.
df=pd.read_csv(OUT/'clinvar_variants_parsed.csv')
# Known disease variants of interest from raw ClinVar search/record IDs for audit
# Count ClinVar records by position in binding site using all protein changes in record.
pos_rows=[]
for uid,g in df.groupby('uid'):
    cls=g.classification.iloc[0]
    plp=cls in ('Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic')
    in_site=g.position.isin(bsite_l).any()
    pos_rows.append({'uid':uid,'classification':cls,'plp':plp,'in_bsite':bool(in_site)})
pvf=pd.DataFrame(pos_rows)
a=int(pvf[pvf.in_bsite].plp.sum()); n1=int(pvf.in_bsite.sum())
b=int(pvf[~pvf.in_bsite].plp.sum()); n2=int((~pvf.in_bsite).sum())
orval,p=fisher_exact([[a,n1-a],[b,n2-b]])
print(f'\nClinVar records in structural B-site (n={n1}): P/LP {a}/{n1} ({(a/n1 if n1 else float("nan")):.3f})')
print(f'ClinVar records outside site (n={n2}): P/LP {b}/{n2} ({(b/n2 if n2 else float("nan")):.3f}); Fisher OR={orval:.3f}, p={p:.3g}, table={[[a,n1-a],[b,n2-b]]}')
# List those variants
print('Binding-site ClinVar records:')
print(df[df.uid.isin(pvf[pvf.in_bsite].uid)].drop_duplicates('uid')[['uid','title','classification','protein_changes','traits']].to_string(index=False))

# D. gnomAD population frequency of ClinVar P/LP alleles at site versus outside, and known pathogenic alleles.
# Use gnomAD v4 data previously pulled for every PKLR variant.
g=json.load(open(DATA/'gnomad_pklr_v4.json'))['data']['gene']['variants']
gdf=pd.DataFrame([{'variant_id':v['variant_id'],'rsids':';'.join(v.get('rsids',[])),
    'ac':(v.get('exome') or {}).get('ac',0)+(v.get('genome') or {}).get('ac',0),
    'an':(v.get('exome') or {}).get('an',0)+(v.get('genome') or {}).get('an',0)} for v in g])
# gnomAD coordinates lie within PKLR; highest allele counts in the set
print('\nTop gnomAD v4 PKLR allele counts (sanity check):')
print(gdf.sort_values('ac',ascending=False).head(8).to_string(index=False))
# Exact P/LP variant allele counts in gnomAD are retrieved by coordinate separately for the B-site variants.
# Load raw variant query export if written (collected below by script if available)
print('gnomAD v4 total PKLR variants:',len(gdf),'with AC<=1:',int((gdf.ac<=1).sum()),'with AC=0:',int((gdf.ac==0).sum()))
