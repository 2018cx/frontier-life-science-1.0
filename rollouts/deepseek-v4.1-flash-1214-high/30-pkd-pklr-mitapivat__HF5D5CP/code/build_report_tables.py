#!/usr/bin/env python3
"""Create a compact, auditable summary of all report metrics from saved raw records."""
import json, re, gzip, pathlib
import numpy as np, pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.stats import fisher_exact

DATA=pathlib.Path('/app/data'); OUT=pathlib.Path('/app/analysis')
summary={}

# Drug identity / PDB ligand identity
pc=json.load(open(DATA/'pubchem_mitapivat.json'))
summary['drug']={'cid':pc['cid'],**pc['properties']['PropertyTable']['Properties'][0]}
wv2=open(DATA/'WV2.cif').read()
summary['drug']['pdb_component_name']='mitapivat' if '_chem_comp.name                                  mitapivat' in wv2 else 'check'
summary['drug']['pdb_inchikey']='XAYGBKHKBBXDAK-UHFFFAOYSA-N' if 'XAYGBKHKBBXDAK-UHFFFAOYSA-N' in wv2 else 'check'

# ClinVar record-level counts
cl=json.load(open(DATA/'clinvar_pklr_esummary.json'))
recs=[]
for uid,v in cl.items():
    if uid=='uids':continue
    g=v.get('germline_classification',{})
    traits=[x.get('trait_name','') for x in g.get('trait_set',[])]
    recs.append({'uid':uid,'title':v.get('title',''),'classification':g.get('description',''),
                 'traits':'|'.join(traits),
                 'deficiency':'Deficiency of pyruvate kinase' in traits,
                 'hyperactivity':any('hyperactivity' in t.lower() for t in traits)})
cdf=pd.DataFrame(recs)
summary['clinvar']={
 'total_records':len(cdf),
 'explicit_deficiency_records':int(cdf.deficiency.sum()),
 'explicit_hyperactivity_records':int(cdf.hyperactivity.sum()),
 'both_deficiency_hyperactivity':int((cdf.deficiency&cdf.hyperactivity).sum()),
 'hyperactivity_only':int((cdf.hyperactivity&~cdf.deficiency).sum()),
 'plp_all':int(cdf.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']).sum()),
 'plp_deficiency':int(cdf.loc[cdf.deficiency,'classification'].isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']).sum()),
 'vus_all':int(cdf.classification.eq('Uncertain significance').sum()),
 'conflicting_all':int(cdf.classification.eq('Conflicting classifications of pathogenicity').sum()),
}
summary['key_clinvar']=cdf[cdf.uid.isin(['1511','1510','292806','1687614','3031439','4913982','1187215'])].to_dict('records')

# gnomAD variant counts and constraint
gv=json.load(open(DATA/'gnomad_pklr_v4.json'))['data']['gene']['variants']
acs=[]
for v in gv:
    ac=sum((v.get(k) or {}).get('ac',0) or 0 for k in ['exome','genome'])
    an=sum((v.get(k) or {}).get('an',0) or 0 for k in ['exome','genome'])
    acs.append((v['variant_id'],ac,an))
summary['gnomad']={'n_variants':len(gv),'ac_zero':sum(a==0 for _,a,_ in acs),'ac_one':sum(a==1 for _,a,_ in acs),
                   'af_lt_1e_4':sum((a/an<1e-4) if an else True for _,a,an in acs),
                   'r510q_coordinate_count':next(({'variant_id':i,'ac':a,'an':an,'af':a/an} for i,a,an in acs if i=='1-155291845-C-T'),None)}
gc=json.load(open(DATA/'gnomad_pklr_constraint_clinvar.json'))['data']['gene']['gnomad_constraint']
summary['gnomad']['constraint']=gc

# GTEx v8 expression
gt=json.load(open(DATA/'gtex_gtex_v8_PKLR.json'))['data']
vals={x['tissueSiteDetailId']:x['median'] for x in gt}
summary['gtex_v8']={'n_tissues':len(vals),'liver_tpm':vals.get('Liver'),'whole_blood_tpm':vals.get('Whole_Blood'),
                    'liver_over_blood':vals['Liver']/vals['Whole_Blood'],
                    'tissues_ge_1_tpm':sorted([k for k,v in vals.items() if v>=1])}

# Structure metadata
summary['structures']={}
for p in ['8XFD','9WDO','9WDQ','9WDR','9WDT']:
    e=json.load(open(DATA/f'rcsb_{p}_entry_{p}.json'))
    pe=json.load(open(DATA/f'rcsb_{p}_polymer_entity_{p}_1.json'))
    summary['structures'][p]={'method':e['exptl'][0]['method'],'resolution_A':e['rcsb_entry_info'].get('resolution_combined'),
                              'nonpolymer_entities':e['rcsb_entry_info'].get('nonpolymer_entity_count'),
                              'polymer_description':pe['rcsb_polymer_entity']['pdbx_description'],
                              'uniprot_ids':pe['rcsb_polymer_entity_container_identifiers'].get('uniprot_ids')}
# Ligand copies and computed contacts
copies=pd.read_csv(OUT/'structure_ligand_copies.csv')
summary['structure_ligand_copies']=copies.to_dict('records')
contacts=pd.read_csv(OUT/'structure_residue_contacts.csv')
summary['residue_contacts']=contacts.to_dict('records')
summary['ligand_rmsd']=pd.read_csv(OUT/'ligand_rmsd.csv').to_dict('records')

# RefSeq / site mapping and ClinVar pocket enrichment (R isoform = NM_000298.6)
site_dict={}
for p in ['8XFD','9WDO','9WDQ','9WDR','9WDT']:
    site_dict[p]=sorted(contacts[contacts.structure==p].resid.unique().tolist())
summary['mitapivat_sites_5A_label_numbering']=site_dict
cv=[]
for uid,v in cl.items():
    if uid=='uids':continue
    m=re.search(r'\(p\.([A-Za-z]+)(\d+)',v.get('title',''))
    if m:
        cls=v['germline_classification']['description']
        cv.append({'uid':uid,'position':int(m.group(2)),'title':v['title'],'classification':cls,
                   'plp':cls in ['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic']})
cv=pd.DataFrame(cv)
S=set(site_dict['9WDO'])
a=int(cv.loc[cv.position.isin(S),'plp'].sum()); n1=int(cv.position.isin(S).sum())
b=int(cv.loc[~cv.position.isin(S),'plp'].sum()); n2=int((~cv.position.isin(S)).sum())
odds,pval=fisher_exact([[a,n1-a],[b,n2-b]])
summary['pocket_clinvar']={'site_size_residues':len(S),'site_records':n1,'site_plp':a,'outside_records':n2,'outside_plp':b,
                           'odds_ratio':odds,'fisher_p':pval,'pocket_positions':sorted(S)}
summary['pocket_clinvar_records']=cv[cv.position.isin(S)].to_dict('records')
# sensitivity cutoffs from exact structure arrays
d=MMCIF2Dict(gzip.open(DATA/'pdb'/'9WDO.cif.gz','rt'))
keys=['_atom_site.group_PDB','_atom_site.label_entity_id','_atom_site.label_seq_id','_atom_site.label_asym_id','_atom_site.label_comp_id','_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z','_atom_site.label_alt_id']
prot=[];ligs={}
for v in zip(*[d[k] for k in keys]):
    g,e,s,ch,c,x,y,z,alt=v
    if alt not in ('?','A','.'):continue
    xyz=np.array([float(x),float(y),float(z)])
    if g=='ATOM' and e=='1':prot.append((int(s),xyz))
    elif g=='HETATM' and c=='WV2':ligs.setdefault(ch,[]).append(xyz)
for cutoff in [4.0,5.0,6.0]:
    S=set(s for s,xyz in prot if min(np.linalg.norm(xyz-l) for ls in ligs.values() for l in ls)<=cutoff)
    a=int(cv.loc[cv.position.isin(S),'plp'].sum());n1=int(cv.position.isin(S).sum())
    b=int(cv.loc[~cv.position.isin(S),'plp'].sum());n2=int((~cv.position.isin(S)).sum())
    odds,pval=fisher_exact([[a,n1-a],[b,n2-b]])
    summary.setdefault('pocket_cutoff_sensitivity',{})[str(cutoff)]={'n_residues':len(S),'n_records':n1,'plp':a,'or':odds,'p':pval}

# PubChem PKLR activation assay endpoints (raw concise tables)
assays=[]
for aid in [1696504,2061040]:
    tab=json.load(open(DATA/f'pubchem_aid_{aid}_concise.json'))['Table']
    cols=tab['Columns']['Column']
    for r in tab['Row']:
        row=dict(zip(cols,r['Cell']))
        if row['CID']=='59634741':assays.append(row)
summary['pubchem_assays']=assays
# Ensure unique raw rows are represented
summary['pubchem_assay_raw_ids']={str(aid):sorted(json.load(open(DATA/f'pubchem_mita_aids.json')) & set()) for aid in []}
summary['pklr_assay_intersection']=sorted(set(json.load(open(DATA/'pubchem_pklr_aids.json')) ) & set(json.load(open(DATA/'pubchem_mita_aids.json'))))
summary['pklr_assay_union']=len(set(json.load(open(DATA/'pubchem_pklr_aids.json')) ) | set(json.load(open(DATA/'pubchem_mita_aids.json'))))
summary['pklr_only_assay_count']=len(json.load(open(DATA/'pubchem_pklr_aids.json')))
summary['mitapivat_only_assay_count']=len(json.load(open(DATA/'pubchem_mita_aids.json')))

json.dump(summary,open(OUT/'report_summary.json','w'),indent=2,default=lambda x:x.item() if hasattr(x,'item') else list(x))
print(json.dumps({k:summary[k] for k in ['drug','clinvar','gnomad','gtex_v8','pocket_clinvar','pocket_cutoff_sensitivity','pklr_assay_intersection','pklr_only_assay_count','mitapivat_only_assay_count']},indent=2,default=str))
