import pandas as pd,json
v=json.load(open('/app/analysis/raw/gnomad_763073.json'))['data']['gene']['variants']
lof=[x for x in v if x['lof']=='HC']
print('Raw gnomAD gene rows',len(v),'HC LOF annotations',len(lof),'HC pLoF hom_sum',sum(x['joint']['homozygote_count'] for x in lof))
print('max_AF',max(x['joint']['ac']/x['joint']['an'] for x in v if x['joint']['an']))
print('no>1%',not any(x['joint']['an'] and x['joint']['ac']/x['joint']['an']>.01 for x in v))
g=json.load(open('/app/analysis/raw/gtex_v8_SLC5A2.json'))['data']
lv=next(x for x in g if x['tissueSiteDetailId']=='Heart_Left_Ventricle')['median'];kid=next(x for x in g if x['tissueSiteDetailId']=='Kidney_Cortex')['median']
print('GTEx v8 Kidney/LV',kid/lv)
cm=next(c for d in json.load(open('/app/analysis/raw/gtex_sn_ENSG00000140675.12.json'))['data'] if d['tissueSiteDetailId']=='Heart_Left_Ventricle' for c in d['cellTypes'] if c['cellType']=='Myocyte (cardiac)')
print('CM positive',cm['count'],'CM negative nuclei',cm['numZeros'],'ratio',cm['count']/(cm['count']+cm['numZeros']))
d=pd.read_csv('/app/analysis/raw/pubchem_assay_441048_concise.csv');a=pd.read_csv('/app/analysis/raw/pubchem_assay_441050_concise.csv')
x=d[d.CID==9887712]['Activity Value [uM]'].iloc[0];y=a[a.CID==9887712]['Activity Value [uM]'].iloc[0]
print('Assay SGLT2/SGLT1',x,y,'measured ratio',y/x)
pc=json.load(open('/app/analysis/raw/dapagliflozin_identity.json'))['PropertyTable']['Properties'][0];rc=json.load(open('/app/analysis/raw/rcsb_LE6_chemcomp.json'))['rcsb_chem_comp_descriptor']
print('Same InChIKey',pc['InChIKey'],rc['InChIKey'],'identical',pc['InChIKey']==rc['InChIKey'])
ct=pd.read_csv('/app/analysis/tables/8HEZ_contacts.tsv',sep='\t');print('total contact residues',ct[ct.contact_4A].residue.nunique(),'atoms in candidate table',len(ct))
print('State returns all RMSD',json.load(open('/app/analysis/tables/structural_states.json')))
