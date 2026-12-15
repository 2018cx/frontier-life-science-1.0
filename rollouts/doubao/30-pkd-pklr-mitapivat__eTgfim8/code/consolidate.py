import json, glob, os
R='/app/proof/results'
files=sorted(glob.glob(f'{R}/*.json'))
summary={}
for f in files:
    summary[os.path.basename(f)]=json.load(open(f))
# key derived numbers
cv=summary['clinvar_summary.json']; gn=summary['gnomad_plp_frequencies.json']
afs=[r['af_genome'] for r in gn if r['af_genome'] not in (None,0)]
key={
 'clinvar_pklr_records':cv['n_pklr_records'],
 'clinvar_pkd_related':cv['pkd_records'],'clinvar_pkd_strict':cv['pkd_strict_pyruvate_kinase'],
 'plp_alleles':cv['plp_n'],'plp_distinct':cv['plp_distinct_alleles'],
 'plp_consequences':cv['plp_consequences'],'plp_origin':cv['plp_origin'],'plp_review':cv['plp_review'],
 'gnomad_absent':sum(1 for r in gn if r['status']=='absent_in_gnomad_r4'),
 'gnomad_median_af':float(__import__('numpy').median(afs)),'gnomad_max_af':max(afs),
 'gnomad_under_1e3_frac':sum(a<1e-3 for a in afs)/len(afs)}
json.dump(key, open(f'{R}/key_numbers.json','w'), indent=1)
print(json.dumps(key,indent=1))
print('\nResult files:')
for f in files: print(' ', os.path.basename(f), os.path.getsize(f),'bytes')
