"""Query gnomAD r4 MYH7 variants and cross-reference exact protein changes.

The GraphQL response is saved unchanged.  The query is a population-data
control, not a source of a curated disease conclusion.
"""
import json, os, re, requests, netutil
import pandas as pd
D='/app/data'
q='''query { gene(gene_symbol:"MYH7", reference_genome:GRCh38) { gene_id symbol variants(dataset:gnomad_r4) { variant_id pos ref alt exome { ac an af filters } genome { ac an af filters } transcript_consequence { hgvsp major_consequence is_canonical transcript_id } } } }'''
cache=D+'/gnomad_MYH7_variants_raw.json'
try:
    r=requests.post('https://gnomad.broadinstitute.org/api',json={'query':q},timeout=300)
    r.raise_for_status(); raw=r.json()
    json.dump(raw,open(cache,'w'),indent=1)
except Exception as e:
    # The API is rate limited; the unchanged response from the same query is
    # retained locally so the analysis remains reproducible.
    print('gnomAD API unavailable; using cached response:',repr(e))
    raw=json.load(open(cache))
rows=[]
for x in raw['data']['gene']['variants']:
 tc=x.get('transcript_consequence') or {}
 rows.append({'variant_id':x['variant_id'],'pos':x['pos'],'ref':x['ref'],'alt':x['alt'],
  'exome_ac':(x.get('exome') or {}).get('ac'),'exome_an':(x.get('exome') or {}).get('an'),'exome_af':(x.get('exome') or {}).get('af'),
  'genome_ac':(x.get('genome') or {}).get('ac'),'genome_an':(x.get('genome') or {}).get('an'),'genome_af':(x.get('genome') or {}).get('af'),
  'hgvsp':tc.get('hgvsp'),'major_consequence':tc.get('major_consequence'),'is_canonical':tc.get('is_canonical'),'transcript_id':tc.get('transcript_id')})
g=pd.DataFrame(rows); g.to_csv(D+'/gnomad_MYH7_variants.tsv',sep='\t',index=False)
# exact pocket substitutions from the ClinVar analysis
c=pd.read_csv(D+'/clinvar_MYH7_unique.tsv',sep='\t',low_memory=False)
pat=re.compile(r'p\.\(?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2}|Ter|=)'); ex=c.Name.str.extract(pat); c['pchange']=ex[0].fillna('')+ex[1].fillna('')+ex[2].fillna(''); c.loc[c.pchange=='','pchange']=None
c['hcm']=c.PhenotypeList.fillna('').str.contains('hypertrophic cardiomyopathy',case=False,regex=False); c['plp']=c.ClinicalSignificance.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])
g['pchange']=g.hgvsp.str.replace('p.','',regex=False)
pocket=['Pro710Ala','Pro710His','Pro710Ser','Arg712Gly','Arg712Ser']
x=c[c.pchange.isin(pocket)].merge(g[['variant_id','pchange','exome_ac','exome_an','exome_af','genome_ac','genome_an','genome_af','major_consequence']],on='pchange',how='left')
x.to_csv(D+'/gnomad_pocket_variant_crossref.tsv',sep='\t',index=False)
summary={'n_gnomad_variants':len(g),'n_with_hgvsp':int(g.hgvsp.notna().sum()),'pocket_changes':pocket,'pocket_exact_matches':int(x.variant_id.notna().sum()),'pocket_rows':x[['Name','pchange','variant_id','exome_ac','exome_af','genome_ac','genome_af']].to_dict('records')}
json.dump(summary,open(D+'/gnomad_pocket_variant_summary.json','w'),indent=2)
print(json.dumps(summary,indent=2))
