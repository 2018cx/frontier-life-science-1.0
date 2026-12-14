import json,pandas as pd,numpy as np
j=json.load(open('/app/analysis/gnomad_gnomad_r2_1_XDH_GRCh37.json'))
vs=j['data']['gene']['variants']
u=pd.read_csv('/app/analysis/urate_XDH_region.tsv',sep='\t'); g=pd.read_csv('/app/analysis/gout_XDH_region.tsv',sep='\t')
def index(df):
 d={}
 for _,r in df.iterrows():
  k=(int(r.chromosome),int(r.base_pair_location),frozenset([str(r.effect_allele),str(r.other_allele)]))
  d.setdefault(k,r)
 return d
ui=index(u); gi=index(g)
rows=[]
for v in vs:
 tc=v.get('transcript_consequence') or {}
 if tc.get('lof')!='HC': continue
 ex=v.get('exome') or {}; gen=v.get('genome') or {}; joint=v.get('joint') or {}
 ac=(joint.get('ac') if joint.get('ac') is not None else (ex.get('ac') or 0)+(gen.get('ac') or 0))
 an=(joint.get('an') if joint.get('an') is not None else (ex.get('an') or 0)+(gen.get('an') or 0))
 af=(joint.get('ac')/joint.get('an') if joint.get('an') else ((ex.get('ac') or 0)+(gen.get('ac') or 0))/((ex.get('an') or 0)+(gen.get('an') or 0)))
 k=(int(v['chrom']),int(v['pos']),frozenset([v['ref'],v['alt']]))
 ur=ui.get(k); gr=gi.get(k)
 rows.append({'variant_id':v['variant_id'],'rsids':','.join(v.get('rsids') or []),'chrom':v['chrom'],'pos':v['pos'],'ref':v['ref'],'alt':v['alt'],'gnomad_ac':ac,'gnomad_an':an,'gnomad_af':af,'hgvsc':tc.get('hgvsc'),'hgvsp':tc.get('hgvsp'),'consequence_terms':','.join(tc.get('consequence_terms') or []),'in_urate_file':ur is not None,'urate_p':ur.p_value if ur is not None else None,'urate_beta':ur.beta if ur is not None else None,'urate_eaf':ur.effect_allele_frequency if ur is not None else None,'in_gout_file':gr is not None,'gout_p':gr.p_value if gr is not None else None,'gout_beta':gr.beta if gr is not None else None,'gout_rsid':gr.rs_id if gr is not None else None})
df=pd.DataFrame(rows); df.to_csv('/app/analysis/xdh_lof_gwas_matches.tsv',sep='\t',index=False)
summary={'gnomad_version':'r2.1','reference_genome':'GRCh37','xdh_variants_total':len(vs),'high_confidence_lof':len(df),'high_confidence_lof_af_lt_1e-4':int((df.gnomad_af<1e-4).sum()),'lof_matched_in_urate_file':int(df.in_urate_file.sum()),'lof_matched_in_gout_file':int(df.in_gout_file.sum()),'lof_matched_in_both':int((df.in_urate_file&df.in_gout_file).sum()),'min_urate_p_among_matched_lof':float(pd.to_numeric(df.urate_p,errors='coerce').min()),'min_gout_p_among_matched_lof':float(pd.to_numeric(df.gout_p,errors='coerce').min())}
json.dump(summary,open('/app/analysis/xdh_lof_gwas_summary.json','w'),indent=2)
print(json.dumps(summary,indent=2))
print(df[df.in_urate_file|df.in_gout_file].sort_values('gnomad_af').to_string(index=False,max_colwidth=60))
