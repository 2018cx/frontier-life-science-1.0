import pandas as pd,json
exp=pd.read_csv('/app/analysis/urate_p_lt_1e-5.tsv',sep='\t')
exp['p']=pd.to_numeric(exp.p_value,errors='coerce')
cand=exp[exp.p<1e-6]
keys=set()
for _,r in cand.iterrows():
 base=f"{int(r.chromosome)}_{int(r.base_pair_location)}_"
 keys.add(base+str(r.effect_allele)+'_'+str(r.other_allele))
 keys.add(base+str(r.other_allele)+'_'+str(r.effect_allele))
print('candidate instruments',len(cand),'ordered keys',len(keys),flush=True)
chunks=[]; total=0
for chunk in pd.read_csv('/app/analysis/raw_gwas/GCST90428600.tsv',sep='\t',chunksize=500000,dtype={'chromosome':'int8','base_pair_location':'int32','effect_allele':'category','other_allele':'category','rs_id':'string'}):
 total+=len(chunk)
 k=chunk.chromosome.astype(str)+'_'+chunk.base_pair_location.astype(str)+'_'+chunk.effect_allele.astype(str)+'_'+chunk.other_allele.astype(str)
 mask=k.isin(keys)
 if mask.any(): chunks.append(chunk.loc[mask].copy())
out=pd.concat(chunks,ignore_index=True)
out.to_csv('/app/analysis/gout_matched_instruments.tsv',sep='\t',index=False)
summary={'candidate_exposure_variants_p_lt_1e_6':len(cand),'ordered_or_swapped_keys':len(keys),'gout_rows_scanned':total,'matched_gout_rows':len(out),'unique_gout_keys':int((out.chromosome.astype(str)+'_'+out.base_pair_location.astype(str)+'_'+out.effect_allele.astype(str)+'_'+out.other_allele.astype(str)).nunique()),'matched_gout_p_ge_1e_5':int((pd.to_numeric(out.p_value,errors='coerce')>=1e-5).sum())}
json.dump(summary,open('/app/analysis/gout_match_summary.json','w'),indent=2)
print(json.dumps(summary,indent=2))
