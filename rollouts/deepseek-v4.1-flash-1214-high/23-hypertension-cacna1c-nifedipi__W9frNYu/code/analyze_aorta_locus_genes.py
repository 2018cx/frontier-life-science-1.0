import pandas as pd,json
bp=pd.read_csv('/app/analysis/raw/GCST006624_SBP_CACNA1C_locus.tsv',sep='\t')
j=json.load(open('/app/analysis/raw/gtex_aorta_region_all_significant.json'))['singleTissueEqtl']; mp=json.load(open('/app/analysis/raw/ensembl_grch37_aorta_region_map.json'))
rows=[]
for z in j:
 m=mp.get(z['snpId'],{}).get('mappings',[{}])[0]; pos=m.get('start'); h=bp[bp.pos==pos]
 if not pos or len(h)!=1: continue
 b=h.iloc[0]; alt=z['variantId'].split('_')[3].lower()
 be=b.Effect if b.Allele1.lower()==alt else (-b.Effect if b.Allele2.lower()==alt else None)
 if be is None: continue
 rows.append({'rsid':z['snpId'],'pos_grch37':pos,'gene':z['geneSymbol'],'expression_nes':z['nes'],'expression_p':z['pValue'],'SBP_effect':be,'SBP_p':b.P,'direction_concordant':z['nes']*be>0})
d=pd.DataFrame(rows); d.to_csv('/app/analysis/output/aorta_locus_gene_matches.csv',index=False)
g=d.groupby('gene').agg(matched_eqtl_variants=('rsid','size'),SBP_genomewide=('SBP_p',lambda x:(x<5e-8).sum()),direction_concordant=('direction_concordant','sum'),best_SBP_p=('SBP_p','min'),best_expression_p=('expression_p','min')).sort_values('SBP_genomewide',ascending=False)
print(g.to_string())
print('total eqtl rows',len(j),'matched',len(d))
