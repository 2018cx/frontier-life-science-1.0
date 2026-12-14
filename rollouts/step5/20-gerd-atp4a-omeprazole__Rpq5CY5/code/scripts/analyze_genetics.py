import json
from pathlib import Path
import numpy as np
import pandas as pd

DATA=Path('/app/data'); OUT=Path('/app/analysis/outputs'); OUT.mkdir(exist_ok=True)
manifest=pd.read_csv(DATA/'finngen_R13_manifest.tsv',sep='\t').set_index('phenocode')
genes={
    'ATP4A':{'chrom':19,'start':35549339,'end':35563658},
    'ATP4B':{'chrom':13,'start':113648804,'end':113658198},
}
endpoints=['K11_REFLUX','K11_PULC','K11_GASTRODUOULC','K11_GULC','K11_DULC']
rows=[]
for ep in endpoints:
    d=pd.read_csv(DATA/f'finngen_R13_{ep}_ATP4_loci.tsv',sep='\t')
    for gene,g in genes.items():
        x=d[(d['#chrom']==g['chrom']) & (d['pos']>=g['start']-10000) & (d['pos']<=g['end']+10000)].copy()
        x=x.sort_values('pval')
        best=x.iloc[0]
        beta=float(best.beta);se=float(best.sebeta);p=float(best.pval)
        rows.append({
            'endpoint':ep,'phenotype':manifest.loc[ep,'phenotype'],'cases':int(manifest.loc[ep,'num_cases']),'controls':int(manifest.loc[ep,'num_controls']),
            'gene':gene,'variants_tested':len(x),'rsid':best.rsids,'chrom':int(best['#chrom']),'pos':int(best.pos),'ref':best.ref,'alt':best.alt,
            'beta':beta,'se':se,'odds_ratio':float(np.exp(beta)),'or_ci_low':float(np.exp(beta-1.96*se)),'or_ci_high':float(np.exp(beta+1.96*se)),
            'p_value':p,'bonferroni_p_within_gene_plus10kb':min(1.0,p*len(x)),'genomewide_significant':p<5e-8,'locuswide_significant':min(1.0,p*len(x))<0.05,
            'af_alt':float(best.af_alt),'af_cases':float(best.af_alt_cases),'af_controls':float(best.af_alt_controls),
        })
summary=pd.DataFrame(rows)
summary.to_csv(OUT/'finngen_atp4_locus_summary.csv',index=False)

expression={}
for gene in genes:
    p=json.load(open(DATA/f'gtex_{gene}_median_expression_v8.json'))['data']
    e=pd.DataFrame(p).sort_values('median',ascending=False)
    stomach=float(e[e.tissueSiteDetailId=='Stomach']['median'].iloc[0])
    other=e[e.tissueSiteDetailId!='Stomach']
    top_other=other.iloc[0]
    expression[gene]={
        'dataset':'gtex_v8','stomach_median_tpm':stomach,'highest_nonstomach_tissue':top_other.tissueSiteDetailId,
        'highest_nonstomach_median_tpm':float(top_other['median']),'stomach_fold_over_highest_nonstomach':stomach/float(top_other['median']),
        'tissues_with_measurements':len(e),
    }

eqtl={}
for gene in genes:
    counts={}
    for ver in ['v8','v10']:
        p=json.load(open(DATA/f'gtex_{gene}_stomach_eqtl_{ver}.json'))
        counts[ver]=len(p.get('data',[]))
    region=json.load(open(DATA/f'gtex_{gene.lower()}_region_eqtl_v8.json'))['singleTissueEqtl']
    counts['region_v8_rows']=len(region)
    counts['region_v8_genes']=len(set(i['geneSymbol'] for i in region))
    counts['region_v8_target_rows']=sum(i['geneSymbol']==gene for i in region)
    eqtl[gene]=counts

result={
    'source':'FinnGen R13 raw summary statistics; GTEx v8/v8 significant stomach eQTL API; Ensembl GRCh38 coordinates',
    'gene_coordinates':genes,
    'locus_summary':rows,
    'gtex_median_expression':expression,
    'gtex_stomach_eqtls':eqtl,
    'interpretation_guardrail':'Bonferroni correction uses all tested variants in gene plus 10 kb; it is conservative under LD. No colocalization or Mendelian randomization is claimed without a target-expression instrument.',
}
(OUT/'genetics_summary.json').write_text(json.dumps(result,indent=2))
print(summary[['endpoint','gene','variants_tested','rsid','odds_ratio','or_ci_low','or_ci_high','p_value','bonferroni_p_within_gene_plus10kb']].to_string(index=False))
print('\nGTEx expression:',json.dumps(expression,indent=2))
print('GTEx eQTL counts:',json.dumps(eqtl,indent=2))
