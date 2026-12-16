import json,pandas as pd,re,os
out={}
# GWAS
g=pd.read_csv('/app/analysis/results/GCST90984669_TYK2_200kb.tsv',sep='\t')
r=g[g.rsid=='rs34536443'].iloc[0]
out['gwas_2025']={'study':'GCST90984669','cases':39358,'controls':821298,'variant':'rs34536443 P1104A','position':int(r.base_pair_location),'effect_allele':r.effect_allele,'other_allele':r.other_allele,'beta':float(r.beta),'se':float(r.standard_error),'eaf':float(r.effect_allele_frequency),'p':float(r.p_value),'or':float(__import__('math').exp(r.beta))}
old=pd.read_csv('/app/analysis/data/GCST005527.tsv.gz',sep='\t');x=old[old.rsid=='rs34536443'].iloc[0]
out['gwas_2012']={'study':'GCST005527','variant':'rs34536443 P1104A','beta':float(x.beta),'se':float(x.se),'p':float(x.p),'or':float(x.OR)}
# burden
b=json.load(open('/app/analysis/results/tyk2_burden_summary.json'))
out['burden_self_report']=next(z for z in b['self_report']['TYK2'] if z['effect_allele']=='M3.1');out['burden_self_report']['gene_rank']=b['self_report']['TYK2_gene_rank'];out['burden_self_report']['gene_bh_q']=b['self_report']['TYK2_gene_bh_q'];out['burden_self_report']['tests']=b['self_report']['tests']
# DMS
d=json.load(open('/app/analysis/results/tyk2_dms_analysis.json'))
out['dms_P1104A']={'abundance':d['variants']['p.Pro1104Ala']['00001271-a-1'],'ifn100_rep1':d['variants']['p.Pro1104Ala']['00001270-a-6'],'ifn100_rep2':d['variants']['p.Pro1104Ala']['00001270-a-9']}
out['dms_controls']={'abundance_missense_median':d['score_sets']['00001271-a-1']['missense_median'],'abundance_stop_median':d['score_sets']['00001271-a-1']['stop_median'],'ifn100_missense_median':d['score_sets']['00001270-a-6']['missense_median'],'ifn100_stop_median':d['score_sets']['00001270-a-6']['stop_median'],'ifn100_abundance_spearman':d['score_sets']['00001270-a-6']['spearman_abundance']}
# conditional
out['conditional']=json.load(open('/app/analysis/results/tyk2_conditional.json'))
# trials
out['trials']=json.load(open('/app/analysis/results/psoriasis_trials_analysis.json'))
# drug identity and structure
out['chemical_identity']=json.load(open('/app/analysis/results/chemical_identity.json'))
out['structure']=json.load(open('/app/analysis/results/structure_summary.json'))
# qHTS
q=json.load(open('/app/analysis/results/ncgc_jak_qhts_analysis.json'))
out['qhts']={'primary':{'aid':1645849,'n_compounds':q['1645849']['n_compounds'],'n_quantified':q['1645849']['n_quantified'],'rank':q['1645849']['target_rank_by_submitted_ac50_among_quantified'],'replicates':[{'submitted_ac50_uM':z['submitted_ac50_uM'],'fit':z['independent_4pl_fit']} for z in q['1645849']['target']['replicates']]},
 'viability':{'aid':1645850,'replicates':[{'x_uM':z['x_uM'],'y':z['y_pct_activity'],'submitted_ac50_uM':z['submitted_ac50_uM']} for z in q['1645850']['target']['replicates']]}}
out['recombinant_TYK2_assay']=json.load(open('/app/analysis/results/aid2284501_reference_summary.json'))
out['pocket']=json.load(open('/app/analysis/results/jak_pocket_comparison.json'))
# patent OCR row 52
ocr=json.load(open('/app/analysis/results/patent_page40_ocr.json'))
texts=[z['text'] for z in ocr]
i=texts.index('52');out['patent_example52']={'example':52,'IL23_Kit225_IC50_uM':float(texts[i+1]),'IFNa_Kit225_IC50_uM':float(texts[i+2]),'source':'KR20150081339A PDF page 40, OCR'}
json.dump(out,open('/app/analysis/results/evidence_summary.json','w'),indent=1)
print(json.dumps(out,indent=1))
