import json,gzip,os
# Print the primary audited numbers from saved outputs so the report's key claims have one reproducible check.
checks={}
air=json.load(open('/app/analysis/output/airway_expression_summary.json'))
checks['airway']=[{ 'gse':s['gse'], 'n':s['n'], 'ADRB2_median':s['genes']['ADRB2']['median_all'], 'ADRB1_median':s['genes']['ADRB1']['median_all'], 'ADRB2_nz':s['genes']['ADRB2']['nz'], 'ADRB1_nz':s['genes']['ADRB1']['nz'], 'ADRB2_gt_ADRB1':s['upsets']['ADRB2>gt_ADRB1'], 'ADRB2_gt_CHRM3':s['upsets']['ADRB2>gt_CHRM3']} for s in air['series']]
meta=json.load(open('/app/analysis/output/asthma_meta_adrb2.json'))
checks['asthma_meta']={'tested':meta['tested'],'fdr05':meta['fdr05'],'ADRB2':meta['controls']['ADRB2'],'ADRA1D':meta['controls']['ADRA1D']}
for name,path in [('GSE58434','/app/analysis/output/GSE58434_albuterol_gene_stats.json'),('GSE52778','/app/analysis/output/GSE52778_albuterol_gene_stats.json')]:
 r=json.load(open(path)); checks[name]={'tested':len(r),'fdr05':sum(x['fdr']<0.05 for x in r),'p05':sum(x['p']<0.05 for x in r)}
 for g in ['ADRB2','RGS2','PDE4B','DUSP1','SPRY2','NR4A1','KCNMA1','MYLK','ACTA2']:
  z=[x for x in r if x['gene']==g]
  if z: checks[name][g]={k:z[0][k] for k in ['mean_log2fc','p','fdr','n_up','n_down']}
checks['GSE94335']=json.load(open('/app/analysis/output/GSE94335_ADRB2_budesonide.json'))
checks['gwas']=json.load(open('/app/analysis/output/gwas_adrb2_exonic.json'))
checks['structure']={'7DHI':json.load(open('/app/analysis/output/pdb_compound_contacts.json'))['7DHI']['n_contacts_4p5A'],'jaccard':json.load(open('/app/analysis/output/structure_comparison.json'))['ADRB2_salbutamol_vs_isoprenaline_jaccard']}
checks['gnomad']=json.load(open('/app/analysis/output/gnomad_constraint.json'))['ADRB2']
checks['gtex']=json.load(open('/app/analysis/output/gtex_compare.json'))
# confirm report exists and contains the exact key ratios
rep=open('/app/proof/report.md').read()
checks['report_bytes']=len(rep.encode())
for s in ['4.66-fold','13.91-fold','90.58-fold','2.31 A','3.26 A','37,557 genes']:
 checks['contains_'+s]=s in rep
print(json.dumps(checks,indent=2))
json.dump(checks,open('/app/analysis/output/final_claim_audit.json','w'),indent=2)
