"""Build compact, reproducible summaries of regional GWAS and eQTL results."""
import csv, json, math
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
ROOT=Path('/app'); TABLES=ROOT/'analysis/tables'; RAW=ROOT/'data/raw'; FIGURES=ROOT/'analysis/figures'
def read_tsv(path):
 with open(path,newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def read_receptor_tsv(path):
 fields=['molecular_trait_id','chromosome','position','ref','alt','variant','ma_samples','maf','pvalue','beta','se','type','ac','an','r2','gene_id','gene_id2','median_tpm','rsid']
 with open(path,newline='') as f:return list(csv.DictReader(f,fieldnames=fields,delimiter='\t'))
def write_tsv(path,rows):
 with open(path,'w',newline='') as f:
  w=csv.DictWriter(f,fieldnames=sorted(set().union(*(r.keys() for r in rows))),delimiter='\t',extrasaction='ignore');w.writeheader();w.writerows(rows)
minima=read_tsv(TABLES/'gwas_minima.tsv')
for r in minima:r['p']=float(r['p']);r['bonferroni']=min(1.0,float(r['bonferroni']))
write_tsv(TABLES/'gwas_window_minima_numeric.tsv',minima)
print('WINDOW MINIMA (Bonferroni column is adjusted p, not supplied P)')
for r in minima:print({k:r[k] for k in ['study','region','n_variants','min_snp','p','bonferroni']})
lead_ids=['rs1496162','rs5242','rs1003194','rs11893893'];leads=[]
for study in ['GCST90000016','GCST90129450','GCST90475837']:
 for region in ['CALCA','CALCRL']:
  for row in read_tsv(TABLES/f'{study}_{region}_region.tsv'):
   if row['rsid'] in lead_ids:leads.append({'study':study,'region':region,**row})
write_tsv(TABLES/'gwas_lead_same_variant.tsv',leads)
print('\nSAME-VARIANT LEAD ROWS')
for r in leads:print({k:r.get(k) for k in ['study','rsid','position','effect_allele','other_allele','odds_ratio','beta','p_value','eaf','case_af','control_af']})
meta={
'GCST90000016':{'cohort':'GERA + UKB','phenotype':'Migraine','cases':28066,'controls':509643,'build':'GRCh38'},
'GCST90129450':{'cohort':'UKB','phenotype':'Migraine','cases':21586,'controls':189874,'build':'GRCh38'},
'GCST90077745':{'cohort':'UKB exome','phenotype':'Migraine','cases':14131,'controls':317623,'build':'GRCh38'},
'GCST90475837':{'cohort':'MVP','phenotype':'Migraine (PheCode 340)','cases':31836,'controls':405831,'build':'GRCh38'},
'GCST90102553':{'cohort':'UKBB; earlier IHGC; 23andMe; GeneRISK; HUNT','phenotype':'Migraine','cases':102084,'controls':771257,'build':'GRCh37'}}
json.dump(meta,open(TABLES/'study_metadata.json','w'),indent=2)
ihgc=read_tsv(RAW/'IHGC2021_genome_wide_sig.txt');selected_ihgc=[r for r in ihgc if r['rs_number'] in lead_ids]
write_tsv(TABLES/'IHGC_selected_leads.tsv',selected_ihgc)
for region,(c,a,b) in {'CALCA':('11',14988214,14993900),'CALCRL':('2',188207856,188313187),'RAMP1':('2',238767536,238820756)}.items():
 win=[r for r in ihgc if r['chromosome']==c and a-1000000<=int(r['position'])<=b+1000000]
 print(f'IHGC significant-only archive: {region}, {len(win)} significant variants in gene +/-1 Mb')
print('\nIHGC SELECTED LEADS (build37)')
for r in selected_ihgc:print({k:r[k] for k in ['rs_number','position','reference_allele','other_allele','beta','se','p.value','effects','q_p-value','n_studies']})
aorta=read_tsv(TABLES/'GTEx_aorta_gene_CALCA_region.tsv');aorta_leads=[r for r in aorta if r['gene_id']=='ENSG00000110680' and r['rsid'] in lead_ids[:3]]
write_tsv(TABLES/'GTEx_aorta_CALCA_GWAS_lead_eQTL.tsv',aorta_leads)
print('\nGTEx v10 artery aorta, QTD000131, CALCA nominal lead-variant eQTLs')
for r in aorta_leads:print({k:r[k] for k in ['gene_id','rsid','ref','alt','beta','pvalue','maf','median_tpm']})
for gene in ['ENSG00000110680','ENSG00000175868','ENSG00000188487']:
 rr=[r for r in aorta if r['gene_id']==gene];print('Aorta gene',gene,'variant rows',len(rr))
 if rr:
  b=min(rr,key=lambda r:float(r['pvalue']));print({k:b[k] for k in ['rsid','position','pvalue','beta','median_tpm']})
receptor_rows=[]
for gene,fn in [('ENSG00000064989','GTEx_aorta_CALCRL_cc.tsv'),('ENSG00000132329','GTEx_aorta_RAMP1_cc.tsv')]:
 rows=read_receptor_tsv(TABLES/fn);rr=[r for r in rows if r['molecular_trait_id']==gene]
 if rr:
  b=min(rr,key=lambda r:float(r['pvalue']));receptor_rows.append(b)
  print('Aorta receptor QTL',gene,'variant rows',len(rr),'best',{k:b[k] for k in ['rsid','position','pvalue','beta','median_tpm']})
 else:print('Aorta receptor QTL: no rows for',gene,'in this window extract; no inference about expression is made')
write_tsv(TABLES/'GTEx_aorta_receptor_nominal_best.tsv',receptor_rows)
rare_rows=read_tsv(TABLES/'GCST90077745_EUR_CALCRL_region.tsv');rare=next(r for r in rare_rows if r['rsid']=='rs1398909122')
eaf=float(rare['eaf']);se=float(rare['standard_error']);log_or=math.log(float(rare['odds_ratio']))
print('\nRARE VARIANT');print('CALCRL row',rare);print('regional Bonferroni',len(rare_rows)*float(rare['p_value']))
print('Wald 95% CI',math.exp(log_or-1.96*se),math.exp(log_or+1.96*se));print('Fisher z consistency',log_or/se)
print('2*UKB total N * EA frequency =',2*331754*eaf,'alleles, not observed carriers; sparse count and allele orientation mean no case allocation')
print('The previously considered reversed-EAF speculative harmonization calculation is deliberately NOT used as evidence')
mvp_leads=[r for r in leads if r['study']=='GCST90475837' and r['rsid'] in ['rs1496162','rs5242','rs1003194']]
for r in mvp_leads:
 ca,cb=float(r['case_af']),float(r['control_af']);nc,nn=int(r['num_cases']),int(r['num_controls'])
 print('MVP AF check',r['rsid'],'effect_allele',r['effect_allele'],'effect AF',r.get('eaf'),'case',ca,'control',cb,'Cases',nc,'controls',nn,'abstract alleles',2*nc*ca,2*nn*cb)
ld_rows=read_tsv(TABLES/'CALCA_1000G_EUR_ld.tsv');ld_selected=[]
for a,b in [('rs1496162','rs11023404'),('rs1496162','rs7948017'),('rs1496162','rs7927199'),('rs1496162','rs7942597'),('rs5242','rs10832337'),('rs5242','rs1553005'),('rs5242','rs3781719'),('rs1003194','rs1573541'),('rs1003194','rs7395042')]:
 ld_selected.extend([r for r in ld_rows if {r['variation1'],r['variation2']}=={a,b}])
write_tsv(TABLES/'CALCA_LD_selected.tsv',ld_selected)
print('\n1000GENOMES phase3 EUR selected LD')
for r in ld_selected:print(r)
credible=read_tsv(TABLES/'GTEx_aorta_ENSG00000188487_credible.tsv')
print('\nINSC credible set rows',len(credible),'positions',min(int(r['position']) for r in credible),max(int(r['position']) for r in credible),'largest PIP',max(float(r['pip']) for r in credible))
print('This file was extracted from QTD000131 for INSC only; it does not test CALCB.')
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False})
fig,axes=plt.subplots(2,1,figsize=(8.0,6.4),constrained_layout=True)
studies=[('GCST90000016','Choquet: GERA + UKB','CALCA/CALCB overlap; G/A odds ratios refer to supplied effect/other alleles'),('GCST90129450','Zorina: UKB','Different analysis, entirely overlapping UKB source; not independent replication')]
for ax,(study,title,subtitle) in zip(axes,studies):
 rows=read_tsv(TABLES/f'{study}_CALCA_region.tsv');pos=[int(r['position'])/1e6 for r in rows];p=[float(r['p_value']) for r in rows];is_lead=[r['rsid'] in lead_ids for r in rows]
 ax.scatter([x for x,l in zip(pos,is_lead) if not l],[-math.log10(v) for v,l in zip(p,is_lead) if not l],s=4,color='#8298A9',alpha=.6,linewidths=0)
 ax.scatter([x for x,l in zip(pos,is_lead) if l],[-math.log10(v) for v,l in zip(p,is_lead) if l],s=22,color='#B23B3B',linewidths=0)
 ax.axhline(-math.log10(5e-8),ls='--',lw=.8,color='#454545');ax.axhline(-math.log10(.05/len(rows)),ls=':',lw=.8,color='#454545')
 ax.set(ylabel='-log10(P)',title=title,xlim=(14.45,15.55));ax.text(.01,.99,subtitle,transform=ax.transAxes,va='top',fontsize=7,color='#444444')
 for j,(gene,start,end,color) in enumerate([('CALCB',14904997,15083701,'#4D89B1'),('CALCA',14966622,14972357,'#C74634'),('INSC',15112424,15247208,'#657B58')]):
  y=-.7-.5*j;ax.plot([start/1e6,end/1e6],[y,y],color=color,lw=4,clip_on=False);ax.text(end/1e6,y-.15,gene,fontsize=7,ha='center',va='top')
 ax.set_ylim(bottom=-2.7,top=max(-math.log10(v) for v in p)*1.25)
 if study=='GCST90129450':ax.set_xlabel('GRCh38 chr11 position (Mb)')
axes[0].legend(handles=[Line2D([0],[0],marker='o',color='none',markerfacecolor='#B23B3B',label='Selected shared lead variants',markersize=5)],loc='upper right',frameon=False,fontsize=7)
fig.savefig(FIGURES/'gwas_calca_region.png',dpi=180)
structure=json.load(open(TABLES/'structure_results.json'));fig,axes=plt.subplots(1,2,figsize=(7.4,3.4),constrained_layout=True)
for i,gene in enumerate(['CALCRL','RAMP1']):
 axes[0].bar([j+(i-.5)*.28 for j in range(2)],[structure[f'{c}_BSA_A2'][gene] for c in ['complex1','complex2']],width=.25,label=gene,color=['#B23B3B','#4D89B1'][i])
axes[0].set_xticks(range(2),['Crystal copy 1','Crystal copy 2']);axes[0].set_ylabel('Computed buried surface area (Å²)');axes[0].set_title('6UMG: antibody/receptor interface');axes[0].legend(frameon=False)
residues=[70,71,72,120,121,122,124];names={70:'D70',71:'G71',72:'W72',120:'T120',121:'W121',122:'T122',124:'Y124'}
native=read_tsv(TABLES/'7KNU_native_CALCRL_residue_minima.tsv')
phe_map={int(r['receptor_resnum']):float(r['min_heavy_atom_distance_A']) for r in native if int(r['peptide_resnum'])==37}
axes[1].bar(range(len(residues)),[phe_map[n] for n in residues],color='#657B58');axes[1].axhline(5,color='#454545',ls='--',lw=.8)
axes[1].set_xticks(range(len(residues)),[names[n] for n in residues]);axes[1].set_ylim(0,5.7);axes[1].set_ylabel('CGRP Phe37 to residue (Å)');axes[1].set_title('7KNU: direct peptide/receptor contacts')
fig.savefig(FIGURES/'structure_interface.png',dpi=180)
print('\nFIGURES WRITTEN',list(FIGURES.glob('*.png')));print('SUMMARY COMPLETE')
