import gzip,csv,json,pathlib,statistics,math
from scipy import stats
root=pathlib.Path('/app/analysis/geo')
targets=['NM_006109.','NM_001039619.','NM_001282953.','NM_001282954.','NM_001282955.','NM_001282956.','NM_000321.','NM_000258.','NM_004960.','NM_004526.','NM_002417.','NM_000389.']
samples=[]
for path in sorted(root.glob('GSM*_gene_counts.txt.gz')):
 title=path.name;gsm=title.split('_')[0];cell='MCF7' if 'MCF-7_' in title else 'T47D';condition='siNG' if '_siNG' in title else 'siPRMT5';rep=title.split('_gene_counts')[0].split('_')[-1]
 actual={};qc={};totals=[0,0,0]
 with gzip.open(path,'rt') as f:
  reader=csv.reader(f,delimiter='\t')
  for i,row in enumerate(reader):
   assert len(row)==4,(i,row)
   if i<4:qc[row[0]]=list(map(int,row[1:]));continue
   for j in range(3):totals[j]+=int(row[j+1])
   if row[0].startswith(tuple(targets)):actual[row[0]]=list(map(int,row[1:]))
 samples.append({'gsm':gsm,'title':title,'cell':cell,'condition':condition,'rep':rep,'qc':qc,'totals':totals,'targets':actual})
print('N_SAMPLES',len(samples),flush=True)
for x in samples:print('SAMPLE',x['gsm'],x['cell'],x['condition'],x['rep'],'TOTALS',x['totals'],'QC_FIRST',x['qc']['N_unmapped'],flush=True)
results=[]
for target in targets:
 if target=='NM_006109.':pass
 acc_versions=list(samples[0]['targets'].keys());
for acc in acc_versions:
 block={'RefSeqID':acc}
 print('ACCESSION',acc,flush=True)
 for s in samples:
  print(s['gsm'],s['cell'],s['condition'],s['rep'],'COUNTS',s['targets'].get(acc),flush=True)
 for cell in ['MCF7','T47D']:
  a=[s for s in samples if s['cell']==cell and s['condition']=='siNG'];b=[s for s in samples if s['cell']==cell and s['condition']=='siPRMT5']
  if any(acc not in s['targets'] for s in a+b):continue
  cpma=[s['targets'][acc][2]/s['totals'][2]*1e6 for s in a];cpmb=[s['targets'][acc][2]/s['totals'][2]*1e6 for s in b]
  la=[math.log2(x+1) for x in cpma];lb=[math.log2(x+1) for x in cpmb]
  p=stats.ttest_ind(la,lb,equal_var=False).pvalue
  block[f'{cell}_ctrl_logCPM']=la;block[f'{cell}_PRMT_logCPM']=lb;block[f'{cell}_lfc']=statistics.mean(lb)-statistics.mean(la);block[f'{cell}_pWelch']=float(p)
  print('TEST',cell, 'third_col','ctrl_logCPM',la,'pert_logCPM',lb,'LFC',block[f'{cell}_lfc'],'Welch_p',p,flush=True)
 results.append(block)
(root/'confirmed_transcript_group_tests.json').write_text(json.dumps(results,indent=2))
(root/'library_accounting.json').write_text(json.dumps([{k:v for k,v in x.items() if k!='targets'} for x in samples],indent=2))
print('NO_PARENTAL_CTRL',all(x['condition']!='parent' for x in samples),'2_CELLS_ONLY',set(x['cell'] for x in samples),'N_GROUPS',set((x['cell'],x['condition']) for x in samples),flush=True)
