import pandas as pd,subprocess,urllib.request,os,json,gzip,csv,numpy as np
archives=[]
for strain,table in [('BalB',4),('NOD',6),('DBA',8)]:
 for hours in [2,5]:
  fn=f'GSE312908_SupplementaryTable{table-1}_'+strain+('at2h' if hours==2 else 'at5h')+'_RNA.xlsx'
  url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE312nnn/GSE312908/suppl/'+fn
  out='/app/data/raw/'+fn
  if not os.path.exists(out) or os.path.getsize(out)<1000000:
   subprocess.run(['curl','-L','-s','--max-time','45',url,'-o',out])
  try:
   d=pd.read_excel(out)
  except Exception as e:print('could not read',out,e);continue
  genes=['Xdh','Cxcl2','Il1b','Nlrp3','Il6','Ccl2']
  s=d[d.geneID.isin(genes)].copy()
  print(strain,hours,'tested',len(d),'FDR<.05',sum(d.padj<.05),'FDR<.05 and |LFC|>=1',sum((d.padj<.05)&(abs(d.log2FoldChange)>=1)))
  print(s[['geneID','log2FoldChange','pvalue','padj','contrast']].to_string(index=False))
  s['strain']=strain;s['hours']=hours;archives.append(s)
pd.concat(archives).to_csv('/app/analysis/tables/GSE312908_selected_strain_contrasts.tsv',sep='\t',index=False)
# Parse TPM based on stable named columns: all four strains,3 PBS replicates vs6 C57 replicates.
wanted={'NM_011723','NM_008361','NM_009140','NM_001359638'};out=[]
with gzip.open('/app/data/raw/GSE312908_RNA_Seq_TPM.complete.gz','rt') as f:
 r=csv.reader(f,delimiter='\t');h=next(r)
 for row in r:
  if row[0] not in wanted:continue
  gen=row[7].split('|')[0]
  for strain,act in [('s1','C57'),('s2','BalB'),('s3','NOD'),('s4','DBA')]:
   for treatment,thing in [('PBS',[]),('MSUc2h',[]),('MSUc5h',[])]:
    ix=[i for i in range(8,len(h)) if h[i]==strain+treatment];values=[float(row[i]) for i in ix]
    out.append({'gene':gen,'strain':act,'treatment':treatment,'n':len(values),'TPM_median':float(np.median(values)),'TPM_mean':float(np.mean(values)),'TPM_min':min(values),'TPM_max':max(values)})
rows=pd.DataFrame(out)
rows.to_csv('/app/analysis/tables/GSE312908_all_strain_summary.csv',index=False)
for strain in ['C57','BalB','NOD','DBA']:
 for gene in rows.gene.unique():
  g=rows[(rows.strain==strain)&(rows.gene==gene)].set_index('treatment')
  print('TPM',strain,gene,'PBS',g.loc['PBS','TPM_median'],'2h/PBS',g.loc['MSUc2h','TPM_median']/g.loc['PBS','TPM_median'],'5h/PBS',g.loc['MSUc5h','TPM_median']/g.loc['PBS','TPM_median'])
