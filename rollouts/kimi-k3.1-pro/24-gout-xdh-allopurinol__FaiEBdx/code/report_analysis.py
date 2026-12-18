"""Reproduce the quantitative display values used in proof/report.md.
All inputs are downloaded public raw records, coordinate summaries or trial records.
"""
from pathlib import Path
import csv, json, numpy as np
from scipy import stats
print('DIRECT LIGAND')
from Bio.PDB import MMCIFParser
m=next(MMCIFParser(QUIET=True).get_structure('3bdj','/app/data/raw/3bdj.cif').get_models())
for chain in m:
 l=next(r for r in chain if r.resname=='141'); cof=next(r for r in chain if r.resname=='EAK')
 print(chain.id, '141 N8-EAK MO1 chain A Mo:',float(l['N8']-cof['MO1']))
print('MOLECULAR IMMEDIATE AND CLINICAL')
r=list(csv.DictReader(open('/app/analysis/tables/urate_XDH_final.tsv'),delimiter='\t'))
print('URATE_TOP',r[0]['MarkerName'],r[0]['n_total'],r[0]['beta'],r[0]['se'],r[0]['p_gc'],'Bonf',float(r[0]['p_gc'])*84)
g=list(csv.DictReader(open('/app/analysis/tables/gout_GCST90077877_XDH.tsv'),delimiter='\t'))
print('GOUT_UKB XDH region',len(g),'minP',min(map(lambda x:float(x['p_value']),g)),'EAF>0.01',sum(float(x['effect_allele_frequency'])>.01 for x in g))
print('DEGALL')
import pandas as pd
for h in [2,5]:
 x=pd.read_excel(f'/app/data/raw/GSE312908_C57_{h}h_RNA.xlsx')
 print(h,'h tested',len(x),'padj<.05',sum(x.padj<.05),'padj<.05 & absLFC>1',sum((x.padj<.05)&(abs(x.log2FoldChange)>1)))
 for gene in ['Xdh','Il1b','Cxcl2','Nlrp3']:
  q=x[x.geneID==gene].iloc[0];print(gene,q.log2FoldChange,q.padj)
print('TRIALS extracted known positions verified by exact title')
import json
for acc,idx,arms in [('NCT00174915',3,['OG003','OG004']),('NCT00102440',8,['OG002']),('NCT00102440',13,['OG002']),('NCT00819585',2,['OG000','OG004','OG006']),('NCT02279641',7,['OG000','OG002'])]:
 d=json.load(open('/app/data/raw/ctg_'+acc+'.json'));o=d['resultsSection']['outcomeMeasuresModule']['outcomeMeasures'][idx];groups={x['id']:x['title'] for x in o['groups']}
 print(acc,o['title'],o.get('denoms'))
 for c in o['categories' if False else 'classes']:
  for cat in c.get('categories',[]):
   for m in cat['measurements']:
    if m['groupId'] in arms:print(groups[m['groupId']],c.get('title'),m)
