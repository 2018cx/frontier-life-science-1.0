#!/usr/bin/env python3
import json,collections,math
base='/app/analysis/data/'
# v8 eGenes (whole file; filter exact gene)
x=json.load(open(base+'gtex_gtex_v8_egene.json'))
rows=[r for r in x['data'] if r.get('gencodeId')=='ENSG00000151067.21']
print('v8 CACNA1C eGene rows',len(rows))
for r in sorted(rows,key=lambda r:r['tissueSiteDetailId']):
 print(r['tissueSiteDetailId'],'q',r['qValue'],'p',r['pValue'],'threshold',r['pValueThreshold'],'lead',r.get('variantId'),'nes',r.get('nes'))
# significant associations exact gene
x=json.load(open(base+'gtex_gtex_v8_singleTissueEqtl.json'))
rows=x['data']; print('\nsignificant associations',len(rows), 'paging',x['paging_info'])
by=collections.defaultdict(list)
for r in rows: by[r['tissueSiteDetailId']].append(r)
for t,rs in sorted(by.items()):
 top=min(rs,key=lambda r:r['pValue'])
 print(t,'n',len(rs),'minp',top['pValue'],'top',top['variantId'],'nes',top['nes'],'tss',top.get('tssDistance'))
# independent
x=json.load(open(base+'gtex_gtex_v8_independentEqtl.json'))
print('\nindependent',len(x['data']))
for r in x['data']: print(r)
# expression
x=json.load(open(base+'gtex_gtex_v8_medianGeneExpression.json'))
rows=sorted(x['data'],key=lambda r:r['median'],reverse=True)
print('\nmedian expression n',len(rows))
for r in rows: print(r['tissueSiteDetailId'],r['median'])
