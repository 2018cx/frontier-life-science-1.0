import sys,json,re
sys.path.insert(0,'/app/analysis/scripts');import net
sys.path.insert(0,'/tmp/xena2');import xenaPython.xenaQuery as xq
h='https://gdc.xenahubs.net';d='TCGA-BRCA.protein.tsv';s=xq.dataset_samples(h,d)
probes=['HER2','HER2_pY1248'];v=xq.dataset_probe_values(h,d,s,probes)
out={x:{z:w for z,w in zip(s,row) if w is not None and re.match(r'^TCGA-.+-01',z)} for x,row in zip(probes,v)}
json.dump(out,open('/app/analysis/derived/tcga_protein.json','w'));print([(k,len(v),sum(x is not None for x in v.values())) for k,v in out.items()]);print(dict(list(out['HER2'].items())[:5]))
