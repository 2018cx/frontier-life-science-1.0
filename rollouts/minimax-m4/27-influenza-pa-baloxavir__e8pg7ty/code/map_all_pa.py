#!/usr/bin/env python3
import json,sys,os,time
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
sys.path.insert(0,os.path.dirname(__file__))
from pa_read_mapper import build_index,pileup_sample,write_pileup

def run(job):
    acc,r1,r2,ref,out=job
    idx=build_index(ref)
    counts,stats=pileup_sample(r1,r2,ref,idx)
    write_pileup(out,counts,ref)
    return acc,dict(stats),float(counts.sum(1).mean()),float((counts.sum(1)>0).mean())
if __name__=='__main__':
    study=sys.argv[1]; refpath=sys.argv[2]; outdir=sys.argv[3]
    ref=''.join(x.strip() for x in open(refpath) if not x.startswith('>')).upper()
    rows=json.load(open(f'ena/metadata/{study}_read_runs.json'))
    os.makedirs(outdir,exist_ok=True)
    jobs=[]
    for r in rows:
        urls=['https://'+u for u in r['fastq_ftp'].split(';')]
        # local naming matches ENA basename
        f=[os.path.join(f'ena/{study}/fastq',os.path.basename(u)) for u in urls]
        jobs.append((r['run_accession'],f[0],f[1],ref,os.path.join(outdir,r['run_accession']+'.pileup.tsv')))
    out={};t=time.time()
    with ProcessPoolExecutor(max_workers=4) as ex:
        futs=[ex.submit(run,j) for j in jobs]
        for n,f in enumerate(as_completed(futs),1):
            acc,stats,depth,breadth=f.result();out[acc]={**stats,'mean_depth':depth,'breadth':breadth}
            if n%10==0:print(n,len(jobs),round(time.time()-t,1),flush=True)
    json.dump(out,open(os.path.join(outdir,'mapping_stats.json'),'w'),indent=2,sort_keys=True)
    print('done',len(out))
