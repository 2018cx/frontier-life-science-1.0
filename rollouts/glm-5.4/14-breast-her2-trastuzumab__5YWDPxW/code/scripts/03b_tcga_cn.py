import json,subprocess,os,tarfile,io,glob,time
import pandas as pd,numpy as np
G="/app/data/raw/gdc"; OUT="/app/analysis/tables"
meta={h["file_id"]:h for h in json.load(open(G+"/cn_files.json"))}
W0,W1=39_000_000,40_500_000; keepgenes={"ENSG00000141736","ENSG00000146648","ENSG00000111985"}
rows=[]
def eat(fid,text):
    df=pd.read_csv(io.StringIO(text),sep="\t")
    df["gid"]=df.gene_id.str.split(".").str[0]; pos=df.start.astype(float)
    m=meta[fid]; s=m["cases"][0]["samples"][0]
    rec={"file_id":fid,"sample":s["submitter_id"],"type":s["sample_type"],"case":m["cases"][0]["submitter_id"],"genome_mean_cn":df.copy_number.mean(),"n_genes":len(df)}
    sel=df[((df.chromosome=="chr17")&(pos>=W0)&(pos<=W1))|df.gid.isin(keepgenes)]
    for _,r in sel.iterrows(): rec[r.gene_name]=r.copy_number
    rows.append(rec)
for f in glob.glob(G+"/cn/*/*.tsv"):
    eat(os.path.basename(os.path.dirname(f)),open(f).read())
print("from extracted dir",len(rows),flush=True)
ids=[h["file_id"] for h in json.load(open(G+"/cn_files.json"))]
done={r["file_id"] for r in rows}
ids=[i for i in ids if i not in done]
CH=100; chunks=[ids[i:i+CH] for i in range(0,len(ids),CH)]
def work(ci):
    out=[]
    fn=f"{G}/cnq_{ci}.tgz"
    open(f"{G}/cnq_{ci}.json","w").write(json.dumps({"ids":chunks[ci]}))
    for attempt in range(8):
        subprocess.run(["curl","-sS","--max-time","900","-X","POST","-H","Content-Type: application/json","-d",f"@{G}/cnq_{ci}.json","https://api.gdc.cancer.gov/data","-o",fn])
        if os.path.exists(fn) and open(fn,"rb").read(2)==b"\x1f\x8b": break
        print("chunk",ci,"attempt",attempt,flush=True); time.sleep(15)
    with tarfile.open(fn,mode="r|gz") as t:
        for m in t:
            if not m.isfile(): continue
            fid=os.path.basename(os.path.dirname(m.name))
            if fid in meta: out.append((fid,t.extractfile(m).read().decode()))
    os.remove(fn); print("chunk",ci,"files",len(out),flush=True)
    return out
from concurrent.futures import ThreadPoolExecutor
rows_local=[]
with ThreadPoolExecutor(6) as ex:
    for out in ex.map(work,range(len(chunks))):
        for fid,text in out: eat(fid,text)
C=pd.DataFrame(rows); C.to_csv(OUT+"/tcga_brca_cn_locus.csv",index=False); print(C.shape); print(C.type.value_counts()); print("CNDONE")
