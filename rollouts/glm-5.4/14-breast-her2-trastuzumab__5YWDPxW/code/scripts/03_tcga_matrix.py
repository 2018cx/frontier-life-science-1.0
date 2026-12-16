import os,json,glob,gzip,io
import numpy as np,pandas as pd
G="/app/data/raw/gdc"; OUT="/app/analysis/tables"
files={os.path.basename(f).split(".")[0]:f for f in glob.glob(G+"/star_counts/*.tsv")}
import urllib.request
def post(ep,p):
    req=urllib.request.Request("https://api.gdc.cancer.gov"+ep,data=json.dumps(p).encode(),headers={"Content-Type":"application/json"})
    return json.load(urllib.request.urlopen(req,timeout=120))["data"]["hits"]
meta=json.load(open(G+"/expr_meta_by_name.json")) if os.path.exists(G+"/expr_meta_by_name.json") else {}
names=sorted(os.path.basename(f) for f in glob.glob(G+"/star_counts/*.tsv"))
for i in (range(0,len(names),150) if not os.path.exists(G+"/expr_meta_by_name.json") else []):
    for h in post("/files",{"filters":{"op":"in","content":{"field":"file_name","value":names[i:i+150]}},"fields":"file_id,file_name,cases.samples.sample_type,cases.samples.submitter_id,cases.submitter_id","format":"JSON","size":"500"}):
        meta[h["file_name"].split(".")[0]]=h
print("mapped",len(meta),"of",len(names),flush=True); json.dump(meta,open(G+"/expr_meta_by_name.json","w"))
rows=[];libs={}
genes=None; first=True
def reader(f):
    b=open(f,"rb").read()
    if b[:2]==b"\x1f\x8b": b=gzip.decompress(b)
    return pd.read_csv(io.BytesIO(b),sep="\t",comment="#",dtype={"gene_id":str,"gene_name":str,"gene_type":str})
for fid,f in files.items():
    if fid not in meta: print("skip unmanifested",fid); continue
    df=reader(f)
    if first:
        genes=df[["gene_id","gene_name","gene_type"]]; first=False
    else: assert (df["gene_id"].values==genes.gene_id.values).all()
    rows.append(df["unstranded"].values.astype(np.int64))
M=pd.DataFrame(np.vstack(rows).T,index=genes.gene_id.values,columns=[meta[f]["cases"][0]["samples"][0]["submitter_id"]+"|"+fid for f in files])
# dedupe: per sample keep aliquot with max library size (sum of gene rows, excluding N_ rows)
M=M.loc[:,~M.columns.duplicated(keep='first')].copy()
gmask=~M.index.str.startswith("N_")
lib=M[gmask].sum()
print('dup cols',M.columns.duplicated().sum(),'lib dup',lib.index.duplicated().sum(),'lib type',type(lib).__name__,flush=True)
sample=[c.split("|")[0] for c in M.columns]
keep=[]
for s in sorted(set(sample)):
    cols=[c for c in M.columns if c.startswith(s+"|")]
    keep.append(max(cols,key=lambda c:float(lib[c])))
M=M[keep]; lib=lib[keep]; M.columns=[c.split("|")[0] for c in M.columns]; lib.index=M.columns
print("samples",M.shape[1],"genes",M.shape[0],"dropped aliquots",len(files)-len(keep))
cpm=M[gmask]/lib*1e6
np.savez_compressed(OUT+"/tcga_brca_counts.npz",counts=M[gmask].values.astype(np.int32),samples=M.columns,genes=M.index[gmask])
cpm.to_pickle(OUT+"/tcga_brca_cpm.pkl")
pd.DataFrame({"sample":M.columns,"lib":lib.values,"file":[c for c in keep]}).to_csv(OUT+"/tcga_brca_lib.csv",index=False)
genes.to_csv(OUT+"/tcga_brca_genes.csv",index=False)
print(lib.describe())
