import gzip, numpy as np, json, sys
path="/app/analysis/data/GTEx_v8_gene_tpm.gct.gz"
want = {"ENSG00000140675":"SLC5A2","ENSG00000100170":"SLC5A1","ENSG00000175206":"NPPA","ENSG00000197616":"MYH7"}
rows={}
with gzip.open(path,"rt") as f:
    f.readline(); f.readline()  # version + dims
    hdr = f.readline().rstrip("\n").split("\t")
    samples = hdr[2:]
    print("samples:", len(samples))
    for line in f:
        gid = line.split("\t",1)[0].split(".")[0]
        if gid in want:
            v = line.rstrip("\n").split("\t")
            rows[want[gid]] = np.array(v[2:], dtype=float)
            print("got", want[gid], gid, "mean", rows[want[gid]].mean())
print("tissues in header (first 5):", samples[:5])
import pandas as pd
ann = pd.read_csv("/app/analysis/data/GTEx_v8_SampleAttributesDS.txt", sep="\t", low_memory=False)
tmap = dict(zip(ann["SAMPID"], ann["SMTSD"]))
tis = np.array([tmap.get(s, "NA") for s in samples])
import collections
cnt = collections.Counter(tis)
print("n tissues:", len(cnt))
out={}
for g,v in rows.items():
    out[g]={}
    for t in ["Kidney - Cortex","Kidney - Medulla","Heart - Left Ventricle","Heart - Atrial Appendage","Testis","Whole Blood","Artery - Aorta","Muscle - Skeletal","Liver","Lung","Brain - Cortex"]:
        m = tis==t
        if m.sum()==0: 
            print("  tissue not found:", t); continue
        x = v[m]
        out[g][t]=dict(n=int(m.sum()), median=float(np.median(x)), mean=float(x.mean()), max=float(x.max()),
                       frac_gt0=float((x>0).mean()), frac_gt0p1=float((x>0.1).mean()), frac_gt1=float((x>1).mean()))
        print(f"{g:8s} {t:22s} n={m.sum():4d} median={np.median(x):8.3f} mean={x.mean():8.3f} max={x.max():9.3f} frac>0={100*(x>0).mean():5.1f}% frac>0.1={100*(x>0.1).mean():5.1f}% frac>1={100*(x>1).mean():5.1f}%")
json.dump(out, open("/app/analysis/out/gtex_persample.json","w"), indent=1)
