from Bio.PDB import FastMMCIFParser
import warnings, pandas as pd, numpy as np, re
from scipy import stats
warnings.filterwarnings("ignore")
s=FastMMCIFParser(QUIET=True).get_structure("9GZ2","/app/data/rcsb/9GZ2.cif")
ch=next(s.get_models())["A"]
ca={r.id[1]:r["CA"].get_coord() for r in ch.get_residues() if r.id[0]==" " and "CA" in r}
print("9GZ2 residues with CA:",len(ca),"range",min(ca),max(ca))
df=pd.read_csv("/app/data/clinvar/MYH7_parsed.csv")
def simp(c):
    c=str(c).lower()
    if c.startswith("pathogenic"): return "P"
    if c.startswith("likely pathogenic"): return "LP"
    if c.startswith("likely benign"): return "LB"
    if c.startswith("benign"): return "B"
    if "conflicting" in c: return "C"
    if "uncertain" in c: return "VUS"
    return "o"
df["cls"]=df.classification.map(simp)
df["res"]=df.protein_change.map(lambda pc:(lambda m:int(m.group(1)) if m else None)(re.search(r"[A-Za-z*]?(\d+)",str(pc))))
def tg(t):
    t=str(t).lower()
    return "HCM" if "hypertrophic" in t else ("DCM" if "dilated" in t else "other")
df["trait"]=df.traits.map(tg)
mis=df[df.consequence.fillna("").str.contains("missense")].dropna(subset=["res"]).copy()
mis["res"]=mis.res.astype(int)
# dedupe by residue within class sets
case=sorted(set(mis[mis.cls.isin(["P","LP"]) & (mis.trait=="HCM")].res) & set(ca))
benign=sorted(set(mis[mis.cls.isin(["B","LB"])].res) & set(ca))
conf=sorted(set(mis[mis.cls=="C"].res) & set(ca))
vus=sorted(set(mis[mis.cls=="VUS"].res) & set(ca))
print("unique HCM P/LP residues in structure:",len(case),"| B/LB:",len(benign),"| conflicting:",len(conf),"| VUS:",len(vus))
def nn_dists(residues):
    C=np.array([ca[r] for r in residues]); out=[]
    for i in range(len(C)):
        d=np.sqrt(((np.delete(C,i,0)-C[i])**2).sum(1)); out.append(d.min())
    return np.array(out)
def pair_frac(residues,thr=12):
    C=np.array([ca[r] for r in residues]); n=0;k=0
    for i in range(len(C)):
        for j in range(i+1,len(C)):
            k+=1
            if np.linalg.norm(C[i]-C[j])<=thr: n+=1
    return n/k
rng=np.random.default_rng(42)
universe=sorted(ca)
obs_nn=nn_dists(case).mean(); obs_pf=pair_frac(case)
B=10000
null_nn=np.empty(B); null_pf=np.empty(B)
for b in range(B):
    draw=rng.choice(universe,size=len(case),replace=False)
    null_nn[b]=nn_dists(list(draw)).mean()
    null_pf[b]=pair_frac(list(draw))
print(f"\nHCM P/LP mean nearest-neighbor Cα distance = {obs_nn:.2f} A; null mean={null_nn.mean():.2f} (2.5-97.5%: {np.percentile(null_nn,[2.5,97.5]).round(2)})")
print(f"permutation p (NN smaller than random)= {(null_nn<=obs_nn).mean():.2e}")
print(f"fraction pairs <=12A: observed={obs_pf:.3f} null={null_pf.mean():.3f} p={(null_pf>=obs_pf).mean():.2e}")
bn=nn_dists(benign)
print(f"\nB/LB residues mean NN distance = {bn.mean():.2f} A (n={len(benign)})")
print("NN distance case vs benign MWU:",stats.mannwhitneyu(nn_dists(case),bn,alternative="two-sided"))
# distance of case residues to mavacamten pocket (contact residues from contacts.json, human numbering)
import json
pocket=set()
for pdb in ("8QYR","9GZ2"):
    c=json.load(open("/app/data/rcsb/contacts.json"))[pdb]["contacts"]
    # contacts keys are auth numbers which equal human numbering in these constructs
    pocket |= {int(k) for k in c}
pocket &= set(ca)
pc=np.array([ca[r] for r in pocket]).mean(0)
def to_pocket(residues): return np.array([np.linalg.norm(ca[r]-pc) for r in residues])
d_case=to_pocket(case); d_ben=to_pocket(benign); d_all=to_pocket(universe)
print(f"\ndistance to mavacamten pocket centroid: case median={np.median(d_case):.1f} A, benign median={np.median(d_ben):.1f} A, all-residue median={np.median(d_all):.1f} A")
print("case vs all-residues MWU:",stats.mannwhitneyu(d_case,d_all,alternative="two-sided"))
print("case vs benign MWU:",stats.mannwhitneyu(d_case,d_ben,alternative="two-sided"))
print("case residues within 15 A of pocket:",sorted(r for r,d in zip(case,d_case) if d<=15))
