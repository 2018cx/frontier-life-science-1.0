import sys; sys.path.insert(0,'.')
from struct_tools import *
import numpy as np, json
import cavity as cv
from sklearn.decomposition import PCA

SGLT2 = ["7VSI","7YNJ","7YNK","8HB0","8HDH","8HEZ","8HG7","8HIN","9KKQ","9KKW","9KL0","9KMN"]
ca = {p: cv.ca_dict(load(p)) for p in SGLT2}
res = sorted(set.intersection(*[set(ca[p]) for p in SGLT2]))
i,j = np.triu_indices(len(res),1)
X = []
for p in SGLT2:
    A = np.array([ca[p][r] for r in res])
    D = np.linalg.norm(A[:,None,:]-A[None,:,:], axis=-1)
    X.append(D[i,j])
X = np.array(X)
Xc = X - X.mean(0)
pca = PCA(n_components=3).fit(Xc)
Z = pca.transform(Xc)
print("explained variance:", np.round(pca.explained_variance_ratio_,3))
titles = {"7VSI":"empagliflozin","7YNJ":"AMG substrate, occluded","7YNK":"apo, inward-facing","8HB0":"TA1887",
          "8HDH":"canagliflozin","8HEZ":"DAPAGLIFLOZIN","8HG7":"sotagliflozin","8HIN":"phlorizin",
          "9KKQ":"5FG substrate, occluded","9KKW":"apo inward-facing (Na+)","9KL0":"apo inward-facing (K+)","9KMN":"5FG substrate, inward-facing"}
for p,z in sorted(zip(SGLT2, Z), key=lambda t: t[1][0]):
    print(f"  {p}  PC1={z[0]:8.1f}  PC2={z[1]:7.1f}  {titles[p]}")
# extracellular-gate candidates: pairs that are close in 9KKQ(occluded) and 9KKW(inward) but far in 8HEZ
A = {p: np.array([ca[p][r] for r in res]) for p in SGLT2}
D = {p: np.linalg.norm(A[p][:,None,:]-A[p][None,:,:], axis=-1) for p in SGLT2}
d = D["8HEZ"] - D["9KKQ"]
order = np.argsort(-d[i,j]); seen=set(); shown=0
print("\npairs most open in 8HEZ relative to the occluded state 9KKQ (candidate extracellular-gate pairs):")
for k in order:
    a,b = i[k], j[k]
    if abs(res[a]-res[b])<10: continue
    key=(res[a]//5, res[b]//5)
    if key in seen: continue
    seen.add(key); shown+=1
    if shown>12: break
    print(f"  {res[a]:4d}-{res[b]:4d}  8HEZ={D['8HEZ'][a,b]:5.1f}  9KKQ(occl)={D['9KKQ'][a,b]:5.1f}  9KKW(inw)={D['9KKW'][a,b]:5.1f}  7YNK={D['7YNK'][a,b]:5.1f}  9KMN={D['9KMN'][a,b]:5.1f}")
json.dump({"res":res,"pc":Z.tolist(),"ids":SGLT2}, open("/app/analysis/out/pca_state.json","w"))
