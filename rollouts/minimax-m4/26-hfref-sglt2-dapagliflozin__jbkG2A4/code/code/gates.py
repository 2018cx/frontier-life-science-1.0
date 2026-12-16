import sys; sys.path.insert(0,'.')
from struct_tools import *
import numpy as np, json, itertools
import cavity as cv
from Bio.SVDSuperimposer import SVDSuperimposer

SGLT2 = ["7VSI","7YNJ","7YNK","8HB0","8HDH","8HEZ","8HG7","8HIN","9KKQ","9KKW","9KL0","9KMN"]
ca = {p: cv.ca_dict(load(p)) for p in SGLT2}
res = sorted(set.intersection(*[set(ca[p]) for p in SGLT2]))
print("common residues across all 12 SGLT2 structures:", len(res))
def dmat(p):
    A = np.array([ca[p][r] for r in res])
    return np.linalg.norm(A[:,None,:]-A[None,:,:], axis=-1)
D = {p: dmat(p) for p in SGLT2}
inward = "9KKW"; occl = "9KKQ"
diff = D[inward]-D[occl]   # >0 : pair opens when going from occluded -> inward
i,j = np.triu_indices(len(res),1)
# gates that CLOSE on going from inward to occluded: large positive diff (close in occluded, far in inward)
# -> those are the intracellular gate; pairs that are far in occluded and close in inward -> extracellular gate
order = np.argsort(-np.abs(diff[i,j]))
print("\nlargest inter-residue Ca-distance changes between 9KKW (inward-facing) and 9KKQ (occluded):")
seen=set(); shown=0
for k in order[:400]:
    a,b = i[k], j[k]
    ra, rb = res[a], res[b]
    if abs(res[a]-res[b])<10: continue
    key=(ra//5, rb//5)
    if key in seen: continue
    seen.add(key); shown+=1
    if shown>18: break
    print(f"  {ra:4d}-{rb:4d}  inward={D[inward][a,b]:5.1f}  occluded={D[occl][a,b]:5.1f}  8HEZ={D['8HEZ'][a,b]:5.1f}  7YNK(inw-apo)={D['7YNK'][a,b]:5.1f}  9KMN(inw-sub)={D['9KMN'][a,b]:5.1f}  8HIN={D['8HIN'][a,b]:5.1f}")
