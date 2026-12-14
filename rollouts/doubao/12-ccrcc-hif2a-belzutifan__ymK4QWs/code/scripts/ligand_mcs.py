import networkx as nx
from ligand_sim import parse_ccd, names

def mcs(A,B, match_order=False):
    # modular product over element-compatible node pairs
    na=dict(A.nodes(data="element")); nb=dict(B.nodes(data="element"))
    pairs=[(a,b) for a in A.nodes for b in B.nodes if na[a]==nb[b]]
    pidx={p:i for i,p in enumerate(pairs)}
    P=nx.Graph()
    P.add_nodes_from(pairs)
    for x in range(len(pairs)):
        a1,b1=pairs[x]
        for y in range(x+1,len(pairs)):
            a2,b2=pairs[y]
            if a1==a2 or b1==b2: continue
            ea=A.has_edge(a1,a2); eb=B.has_edge(b1,b2)
            if ea!=eb: continue
            if match_order and ea:
                if A[a1][a2]["order"]!=B[b1][b2]["order"]: continue
            P.add_edge((a1,b1),(a2,b2))
    clique=nx.max_weight_clique(P, weight=None)[0]
    return len(clique)

comps={c:parse_ccd(f"data/ccd_{c}.cif") for c in ("72Q","79A","86D")}
keys=list(comps)
print("element-typed MCS (bond order ignored):")
for i in range(len(keys)):
    for j in range(i+1,len(keys)):
        ki,kj=keys[i],keys[j]; A,B=comps[ki],comps[kj]
        m=mcs(A,B)
        tan=m/(A.number_of_nodes()+B.number_of_nodes()-m)
        print(f"  {ki} {names[ki]:11s} vs {kj} {names[kj]:8s}: MCS={m:2d}/{min(A.number_of_nodes(),B.number_of_nodes())} heavy atoms, Tanimoto={tan:.3f}")
print("with bond-order matching:")
for i in range(len(keys)):
    for j in range(i+1,len(keys)):
        ki,kj=keys[i],keys[j]; A,B=comps[ki],comps[kj]
        m=mcs(A,B,True)
        tan=m/(A.number_of_nodes()+B.number_of_nodes()-m)
        print(f"  {ki} vs {kj}: MCS={m}, Tanimoto={tan:.3f}")
