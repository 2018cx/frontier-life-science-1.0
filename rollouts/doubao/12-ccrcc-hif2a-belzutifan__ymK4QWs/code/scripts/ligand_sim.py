import networkx as nx

def parse_ccd(path):
    atoms={}; bonds=[]; section=None; cols=[]
    for line in open(path):
        s=line.strip()
        if s.startswith("loop_"): section="loop"; cols=[]; continue
        if s.startswith("_chem_comp_atom.") and section=="loop": cols.append(("atom",s.split(".")[1])); continue
        if s.startswith("_chem_comp_bond.") and section=="loop": cols.append(("bond",s.split(".")[1])); continue
        if not s or s.startswith("#"):
            if s.startswith("#"): section=None
            continue
        if section=="loop" and cols:
            kind=cols[0][0]
            vals=s.split()
            if len(vals)!=len(cols): continue
            row=dict((c[1],v) for c,v in zip(cols,vals))
            if kind=="atom" and "atom_id" in row:
                atoms[row["atom_id"]]=row["type_symbol"]
            elif kind=="bond" and "atom_id_1" in row:
                bonds.append((row["atom_id_1"],row["atom_id_2"],row.get("value_order","SING")))
    G=nx.Graph()
    for a,el in atoms.items():
        if el!="H": G.add_node(a, element=el)
    for a,b,o in bonds:
        if a in G and b in G: G.add_edge(a,b,order=o)
    return G

comps={c:parse_ccd(f"data/ccd_{c}.cif") for c in ("72Q","79A","86D")}
names={"72Q":"belzutifan","79A":"PT2385","86D":"PT2399"}
for c,G in comps.items():
    from collections import Counter
    print(c, names[c], "heavy atoms:", G.number_of_nodes(), dict(Counter(n[1]['element'] for n in G.nodes(data=True))), "bonds:", G.number_of_edges())
print()
keys=list(comps)
for i in range(len(keys)):
    for j in range(i+1,len(keys)):
        ki,kj=keys[i],keys[j]
        A,B=comps[ki],comps[kj]
        nm=nx.algorithms.isomorphism.categorical_node_match("element","X")
        em=nx.algorithms.isomorphism.categorical_edge_match("order","SING")
        small,large=(A,B) if A.number_of_nodes()<=B.number_of_nodes() else (B,A)
        GM=nx.algorithms.isomorphism.GraphMatcher(large,small,node_match=nm,edge_match=em)
        best=small.number_of_nodes() if GM.subgraph_is_isomorphic() else 0
        tan=best/(A.number_of_nodes()+B.number_of_nodes()-best)
        print(ki, names[ki], "vs", kj, names[kj], "| MCS", best, "heavy atoms | Tanimoto", round(tan,3))
