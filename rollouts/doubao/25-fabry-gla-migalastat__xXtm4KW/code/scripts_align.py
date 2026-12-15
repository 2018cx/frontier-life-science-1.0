import numpy as np, pandas as pd
from Bio import SeqIO, Align
from Bio.PDB import PDBParser, Superimposer

def seq(acc):
    r = next(SeqIO.parse(f"data/{acc}.fasta","fasta"))
    return str(r.seq)
gla = seq("P06280")
seqs = {"NAGA":seq("P17050"),"GLB1":seq("P16278"),"GBA":seq("P04062"),"GAA":seq("P10253")}
al = Align.PairwiseAligner()
al.mode="global"; al.open_gap_score=-10; al.extend_gap_score=-0.5
al.substitution_matrix = Align.substitution_matrices.load("BLOSUM62")

def map_positions(target_seq, query_positions):
    a = al.align(gla, target_seq)[0]
    # build ungapped coordinate mapping along alignment
    pairs = a.aligned  # ((gla blocks),(target blocks))
    mapping={}
    for (gs,ge),(ts,te) in zip(pairs[0],pairs[1]):
        for k in range(ge-gs):
            mapping[gs+k+1] = ts+k+1  # 1-based
    return {q: mapping.get(q) for q in query_positions}, a

pocket = [47,92,93,134,142,143,168,170,203,206,207,227,231,267]
table=pd.DataFrame({"GLA_pos":pocket, "GLA_aa":[gla[i-1] for i in pocket]})
for name, s in seqs.items():
    mp, a = map_positions(s, pocket)
    score = al.score(gla,s)
    pid = sum(x==y for x,y in zip(*[z for z in a.aligned]) ) if False else None
    # identity over aligned residues
    blocks = a.aligned
    ident=tot=0
    for (gs,ge),(ts,te) in zip(blocks[0],blocks[1]):
        for k in range(ge-gs):
            tot+=1; ident+= gla[gs+k]==s[ts+k]
    print(f"{name}: aligned {tot} residues, identity {ident}/{tot} = {ident/tot:.3f}, score {score:.0f}")
    table[f"{name}_pos"]=[mp[q] for q in pocket]
    table[f"{name}_aa"]=[(s[mp[q]-1] if mp[q] else "-") for q in pocket]
table.to_csv("results/pocket_mapping.csv", index=False)
print("\n", table.to_string(index=False))

# structural alignment GLA 3S5Y(A) vs NAGA 4DO5(A) using sequence-aligned CA pairs
p = PDBParser(QUIET=True)
gla_s = p.get_structure("3S5Y","data/3S5Y.pdb")[0]["A"]
naga_s = p.get_structure("4DO5","data/4DO5.pdb")[0]["A"]
mp, a = map_positions(seqs["NAGA"], list(range(32,422)))
mp = {int(k):(int(v) if v else v) for k,v in mp.items()}
pairs=[(g,mp[g]) for g in range(32,422) if mp[g] and mp[g] in {r.id[1] for r in naga_s if r.id[0]==" "}]
fixed=[gla_s[g]["CA"] for g,n in pairs]
mov=[naga_s[n]["CA"] for g,n in pairs]
sup=Superimposer(); sup.set_atoms(fixed,mov)
print("\nGLA-NAGA structural alignment: n=%d CA, RMSD=%.2f A" % (len(pairs), sup.rms))
# verify pocket spatial equivalence after superposition: distance between mapped CA
sup.apply([naga_s])
dists=[]
for g in pocket:
    n = mp[g]
    if n and n in {r.id[1] for r in naga_s}:
        d=np.linalg.norm(gla_s[g]["CA"].coord-naga_s[n]["CA"].coord)
        dists.append((g,gla[g-1],n,seqs["NAGA"][n-1],round(float(d),2)))
print("mapped pocket CA distances after superposition:")
for x in dists: print("  GLA %s%d -> NAGA %s%d : %.2f A" % (x[1],x[0],x[3],x[2],x[4]))
# ligand pose: DGJ in NAGA vs GLA after alignment
dgj_g=[r for r in gla_s.get_residues() if r.resname=="DGJ"][0]
dgj_n=[r for r in naga_s.get_residues() if r.resname=="DGJ"][0]
names=sorted(set(at.name for at in dgj_g)&set(at.name for at in dgj_n))
rms=np.sqrt(np.mean([np.sum((dgj_g[k].coord-dgj_n[k].coord)**2) for k in names]))
print("DGJ pose RMSD GLA vs NAGA (protein-aligned): %.2f A over %d atoms" % (rms,len(names)))
