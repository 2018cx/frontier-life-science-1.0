import json, warnings
warnings.filterwarnings("ignore")
import numpy as np
from Bio.PDB import MMCIFParser, PPBuilder
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.SASA import ShrakeRupley
from Bio import SeqIO
from Bio.Align import PairwiseAligner
from scipy.spatial import cKDTree

CIF="pdb/4OGY.cif"
d=MMCIF2Dict(CIF)
label_map={}
for aus,ins,aas,ls in zip(d["_atom_site.auth_seq_id"],d["_atom_site.pdbx_PDB_ins_code"],
                          d["_atom_site.auth_asym_id"],d["_atom_site.label_seq_id"]):
    if ls in ("?","."): continue
    label_map[(aas,int(aus),ins if ins!="?" else " ")]=int(ls)

parser=MMCIFParser(QUIET=True)
def load(): return parser.get_structure(CIF,CIF)[0]
def chain_seq(chain): return "".join(str(p.get_sequence()) for p in PPBuilder().build_peptides(chain))
def lid(atom):
    r=atom.get_parent(); return label_map[(r.get_parent().id,r.id[1],r.id[2])]

def read_fasta(p): return "".join(l for l in open(p) if not l.startswith(">")).replace("\n","")
klkb1=read_fasta("uniprot_KLKB1.fasta"); ctra=read_fasta("seq_ctra.fasta")

model=load(); chains={c.id:c for c in model}
seqs={cid:chain_seq(c) for cid,c in chains.items()}
json.dump(seqs,open("chain_seqs.json","w"),indent=1)

aligner=PairwiseAligner(); aligner.mode="global"; aligner.match_score=2; aligner.mismatch_score=-1
aligner.open_gap_score=-3; aligner.extend_gap_score=-1
def posmap(query,subject):
    al=aligner.align(query,subject)[0]; m={}
    for (qs,qe),(ss,se) in zip(*al.aligned):
        for q,s in zip(range(qs,qe),range(ss,se)): m[s+1]=q+1
    return m
label2uni=posmap(klkb1,seqs["A"])
lab2chy=posmap(ctra,seqs["A"])
uni2lab={v:k for k,v in label2uni.items()}
triad_uni={"His434":434,"Asp483":483,"Ser578":578}
print("chain A resolved residues:",len(seqs["A"]),"| UniProt range",min(label2uni.values()),"-",max(label2uni.values()))
print("triad label/chymo:",{k:(uni2lab[v],lab2chy.get(uni2lab[v])) for k,v in triad_uni.items()})
# verify S1 Asp candidate: KLKB1 Asp572
print("Asp572 -> label",uni2lab.get(572),"chymo",lab2chy.get(uni2lab.get(572)))

def heavy_atoms(chain): return [a for a in chain.get_atoms() if a.element!="H" and a.get_parent().id[0]==" "]
def sasa_map(keep):
    m=load()
    for cid in [c.id for c in m]:
        if cid not in keep: m.detach_child(cid)
    ShrakeRupley(n_points=200).compute(m,level="R")
    return {(res.get_parent().id,label_map[(res.get_parent().id,res.id[1],res.id[2])]):res.sasa
            for res in m.get_residues() if res.id[0]==" "}

POLAR={"N","O","S"}
def analyze(ag,hc,lc,name):
    agc,h,l=chains[ag],chains[hc],chains[lc]
    ag_a=heavy_atoms(agc); ab_a=heavy_atoms(h)+heavy_atoms(l)
    tree=cKDTree([a.coord for a in ab_a]); idxs=tree.query_ball_point([a.coord for a in ag_a],4.5)
    res_pairs=set(); ag_res=set(); ab_res=set(); polar=[]; n_pairs=0
    for aa,js in zip(ag_a,idxs):
        for j in js:
            ba=ab_a[j]; dist=float(np.linalg.norm(aa.coord-ba.coord))
            if dist>4.5: continue
            n_pairs+=1
            al_=lid(aa); bl_=lid(ba)
            ag_res.add(al_); ab_res.add((ba.get_parent().get_parent().id,bl_))
            res_pairs.add((al_,ba.get_parent().get_parent().id,bl_,round(dist,2),
                           aa.get_parent().get_resname(),ba.get_parent().get_resname()))
            if dist<=3.5 and aa.element in POLAR and ba.element in POLAR:
                polar.append((al_,aa.get_parent().get_resname(),aa.get_name(),
                              ba.get_parent().get_parent().id,bl_,ba.get_parent().get_resname(),ba.get_name(),round(dist,2)))
    full=sasa_map({ag,hc,lc}); ags=sasa_map({ag}); abs_=sasa_map({hc,lc})
    bsa=[]
    for key,v in full.items():
        iso=ags.get(key,0.0) if key[0]==ag else abs_.get(key,0.0)
        if iso-v>0.5: bsa.append((key[0],key[1],round(iso-v,1)))
    triad_out={}
    for uname,upos in triad_uni.items():
        t_lab=uni2lab[upos]
        res=[r for r in agc if r.id[0]==" " and label_map[(ag,r.id[1],r.id[2])]==t_lab][0]
        ds=[]
        for ra in heavy_atoms(res):
            for ba in ab_a:
                dd=float(np.linalg.norm(ra.coord-ba.coord))
                if dd<7: ds.append((round(dd,2),ra.get_name(),ba.get_parent().get_parent().id,lid(ba),ba.get_name()))
        triad_out[uname]={"label":t_lab,"chymo":lab2chy[t_lab],"nearest":sorted(ds)[:4]}
    return {"name":name,"atom_pairs":n_pairs,"total_BSA_A2":round(sum(r[2] for r in bsa),1),
            "ag_label_positions":sorted(ag_res),"ab_positions":[list(k) for k in sorted(ab_res)],
            "residue_pairs":sorted(res_pairs),"polar_pairs_le3.5":sorted(polar),
            "bsa_rows":sorted(bsa,key=lambda x:-x[2]),"triad":triad_out}

r1=analyze("A","H","L","4OGY copy1 A/H/L"); r2=analyze("B","M","N","4OGY copy2 B/M/N")
json.dump({"r1":r1,"r2":r2,"label2uni":label2uni,"lab2chy":lab2chy,"seqs":seqs},
          open("interface_detail.json","w"),indent=1)
for r in (r1,r2):
    print("\n====",r["name"],"====")
    print("atom pairs <=4.5A:",r["atom_pairs"],"| total BSA A^2:",r["total_BSA_A2"])
    print("antigen label positions (n=%d):"%len(r["ag_label_positions"]),r["ag_label_positions"])
    print("antigen UniProt positions:",sorted(label2uni.get(p,p) for p in r["ag_label_positions"]))
    print("triad nearest atoms:",json.dumps(r["triad"]))
    print("polar pairs <=3.5A n=%d:"%len(r["polar_pairs_le3.5"]))
    for p in r["polar_pairs_le3.5"]: print("  ",p)
