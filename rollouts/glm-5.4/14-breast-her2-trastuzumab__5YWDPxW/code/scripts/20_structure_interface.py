import warnings,json,sys; warnings.filterwarnings("ignore")
import numpy as np,pandas as pd
from scipy.spatial import cKDTree
from Bio.PDB import MMCIFParser, ShrakeRupley
from Bio.Align import PairwiseAligner
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
OUT="/app/analysis/tables"; P="/app/data/raw/pdb/"
# entity chain roles per entry (HER2 human chain, trastuzumab light, heavy; optional others)
CFG={"1N8Z":{"her2":["C"],"traL":"A","traH":"B"},
     "6BGT":{"her2":["C"],"traL":"A","traH":"B"},
     "7MN8":{"her2":["B"],"traL":"C","traH":"D","other":{"HER3":"A"}},
     "8PWH":{"her2":["E"],"traL":"A","traH":"B","other":{"pertuzumabL":"C","pertuzumabH":"D"}},
     "6OGE":{"her2":["A"],"traL":"D","traH":"E"},
     "22GE":{"her2":["A"],"traL":"D","traH":"E","other":{"pertuzumabL":"B","pertuzumabH":"C"}},
     }
PERT={"1S78":{"her2":["A"],"pertL":"C","pertH":"D"}}
p=MMCIFParser(QUIET=True)

up=SeqIO.read(P+"P04626.fasta","fasta")
from Bio.PDB import Polypeptide
def to_uniprot(chain):
    seq="".join((Polypeptide.protein_letters_3to1.get(r.resname.strip(),"X")) for r in chain if r.id[0]==" ")
    rids=[r.id[1] for r in chain if r.id[0]==" "]
    al=PairwiseAligner(); al.mode="global"; al.open_gap_score=-10; al.extend_gap_score=-0.5
    a=al.align(str(up.seq),seq)[0]
    m={}
    for (qs,qe),(ts,te) in zip(a.aligned[0],a.aligned[1]):
        for k in range(te-ts): m[rids[ts+k]]=qs+k+1
    return m
def atoms(chain):
    return [(a.get_parent().get_parent().id,r.get_id()[1],a) for r in chain if r.id[0]==" " for a in r.get_atoms()]
def interface(st,chainsA,chainsB,cut=4.0):
    A=[x for c in chainsA for x in atoms(st[0][c])]; B=[x for c in chainsB for x in atoms(st[0][c])]
    ta=cKDTree([x[2].coord for x in A]); tb=cKDTree([x[2].coord for x in B])
    pairs=ta.query_ball_tree(tb,cut)
    resA=set(); resB=set(); pol=0; pairsmin={}
    for i,js in enumerate(pairs):
        if not js: continue
        a=A[i]; resA.add((a[0],a[1]))
        for j in js:
            b=B[j]; resB.add((b[0],b[1]))
            d=np.linalg.norm(a[2].coord-b[2].coord)
            if a[2].element in "NO" and b[2].element in "NO" and d<=3.5: pol+=1
    return resA,resB,pol
def sasa(st):
    sr=ShrakeRupley(); sr.compute(st,level="R"); return st
summary=[]; epitopes={}
for pdb,cfg in CFG.items():
    st=p.get_structure(pdb,P+pdb+".cif"); model=st[0]
    h2=cfg["her2"]
    e_ab,e_res,n_pol=interface(st,[cfg["traL"],cfg["traH"]],h2)
    eL,_,_=interface(st,[cfg["traL"]],h2); eH,_,_=interface(st,[cfg["traH"]],h2)
    um=to_uniprot(model[h2[0]])
    h2_epi=sorted({(r[0],r[1]) for r in e_res}); epitopes[pdb]={"U%d"%um[r[1]] for r in h2_epi if r[1] in um}; h2_epi=[r for r in h2_epi if r[1] in um]
    # buried SASA: SASA of isolated chains vs in complex (Shrake-Rupley, 200 points)
    def sasa_of(chs):
        s2=p.get_structure("tmp",P+"x") if False else None
        from Bio.PDB import Structure,Model,Chain,Residue,Atom
        S=Structure.Structure("s"); Md=Model.Model(0); S.add(Md)
        k=0
        for c in chs:
            C=Chain.Chain(str(k)); k+=1; Md.add(C)
            for r in model[c]:
                if r.id[0]!=" ": continue
                R=Residue.Residue((" ",r.id[1],r.id[2]),r.resname,"    "); C.add(R)
                for a in r:
                    R.add(Atom.Atom(a.name,a.coord,a.bfactor,0.0," ",a.fullname,a.serial_number,element=a.element))
        ShrakeRupley(n_points=200).compute(S,level="R"); return sum(r.sasa for c in S[0] for r in c)
    bsa_tra=sasa_of(h2)+sasa_of([cfg["traL"],cfg["traH"]])-sasa_of(h2+[cfg["traL"],cfg["traH"]])
    row=dict(pdb=pdb,method="X-ray" if pdb in("1N8Z","6BGT","1S78") else "cryo-EM",her2_chain="".join(h2),
             n_epitope_res=len(h2_epi),epi_uniprot_min=min(um[r[1]] for r in h2_epi),epi_uniprot_max=max(um[r[1]] for r in h2_epi),
             paratope_L_res=len(eL),paratope_H_res=len(eH),polar_contacts_lt3p5=n_pol,bsa_trajA2=round(bsa_tra,1))
    if "other" in cfg:
        for name,ch in cfg["other"].items():
            r1,r2,_=interface(st,[cfg["traL"],cfg["traH"]],[ch]); row[f"tra_contacts_{name}_res"]=len(r1)
    if "pertL" in cfg:
        p_res,_,_=interface(st,[cfg["pertL"],cfg["pertH"]],h2); pe={"U%d"%um[r[1]] for r in p_res if r[1] in um}; epitopes[pdb+"_pert"]=pe
        row["pert_epitope_res"]=len(pe); row["epitope_overlap_with_pertuzumab"]=len(pe&epitopes[pdb]); row["pert_uniprot_range"]="%d-%d"%(min(int(x[1:]) for x in pe),max(int(x[1:]) for x in pe))
    summary.append(row); print(row,flush=True)
S=pd.DataFrame(summary); S.to_csv(OUT+"/struct_interface_summary.csv",index=False)
# pairwise epitope overlap among trastuzumab entries (use the first model/chain only; 7MN8/8PWH etc single copy)
for pdb,cfg in PERT.items():
    st=p.get_structure(pdb,P+pdb+".cif"); model=st[0]
    p_res,_,_=interface(st,[cfg["pertL"],cfg["pertH"]],cfg["her2"])
    um=to_uniprot(model[cfg["her2"][0]])
    pe={"U%d"%um[r[1]] for r in p_res if r[1] in um}; epitopes[pdb+"_pert"]=pe
    print("pertuzumab epitope 1S78:",len(pe),"residues, UniProt",min(int(x[1:]) for x in pe),"-",max(int(x[1:]) for x in pe))
    for k in [k for k in epitopes if not k.endswith("_pert")]:
        print("  overlap with trastuzumab epitope in",k,":",len(pe&epitopes[k]),"of",len(epitopes[k]))

ks=[k for k in epitopes if not k.endswith("_pert")]
ov=pd.DataFrame(index=ks,columns=ks,dtype=float)
for a in ks:
    for b in ks:
        A={r[1:] for r in epitopes[a]}; B={r[1:] for r in epitopes[b]}; ov.loc[a,b]=round(len(A&B)/len(A|B),3)
print("Trastuzumab epitope Jaccard (UniProt numbering)"); print(ov); ov.to_csv(OUT+"/struct_epitope_jaccard.csv")
json.dump({k:sorted(v) for k,v in epitopes.items()},open(OUT+"/struct_epitopes.json","w"))
for k,v in epitopes.items(): print(k,len(v),min(int(x[1:]) for x in v),max(int(x[1:]) for x in v))
feats=[(f["type"],f["location"]["start"]["value"],f["location"]["end"]["value"]) for f in json.load(open(P+"P04626.json"))["features"] if f["type"] in("Domain","Region","Signal","Topological domain","Transmembrane")]
print("UniProt P04626 features:",feats)
json.dump({"epitopes":{k:sorted(v) for k,v in epitopes.items()},"uniprot_features":feats},open(OUT+"/struct_epitopes_uniprot.json","w"))
