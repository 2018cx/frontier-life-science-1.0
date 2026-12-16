"""Residue-level contact table for the erenumab Fab - CGRP receptor ECD interface in 6UMG (both copies), with CDR
annotation, hydrogen-bond / salt-bridge counts, and overlap of the erenumab epitope with the small-molecule antagonist
footprint in 3N7S (CLR:RAMP1 ECD crystal)."""
import re, pandas as pd, numpy as np
from Bio.PDB import MMCIFParser
from interface import res
P=MMCIFParser(QUIET=True)
def cdrs():
    VH="QVQLVESGGGVVQPGRSLRLSCAASGFTFSSFGMHWVRQAPGKGLEWVAVISFDGSIKYSVDSVKGRFTISRDNSKNTLFLQMNSLRAEDTAVYYCARDRLNYYDSSGYYHYKYYGMAVWGQGTTVTVSS"
    VL="QSVLTQPPSVSAAPGQKVTISCSGSSSNIGNNYVSWYQQLPGTAPKLLIYDNNKRPSGIPDRFSGSKSGTSTTLGITGLQTGDEADYYCGTWDSRLSAVVFGGGTKLTVLGQPKANPTVTLFPPS"
    # sequence positions (1-based within the VH / VL domains as deposited)
    def between(s,start,end):
        i=s.index(start)+len(start); j=s.index(end); return set(range(i+1,j+1))
    cd={"H1":between(VH,"CAAS","WVRQ"),"H2":between(VH,"LEWVA","FTIS"),"H3":between(VH,"YYCAR","WGQGT"),
        "L1":between(VL,"TISCSGSSSN","WYQQ"),"L2":between(VL,"LLIY","GIPDR"),"L3":between(VL,"ADYYC","FGGGTKL")}
    cd["H1"]|=set(range(VH.index("CAAS")+4,VH.index("WVRQ")))   # include flanking motif residues in loop definition
    return cd
CD=cdrs()
def cdr_of(chain,num):
    return ",".join(k for k,v in CD.items() if k[0]==chain and num in v)
st=P.get_structure("s","/app/data/raw/pdb/6UMG.cif")
rows=[]
for fab,rec,label in ((("H","L"),("C","R"),"copy1"),(("h","l"),("c","r"),"copy2")):
    for f in fab:
        for rch,recname in zip(rec,("CALCRL","RAMP1")):
            A=res(st[0][f]); B=res(st[0][rch])
            for ia,a in A.items():
                for ib,b in B.items():
                    dmin=1e9; hb=False; sb=False
                    for x in a:
                        for y in b:
                            d=x-y
                            if d<dmin: dmin=d
                            if d<3.5 and {x.element,y.element}<={"N","O"} and {x.name[0],y.name[0]}<={"N","O"}: hb=True
                            if d<4.0 and {x.name,y.name} in ({"NZ","OD1"},{"NZ","OD2"},{"NH1","OD1"},{"NH1","OD2"},{"NH2","OD1"},{"NH2","OD2"},{"NE","OD1"},{"NE","OD2"},{"LYS","ASP"}): sb=True
                    if dmin<4.5:
                        rows.append((label,f,cdr_of(f[0].upper(),ia),ia,a.resname,recname,ib,b.resname,round(float(dmin),2),hb,sb))
T=pd.DataFrame(rows,columns=["copy","fab_chain","cdr","fab_resnum","fab_res","receptor","rec_resnum","rec_res","min_dist","hb_lt3.5","salt_bridge"])
T.to_csv("/app/analysis/tables/link2_6UMG_contacts.csv",index=False)
print("interface residue pairs (heavy atoms <4.5 A):",len(T))
print("Fab interface residues by CDR (copy1):"); print(T[T["copy"]=="copy1"].groupby(["cdr"]).agg(n_pairs=("fab_resnum","size"),n_fab_res=("fab_resnum","nunique"),n_rec_res=("rec_resnum","nunique")).to_string())
print("per-receptor interface residues (copy1):"); print(T[T["copy"]=="copy1"].groupby("receptor").agg(n_rec_res=("rec_resnum","nunique"),n_fab_res=("fab_resnum","nunique")).to_string())
print("polar contact residue pairs (any N-O or O-O, N-N pair < 3.5 A):",int(T["hb_lt3.5"].sum())," salt-bridge candidates:",int(T.salt_bridge.sum()))
print(T[T["hb_lt3.5"]][["copy","fab_chain","cdr","fab_resnum","fab_res","receptor","rec_resnum","rec_res","min_dist"]].to_string(index=False))
print("consistency between copies: Fab residues copy1",len(set(T[T["copy"]=="copy1"].fab_resnum)),"copy2",len(set(T[T["copy"]=="copy2"].fab_resnum)),"shared",len(set(T[T["copy"]=="copy1"].fab_resnum)&set(T[T["copy"]=="copy2"].fab_resnum)))
# ---- antagonist footprint in 3N7S (chains A=CLR fusion, C=RAMP1; ligands 3N6 (A) and 3N7 (B))
s3=P.get_structure("s","/app/data/raw/pdb/3N7S.cif")
lig=[r for r in s3[0]["A"].get_residues() if r.id[0].startswith("H_")]+[r for r in s3[0]["B"].get_residues() if r.id[0].startswith("H_")]
recs={("CALCRL",r.id[1]):r for r in s3[0]["A"] if r.id[0]==" "} | {("RAMP1",r.id[1]):r for r in s3[0]["C"] if r.id[0]==" "}
fp=set()
for L in lig:
    for k,r in recs.items():
        d=min((x-y for x in L for y in r if x.element!="H" and y.element!="H"),default=9)
        if d<4.0: fp.add(k)
print("3N7S: ligand atoms",sum(len(list(L.get_atoms())) for L in lig),"receptor residues within 4 A of antagonist:",sorted(fp))
ep=set(zip(T[T["copy"]=="copy1"].receptor,T[T["copy"]=="copy1"].rec_resnum))
print("erenumab epitope residues (copy1):",len(ep)," shared with antagonist footprint:",len(ep&fp),sorted(ep&fp))
