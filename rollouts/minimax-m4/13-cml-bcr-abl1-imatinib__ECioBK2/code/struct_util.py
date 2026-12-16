"""Lightweight PDB utilities + residue mapping to UniProt ABL1 numbering."""
import numpy as np
from Bio.Align import PairwiseAligner, substitution_matrices

AA3 = {"ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C","GLN":"Q","GLU":"E","GLY":"G",
       "HIS":"H","ILE":"I","LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P","SER":"S",
       "THR":"T","TRP":"W","TYR":"Y","VAL":"V","MSE":"M","SEC":"U","PYL":"O"}

class Atom:
    __slots__=("name","element","coord","bfac","altloc","occ")
    def __init__(self,name,element,coord,bfac,altloc,occ):
        self.name=name; self.element=element; self.coord=coord; self.bfac=bfac
        self.altloc=altloc; self.occ=occ

def parse_pdb(path):
    """returns dict: chain -> list of residues (each: dict resseq,icode,resname,atoms) and het dict"""
    chains={}; het={}; meta={"title":"","res":None,"method":""}
    with open(path,"r",errors="replace") as f:
        for line in f:
            rec=line[:6]
            if rec=="TITLE ":
                meta["title"]+=line[10:80].strip()+" "
            elif rec=="REMARK" and line[7:10]==" 2 " and "RESOLUTION" in line and meta["res"] is None:
                try: meta["res"]=float(line.split()[3])
                except Exception: pass
            elif rec=="EXPDTA":
                meta["method"]=line[10:].strip()
            elif rec in ("ATOM  ","HETATM"):
                alt=line[16]; name=line[12:16].strip(); resn=line[17:20].strip()
                chain=line[21]; resseq=int(line[22:26]); icode=line[26]
                x=float(line[30:38]); y=float(line[38:46]); z=float(line[46:54])
                try: bfac=float(line[60:66])
                except Exception: bfac=0.0
                try: occ=float(line[54:60])
                except Exception: occ=1.0
                elem=line[76:78].strip() or name[0]
                if rec=="ATOM  " and resn in AA3:
                    lst=chains.setdefault(chain,[])
                    if lst and lst[-1]["resseq"]==resseq and lst[-1]["icode"]==icode and lst[-1]["resname"]==resn:
                        res=lst[-1]
                    else:
                        res={"resseq":resseq,"icode":icode,"resname":resn,"atoms":{}}
                        lst.append(res)
                    if alt not in (" ","A") and alt!="":   # keep only first altloc
                        continue
                    res["atoms"][name]=Atom(name,elem,np.array([x,y,z]),bfac,alt,occ)
                elif rec=="HETATM":
                    key=(chain,resn,resseq,icode)
                    d=het.setdefault(key,{"chain":chain,"resname":resn,"resseq":resseq,"icode":icode,"atoms":{}})
                    if alt not in (" ","A") and alt!="": continue
                    d["atoms"][name]=Atom(name,elem,np.array([x,y,z]),bfac,alt,occ)
    for c in chains.values():
        for r in c: r["seq"]=AA3.get(r["resname"],"X")
    return chains,het,meta

def chain_seq(res_list):
    return "".join(r["seq"] for r in res_list)

def map_to_ref(ref_seq, res_list, sub_start=None, sub_end=None):
    """Global alignment of the chain sequence to ref_seq.
    Returns {ref_pos(1-based) : residue_index_in_chain} and score."""
    s=chain_seq(res_list)
    aligner=PairwiseAligner()
    aligner.mode="global"
    aligner.substitution_matrix=substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score=-11; aligner.extend_gap_score=-1
    al=aligner.align(ref_seq,s)[0]
    mapping={}
    ref_i=0; s_i=0
    for (rs,re),(qs,qe) in zip(*al.aligned):
        while ref_i<rs:
            ref_i+=1
        while s_i<qs:
            s_i+=1
        for k in range(re-rs):
            mapping[rs+k+1]=qs+k
            ref_i=rs+k+1; s_i=qs+k+1
    return mapping, al.score

def kabsch(P,Q):
    """superpose P onto Q (Nx3 each), return rotation R and translation t applied to P"""
    pc=P.mean(0); qc=Q.mean(0)
    P0=P-pc; Q0=Q-qc
    H=P0.T@Q0
    U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T))
    D=np.diag([1,1,d])
    R=Vt.T@D@U.T
    return R,pc,qc

def apply(R,pc,qc,X):
    return (X-pc)@R.T+qc

def centroid(atoms):
    if not atoms: return None
    return np.mean([a.coord for a in atoms],axis=0)

def min_dist(a_atoms,b_atoms):
    if not a_atoms or not b_atoms: return np.nan
    A=np.array([a.coord for a in a_atoms]); B=np.array([b.coord for b in b_atoms])
    return float(np.min(np.linalg.norm(A[:,None,:]-B[None,:,:],axis=2)))
