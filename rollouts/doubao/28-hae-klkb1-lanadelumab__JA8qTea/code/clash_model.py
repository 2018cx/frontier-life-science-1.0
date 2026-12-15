import json, warnings
warnings.filterwarnings("ignore")
import numpy as np
from Bio.PDB import PDBParser, MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Superimposer import SVDSuperimposer
from Bio.Align import PairwiseAligner
from scipy.spatial import cKDTree
H=json.load(open("homologs.json"))
d=json.load(open("interface_detail.json")); label2uni={int(k):v for k,v in d["label2uni"].items()}
# ---- reference: 4OGY kallikrein + antibody ----
mm=MMCIFParser(QUIET=True).get_structure("4ogy","pdb/4OGY.cif")[0]
kal=mm["A"]; ab_atoms=[a for c in ("H","L") for a in mm[c].get_atoms() if a.element!="H" and a.get_parent().id[0]==" "]
ab_coords=np.array([a.coord for a in ab_atoms])
def res_uniprot(res,chain):  # 4OGY label seq -> uniprot
    from Bio.PDB.MMCIF2Dict import MMCIF2Dict
    return None
md=MMCIF2Dict("pdb/4OGY.cif"); lmap={}
for aus,ins,aas,ls in zip(md["_atom_site.auth_seq_id"],md["_atom_site.pdbx_PDB_ins_code"],
                          md["_atom_site.auth_asym_id"],md["_atom_site.label_seq_id"]):
    if ls not in ("?","."): lmap[(aas,int(aus),ins if ins!="?" else " ")]=int(ls)
kal_ca={}
for res in kal:
    if res.id[0]!=" " or "CA" not in res: continue
    lid=lmap[("A",res.id[1],res.id[2])]; kal_ca[label2uni[lid]]=res["CA"].coord
# baseline crystal clashes
VDW={"C":1.70,"N":1.55,"O":1.52,"S":1.80}
def clash_counts(coords,elems,ref=ab_coords,ref_elem=None):
    tree=cKDTree(ref); idx=tree.query_ball_point(coords,4.0)
    severe=contacts35=contacts30=0
    for i,js in enumerate(idx):
        for j in js:
            dd=float(np.linalg.norm(coords[i]-ref[j]))
            thr=0.75*(VDW[elems[i]]+VDW[ref_elem[j]])
            if dd<thr: severe+=1
            if dd<=3.5: contacts35+=1
            if dd<=3.0: contacts30+=1
    return severe,contacts30,contacts35
ab_elem=[a.element for a in ab_atoms]
kal_heavy=[a for res in kal if res.id[0]==" " for a in res if a.element!="H"]
base=clash_counts(np.array([a.coord for a in kal_heavy]),[a.element for a in kal_heavy],ab_coords,ab_elem)
print("KLKB1 crystal baseline (severe clashes, <=3.0A, <=3.5A):",base)
# ---- alignment helper ----
def s1(g):
    r=[x for x in H[g]["domains"] if x[2]=="Peptidase S1"][0]
    return H[g]["seq"][r[0]-1:r[1]],r[0]
klk_dom,klk_start=s1("KLKB1")
al=PairwiseAligner(); al.mode="global"; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-3; al.extend_gap_score=-1
pp=PDBParser(QUIET=True)
results={}
for g in ["F11","F12","PLG","F2","F10","PLAT","PRSS1","KLK1"]:
    dom,start=s1(g)
    a=al.align(klk_dom,dom)[0]; q2s={}
    for (qs,qe),(ss,se) in zip(*a.aligned):
        for q,s in zip(range(qs,qe),range(ss,se)): q2s[q]=s
    st=pp.get_structure(g,f"af/AF-{H[g]['acc']}.pdb")[0]; ch=list(st.get_chains())[0]
    af_ca={res.id[1]:res["CA"].coord for res in ch if res.id[0]==" " and "CA" in res}
    pld=np.mean([a.bfactor for res in ch if res.id[0]==" " and start<=res.id[1]<start+len(dom) for a in res if a.name=="CA"])
    pairs=[(ku,start+q2s[ku-klk_start]) for ku in kal_ca if (ku-klk_start) in q2s and (start+q2s[ku-klk_start]) in af_ca]
    ref_xyz=np.array([kal_ca[ku] for ku,_ in pairs]); oth_xyz=np.array([af_ca[hu] for _,hu in pairs])
    rc,oc=ref_xyz.mean(0),oth_xyz.mean(0)
    Hm=(oth_xyz-oc).T@(ref_xyz-rc)
    U,S,Vt=np.linalg.svd(Hm)
    d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d])
    rot=Vt.T@D@U.T; tran=rc-rot@oc
    rmsd=float(np.sqrt(np.mean((np.sum((oth_xyz@rot.T+tran-ref_xyz)**2,axis=1)))))
    heavy=[a for res in ch if res.id[0]==" " and start<=res.id[1]<start+len(dom) for a in res if a.element!="H"]
    coords=np.array([a.coord@rot.T+tran for a in heavy]); elems=[a.element for a in heavy]
    sev,c30,c35=clash_counts(coords,elems,ab_coords,ab_elem)
    # epitope identity in 3D-mapped sites
    epi=[410,412,414,415,416,418,419,434,435,437,438,439,475,477,478,479,480,483,
         527,528,554,555,572,573,574,575,578,597,598,599,600,601,602,603,604,609,611]
    same=sum(1 for ku in epi if (ku-klk_start) in q2s and dom[q2s[ku-klk_start]]==H["KLKB1"]["seq"][ku-1])
    results[g]={"rmsd_Ca":round(rmsd,2),"aligned_Ca":len(pairs),"mean_pLDDT_domain":round(float(pld),1),
                "severe_clashes":sev,"contacts_le3.0":c30,"contacts_le3.5":c35,
                "epitope_identical":same,"epitope_total":len(epi)}
    print(f"{g:6} RMSD={rmsd:5.2f}A nCA={len(pairs):3d} pLDDT={pld:5.1f} severeClash={sev:4d} <=3.0A={c30:4d} <=3.5A={c35:4d} epitopeID={same}/{len(epi)}")
json.dump(results,open("clash_model.json","w"),indent=1)
