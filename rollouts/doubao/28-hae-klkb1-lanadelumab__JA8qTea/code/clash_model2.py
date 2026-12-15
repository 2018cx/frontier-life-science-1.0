import json, warnings
warnings.filterwarnings("ignore")
import numpy as np
from Bio.PDB import PDBParser, MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Align import PairwiseAligner
from scipy.spatial import cKDTree
H=json.load(open("homologs.json")); d=json.load(open("interface_detail.json"))
label2uni={int(k):v for k,v in d["label2uni"].items()}; lab2chy={int(k):v for k,v in d["lab2chy"].items()}
# flexible surface loops in chymotrypsin numbering
LOOPS=set()
for lo,hi in [(35,41),(59,65),(96,102),(140,153),(184,190),(217,225)]:
    LOOPS.update(range(lo,hi+1))
mm=MMCIFParser(QUIET=True).get_structure("4ogy","pdb/4OGY.cif")[0]
md=MMCIF2Dict("pdb/4OGY.cif"); lmap={}
for aus,ins,aas,ls in zip(md["_atom_site.auth_seq_id"],md["_atom_site.pdbx_PDB_ins_code"],
                          md["_atom_site.auth_asym_id"],md["_atom_site.label_seq_id"]):
    if ls not in ("?","."): lmap[(aas,int(aus),ins if ins!="?" else " ")]=int(ls)
kal=mm["A"]
kal_ca={}; kal_core=set()
for res in kal:
    if res.id[0]!=" " or "CA" not in res: continue
    lid=lmap[("A",res.id[1],res.id[2])]; up=label2uni[lid]; ch=lab2chy.get(lid)
    kal_ca[up]=res["CA"].coord
    if ch is not None and ch not in LOOPS: kal_core.add(up)
ab_atoms=[a for c in ("H","L") for a in mm[c].get_atoms() if a.element!="H" and a.get_parent().id[0]==" "]
ab_coords=np.array([a.coord for a in ab_atoms]); ab_elem=[a.element for a in ab_atoms]
VDW={"C":1.70,"N":1.55,"O":1.52,"S":1.80}
def clash_counts(coords,elems):
    tree=cKDTree(ab_coords); idx=tree.query_ball_point(coords,4.0); sev=c30=c35=0
    for i,js in enumerate(idx):
        for j in js:
            dd=float(np.linalg.norm(coords[i]-ab_coords[j])); thr=0.75*(VDW[elems[i]]+VDW[ab_elem[j]])
            if dd<thr: sev+=1
            if dd<=3.0: c30+=1
            if dd<=3.5: c35+=1
    return sev,c30,c35
kal_heavy=[a for res in kal if res.id[0]==" " for a in res if a.element!="H"]
print("KLKB1 co-crystal baseline (severe,<=3.0,<=3.5):",clash_counts(np.array([a.coord for a in kal_heavy]),[a.element for a in kal_heavy]))
def s1(g):
    r=[x for x in H[g]["domains"] if x[2]=="Peptidase S1"][0]; return H[g]["seq"][r[0]-1:r[1]],r[0]
klk_dom,kstart=s1("KLKB1")
al=PairwiseAligner(); al.mode="global"; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-3; al.extend_gap_score=-1
pp=PDBParser(QUIET=True); results={}
for g in ["F11","F12","PLG","F2","F10","PLAT","PRSS1","KLK1"]:
    dom,start=s1(g); a=al.align(klk_dom,dom)[0]; q2s={}
    for (qs,qe),(ss,se) in zip(*a.aligned):
        for q,s in zip(range(qs,qe),range(ss,se)): q2s[q]=s
    st=pp.get_structure(g,f"af/AF-{H[g]['acc']}.pdb")[0]; ch=list(st.get_chains())[0]
    af_ca={r.id[1]:r["CA"].coord for r in ch if r.id[0]==" " and "CA" in r}
    pld=np.mean([a.bfactor for r in ch if r.id[0]==" " and start<=r.id[1]<start+len(dom) for a in r if a.name=="CA"])
    pairs=[(ku,start+q2s[ku-kstart]) for ku in kal_ca if (ku-kstart) in q2s and (start+q2s[ku-kstart]) in af_ca]
    core_pairs=[p for p in pairs if p[0] in kal_core]
    def kabsch(sel):
        ref=np.array([kal_ca[ku] for ku,_ in sel]); oth=np.array([af_ca[hu] for _,hu in sel])
        rc,oc=ref.mean(0),oth.mean(0); Hm=(oth-oc).T@(ref-rc); U,S,Vt=np.linalg.svd(Hm)
        D=np.diag([1,1,np.sign(np.linalg.det(Vt.T@U.T))]); rot=Vt.T@D@U.T; tran=rc-rot@oc
        return rot,tran
    rot,tran=kabsch(core_pairs)
    # full-set residual distances under core transform
    resid=[]
    for ku,hu in pairs:
        x=af_ca[hu]@rot.T+tran; resid.append(np.linalg.norm(x-kal_ca[ku]))
    rmsd_full=float(np.sqrt(np.mean(np.square(resid)))); med=float(np.median(resid))
    core_res=[np.linalg.norm(af_ca[hu]@rot.T+tran-kal_ca[ku]) for ku,hu in core_pairs]
    rmsd_core=float(np.sqrt(np.mean(np.square(core_res))))
    heavy=[a for r in ch if r.id[0]==" " and start<=r.id[1]<start+len(dom) for a in r if a.element!="H"]
    coords=np.array([a.coord@rot.T+tran for a in heavy]); elems=[a.element for a in heavy]
    sev,c30,c35=clash_counts(coords,elems)
    epi=[410,412,414,415,416,418,419,434,435,437,438,439,475,477,478,479,480,483,
         527,528,554,555,572,573,574,575,578,597,598,599,600,601,602,603,604,609,611]
    same=sum(1 for ku in epi if (ku-kstart) in q2s and dom[q2s[ku-kstart]]==H["KLKB1"]["seq"][ku-1])
    results[g]={"core_RMSD":round(rmsd_core,2),"full_RMSD":round(rmsd_full,2),"median_Ca_dist":round(med,2),
                "pLDDT_domain":round(float(pld),1),"severe_clashes":sev,"le3.0":c30,"le3.5":c35,
                "epitope_identical":same,"epitope_total":37,"aligned_Ca":len(pairs)}
    print(f"{g:6} coreRMSD={rmsd_core:4.2f} fullRMSD={rmsd_full:4.2f} medDist={med:4.2f} pLDDT={pld:5.1f} severe={sev:4d} <=3.0={c30:4d} <=3.5={c35:4d} epiID={same}/37")
json.dump(results,open("clash_model2.json","w"),indent=1)
