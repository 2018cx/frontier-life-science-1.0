import json, warnings
warnings.filterwarnings("ignore")
import numpy as np
from Bio.PDB import MMCIFParser, PPBuilder
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.SASA import ShrakeRupley
from scipy.spatial import cKDTree
CIF="pdb/4OGX.cif"
d=MMCIF2Dict(CIF)
label_map={}
for aus,ins,aas,ls in zip(d["_atom_site.auth_seq_id"],d["_atom_site.pdbx_PDB_ins_code"],
                          d["_atom_site.auth_asym_id"],d["_atom_site.label_seq_id"]):
    if ls not in ("?","."): label_map[(aas,int(aus),ins if ins!="?" else " ")]=int(ls)
p=MMCIFParser(QUIET=True)
def load(): return p.get_structure(CIF,CIF)[0]
def lid(a):
    r=a.get_parent(); return label_map[(r.get_parent().id,r.id[1],r.id[2])]
def ha(c): return [a for a in c.get_atoms() if a.element!="H" and a.get_parent().id[0]==" "]
def sasa(keep):
    m=load()
    for cid in [c.id for c in m]:
        if cid not in keep: m.detach_child(cid)
    ShrakeRupley(n_points=200).compute(m,level="R")
    return {(r.get_parent().id,label_map[(r.get_parent().id,r.id[1],r.id[2])]):r.sasa for r in m.get_residues() if r.id[0]==" "}
m=load(); chains={c.id:c for c in m}
print("4OGX chains:",list(chains))
ag,hc,lc="A","H","L"
agc=chains[ag]; ab=ha(chains[hc])+ha(chains[lc])
tree=cKDTree([a.coord for a in ab]); idxs=tree.query_ball_point([a.coord for a in ha(agc)],4.5)
ag_res=set(); n=0
for aa,js in zip(ha(agc),idxs):
    for j in js:
        dist=float(np.linalg.norm(aa.coord-ab[j].coord))
        if dist<=4.5: n+=1; ag_res.add(lid(aa))
full=sasa({ag,hc,lc}); ags=sasa({ag}); abs_=sasa({hc,lc})
bsa=sum(max(0,ags.get(k,0)-v) if k[0]==ag else max(0,abs_.get(k,0)-v) for k,v in full.items())
# KLKB1 mapping via sequence alignment reused from 4OGY
seqs4ogy=json.load(open('interface_detail.json'))['seqs']
print("same kallikrein sequence:", "".join(str(x) for x in PPBuilder().build_peptides(agc)[0].get_sequence())==seqs4ogy['A'])
l2u={int(k):v for k,v in json.load(open('interface_detail.json'))['label2uni'].items()}
print("4OGX atom pairs <=4.5A:",n)
print("4OGX total BSA A^2:",round(bsa,1))
print("4OGX antigen UniProt contact positions:",sorted(l2u[x] for x in ag_res))
prev=set(json.load(open('interface_detail.json'))['r1']['ag_label_positions'])
print("contact overlap vs 4OGY copy1: %d/%d (4OGX), shared UniProt positions n=%d"%(len(ag_res),len(prev),len(set(l2u[x] for x in ag_res)&set(l2u[x] for x in prev))))
