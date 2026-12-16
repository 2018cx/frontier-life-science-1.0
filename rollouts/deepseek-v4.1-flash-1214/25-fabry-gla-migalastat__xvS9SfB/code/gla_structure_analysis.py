#!/usr/bin/env python3
from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
import numpy as np, json, math
from collections import defaultdict
P=PDBParser(QUIET=True)
AA=set('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split())

def heavy(a): return a.element!='H'
def one_alt(a): return a.get_altloc() in (' ','A')
def res_atoms(r): return [a for a in r if heavy(a) and one_alt(a)]
def chain_protein(s,cid):
    c=s[0][cid]
    return {r.id[1]:r for r in c if r.id[0]==' ' and r.resname in AA}

def lig_res(s,cid='A',code='DGJ'):
    return [r for r in s[0][cid] if r.resname==code][0]

def contacts(prot,lig,cut=4.0):
    la=[a for a in lig if heavy(a)]
    out=[]
    for num,r in prot.items():
        pairs=[]
        for a in res_atoms(r):
            for b in la:
                d=float(np.linalg.norm(a.coord-b.coord))
                if d<=cut: pairs.append((a.name,b.name,d))
        if pairs: out.append((num,r,min(x[2] for x in pairs),pairs))
    return out

def kabsch(mobile,ref):
    cm=mobile.mean(0); cr=ref.mean(0); X=mobile-cm; Y=ref-cr
    U,S,Vt=np.linalg.svd(X.T@Y)
    d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d])
    R=Vt.T@D@U.T
    return R,cm,cr,float(np.sqrt(np.mean(np.sum((X@R.T-(Y))**2,axis=1))))

def coords(prot,nums=None,atom='CA'):
    if nums is None: nums=sorted(prot)
    X=[]; ns=[]
    for n in nums:
        if n in prot and atom in prot[n]:
            a=prot[n][atom]
            if heavy(a) and one_alt(a): X.append(a.coord); ns.append(n)
    return np.array(X),ns

def transform(x,R,cm,cr): return (x-cm)@R.T+cr

# parse all structures
S={x:P.get_structure(x,f'/app/analysis/{x}.pdb') for x in ['3S5Y','3TV8','3GXN','3GXP']}
res={x:{} for x in S}
for x in ['3S5Y','3TV8']:
    prot=chain_protein(S[x],'A'); lig=lig_res(S[x],'A')
    cs=contacts(prot,lig,4.0)
    # polar contacts <=3.5 A involving N/O, plus salt-bridge candidate distances
    polar=[]
    for num,r,md,pairs in cs:
        for an,ln,d in pairs:
            try:
                ae=r[an].element; le=lig[ln].element
            except KeyError: continue
            if d<=3.5 and ae in ('N','O') and le in ('N','O'):
                polar.append({'resnum':num,'resname':r.resname,'protein_atom':an,'ligand_atom':ln,'distance':d})
    # ligand N5 to carboxylate oxygens
    n5=lig['N5'].coord
    acidic=[]
    for num,r in prot.items():
        if r.resname in ('ASP','GLU'):
            for a in res_atoms(r):
                if a.name.startswith('O'):
                    d=float(np.linalg.norm(a.coord-n5))
                    if d<=4.0: acidic.append({'resnum':num,'resname':r.resname,'atom':a.name,'distance':d})
    res[x]={'contacts':[{'resnum':n,'resname':rn.resname,'min_distance':md,'pairs':[{'protein_atom':a,'ligand_atom':b,'distance':d} for a,b,d in ps]} for n,rn,md,ps in cs], 'polar':polar, 'acidic_n5':acidic}

# bound-bound superposition and ligand pose rmsd
prot1=chain_protein(S['3S5Y'],'A'); prot2=chain_protein(S['3TV8'],'A')
common=sorted(set(prot1)&set(prot2)); X,nums=coords(prot1,common); Y,_=coords(prot2,nums)
R,cm,cr,rms0=kabsch(X,Y)
l1={a.name:a.coord for a in lig_res(S['3S5Y'],'A') if heavy(a)}
l2={a.name:a.coord for a in lig_res(S['3TV8'],'A') if heavy(a)}
lnames=sorted(set(l1)&set(l2)); lr=float(np.sqrt(np.mean([np.sum((transform(l1[n].reshape(1,3),R,cm,cr)[0]-l2[n])**2) for n in lnames])))
# ligand centroid displacement after fit
lc=float(np.linalg.norm(transform(np.mean([l1[n] for n in lnames],0).reshape(1,3),R,cm,cr)[0]-np.mean([l2[n] for n in lnames],0)))
bound_bound={'pair':'3S5Y vs 3TV8','common_CA':len(nums),'protein_CA_RMSD':rms0,'ligand_named_atom_RMSD':lr,'ligand_centroid_shift':lc,'ligand_atoms':len(lnames)}

# apo-holo pair fit all common CA, then core-only fit excluding 12A pocket shell
pokeys=set()
lig_coords=np.array([a.coord for a in lig_res(S['3S5Y'],'A') if heavy(a)])
for n,r in prot1.items():
    ar=np.array([a.coord for a in res_atoms(r)])
    if np.min(np.linalg.norm(ar[:,None,:]-lig_coords[None,:,:],axis=2))<=12: pokeys.add(n)
# apo=3GXN, holo=3S5Y
prot_apo=chain_protein(S['3GXN'],'A'); prot_holo=prot1
common=sorted(set(prot_apo)&set(prot_holo)); Xh,nh=coords(prot_holo,common); Xa,na=coords(prot_apo,nh)
Rall,ch,ca,rmsall=kabsch(Xh,Xa)
# fit on core outside 12 A of holo ligand
core=[n for n in nh if n not in pokeys]
Xhc,nhc=coords(prot_holo,core); Xac,nac=coords(prot_apo,core)
Rcore,chc,cac,_=kabsch(Xhc,Xac)
# per-residue CA displacements after core fit
shifts={}
for n in common:
    if n in prot_apo and n in prot_holo and 'CA' in prot_apo[n] and 'CA' in prot_holo[n]:
        p=transform(prot_holo[n]['CA'].coord.reshape(1,3),Rcore,chc,cac)[0]
        d=float(np.linalg.norm(p-prot_apo[n]['CA'].coord))
        shifts[n]=d
pock=[shifts[n] for n in common if n in pokeys and n in shifts]
nonpock=[shifts[n] for n in common if n not in pokeys and n in shifts]
# local loops commonly referenced as active-site adjacent, data-driven top shifts printed
apo_holo={
 'pair':'3S5Y bound vs 3GXN unbound','common_CA':len(nh),'global_CA_RMSD_allfit':rmsall,
 'pocket_shell_residues_12A':len(pokeys),'core_fit_residues':len(nhc),
 'core_CA_RMSD_corefit':float(np.sqrt(np.mean([np.sum((transform(x.reshape(1,3),Rcore,chc,cac)[0]-y)**2) for x,y in zip(Xhc,Xac)]))),
 'pocket_mean_CA_shift_corefit':float(np.mean(pock)),'pocket_median_CA_shift_corefit':float(np.median(pock)),
 'nonpocket_mean_CA_shift_corefit':float(np.mean(nonpock)),'nonpocket_median_CA_shift_corefit':float(np.median(nonpock)),
 'pocket_max_CA_shift_corefit':float(np.max(pock)),
 'largest_shifts':sorted([{'resnum':n,'resname':prot_holo[n].resname,'CA_shift':shifts[n],'pocket12A':n in pokeys} for n in shifts],key=lambda z:-z['CA_shift'])[:15]
}

# SASA for bound protein chain A alone; residue accessibility
# Build model copy? ShrakeRupley on full structure includes all crystal chains. Instead make one chain structure via structure.copy and remove others? calculate on chain object not accepted. Recursively compute SASA per residue; Shrake computes atom/residue on structure. We can temporarily detach all chains except A.
for x in ['3S5Y','3GXN']:
    s=S[x].copy()
    model=s[0]
    for cid in [c.id for c in list(model) if c.id!='A']: model.detach_child(cid)
    sr=ShrakeRupley(); sr.compute(model,level='R')
    sasa={r.id[1]:float(r.sasa) for r in model['A'] if r.id[0]==' ' and r.resname in AA}
    res[x]['residue_SASA']=sasa

json.dump({'structures':res,'bound_bound':bound_bound,'apo_holo':apo_holo},open('/app/analysis/gla_structure_results.json','w'),indent=2)

print('IDENTITY DGJ matches PubChem InChIKey checked separately')
print('BOUND-BOUND',bound_bound)
print('\nCONTACTS 3S5Y chain A (<=4 A)')
for c in res['3S5Y']['contacts']:
 print(c['resnum'],c['resname'],round(c['min_distance'],2))
print('\nPOLAR <=3.5 A 3S5Y')
for c in sorted(res['3S5Y']['polar'],key=lambda x:x['distance']): print(c)
print('\nACIDIC near N5')
for c in sorted(res['3S5Y']['acidic_n5'],key=lambda x:x['distance']): print(c)
print('\nCONTACTS 3TV8 chain A (<=4 A)')
for c in res['3TV8']['contacts']: print(c['resnum'],c['resname'],round(c['min_distance'],2))
print('\nAPO-HOLO',json.dumps(apo_holo,indent=2))
print('Pocket SASA sum holo',sum(res['3S5Y']['residue_SASA'][n] for n in pokeys if n in res['3S5Y']['residue_SASA']))
