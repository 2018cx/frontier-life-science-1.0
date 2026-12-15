import json, warnings
warnings.filterwarnings('ignore')
from Bio.PDB import MMCIFParser, NeighborSearch, PPBuilder, Superimposer
from Bio.PDB.Polypeptide import is_aa
from Bio import Align

PDBIDS = ['6FS6','6FS7','6FS8','6FS9','8T5V','8T5W','7K0W','7KAF','7KBC']
REF = {'A':'sequences/PA_A_Cal09_C3W5S0.fasta','B':'sequences/PA_B_Memphis03_Q5V8Z9.fasta'}
KEY = {'A':{41:'H',80:'E',108:'D',119:'E',134:'K',38:'I',36:'A'},
       'B':{41:'H',81:'E',109:'D',120:'E',135:'K',38:'I'}}

def read_fasta(p):
    return ''.join(l.strip() for l in open(p) if not l.startswith('>'))
refseq = {k: read_fasta(v) for k,v in REF.items()}
parser = MMCIFParser(QUIET=True); ppb = PPBuilder()

def rep_atoms(entity):
    out=[]
    for a in entity.get_atoms():
        if a.is_disordered():
            try: a=a.disordered_get('A')
            except Exception: a=a.disordered_get()
        out.append(a)
    return out

def atom_id(a):
    r=a.get_parent(); return f"{r.get_resname()}{r.get_id()[1]}:{a.get_name()}"

loaded={}
for pid in PDBIDS:
    s=parser.get_structure(pid,f'pdb/{pid}.cif'); model=s[0]; chain=model['A']
    res_list=[r for r in chain.get_residues() if is_aa(r) and r.id[0]==' ']
    kind='B' if pid in ('6FS8','6FS9') else 'A'
    # numbering check: canonical key residues must land on same-numbered structure residues
    checks={}
    for pos,aa in KEY[kind].items():
        m=[r for r in res_list if r.id[1]==pos]
        checks[pos]=(aa, m[0].get_resname() if m else None)
    lig=[r for r in chain.get_residues() if r.resname=='E4Z'][0]
    lig_atoms=rep_atoms(lig)
    mn_res=[r for r in chain.get_residues() if r.resname=='MN']
    mn_atoms=[rep_atoms(r)[0] for r in mn_res]
    prot_atoms=[a for r in res_list for a in rep_atoms(r)]
    ns=NeighborSearch(prot_atoms)
    pocket={}
    for la in lig_atoms:
        for a in ns.search(la.coord,5.0,level='A'):
            r=a.get_parent(); pocket.setdefault(r.id[1],set()).add(a.get_name())
    lig_mn=[]; prot_mn=[]
    mn_mn = round(float(mn_atoms[0]-mn_atoms[1]),2) if len(mn_atoms)==2 else None
    for i,mn in enumerate(mn_atoms,1):
        for la in lig_atoms:
            d=float(mn-la)
            if d<=2.8 and la.element in ('O','N'): lig_mn.append((f"Mn{i}",la.get_id(),round(d,2)))
        for pa in prot_atoms:
            d=float(mn-pa)
            if d<=2.8 and pa.element in ('O','N'): prot_mn.append((f"Mn{i}",atom_id(pa),round(d,2)))
            elif d<=3.2 and pa.element in ('O','N'): prot_mn.append((f"Mn{i}",atom_id(pa),round(d,2)+0.0))
    hb=[]; hyd=[]
    for la in lig_atoms:
        for pa in prot_atoms:
            d=float(la-pa)
            if d<=3.5 and la.element in ('O','N') and pa.element in ('O','N'):
                hb.append((atom_id(pa),la.get_id(),round(d,2)))
            if d<=4.0 and la.element=='C' and pa.element=='C':
                hyd.append((pa.get_parent().id[1],pa.get_parent().resname,round(d,2)))
    # variant residue geometry: nearest ligand heavy-atom distance at 36/38/119
    variant_dist={}
    for pos in (36,38,119,120):
        m=[r for r in res_list if r.id[1]==pos]
        if not m: continue
        ds=min((float(a-la),a.get_name(),la.get_id()) for a in rep_atoms(m[0]) for la in lig_atoms)
        variant_dist[pos]=(m[0].get_resname(),round(ds[0],2),ds[1],ds[2])
    loaded[pid]=dict(chain=chain,res_list=res_list,lig_atoms=lig_atoms,kind=kind)
    json.dump({'key_residue_check':{str(k):v for k,v in checks.items()},
        'n_mn':len(mn_atoms),'mn_mn':mn_mn,'lig_mn':sorted(lig_mn),'prot_mn':sorted(prot_mn),
        'pocket5A':{str(k):sorted(v) for k,v in sorted(pocket.items())},
        'hbonds':sorted(set(hb)),
        'hydroph':sorted(set((rn,aa) for rn,aa,d in hyd)),
        'hydroph_min':{f"{rn}{aa}":min(d for r2,a2,d in hyd if r2==rn and a2==aa) for rn,aa in set((x[0],x[1]) for x in hyd)},
        'variant_geom':{str(k):v for k,v in variant_dist.items()},
        'lig_occ':sorted(set(round(float(a.get_occupancy()),2) for a in lig_atoms)),
        'lig_meanB':round(sum(float(a.get_bfactor()) for a in lig_atoms)/len(lig_atoms),1)},
        open(f'results/contacts_{pid}.json','w'),indent=1)

# ---- ligand pose RMSD after protein backbone alignment, within species ----
def lig_rmsd(p1,p2):
    c1,c2=loaded[p1]['chain'],loaded[p2]['chain']
    common=sorted(set(r.id[1] for r in c1.get_residues() if is_aa(r)) &
                  set(r.id[1] for r in c2.get_residues() if is_aa(r)))
    ref_atoms=[a for n in common for a in [next((x for x in rep_atoms(c1[n]) if x.get_name()=='CA'),None)] if a]
    mov_atoms=[a for n in common for a in [next((x for x in rep_atoms(c2[n]) if x.get_name()=='CA'),None)] if a]
    sup=Superimposer(); sup.set_atoms(ref_atoms,mov_atoms)
    rot,tran=sup.rotran
    import numpy as np
    h1={a.get_id():a for a in loaded[p1]['lig_atoms'] if a.element!='H'}
    h2={a.get_id():a for a in loaded[p2]['lig_atoms'] if a.element!='H'}
    names=sorted(set(h1)&set(h2))
    p=np.array([h1[n].coord for n in names]); q=np.array([h2[n].coord@rot+tran for n in names])
    return round(float(np.sqrt(((p-q)**2).sum(1).mean())),2), round(float(sup.rms),2)

pairs=[('6FS6','6FS7'),('6FS6','8T5W'),('6FS6','7K0W'),('6FS6','7KAF'),('6FS6','8T5V'),('6FS6','7KBC'),
       ('6FS8','6FS9'),('6FS6','6FS8')]
rmsd={}
for a,b in pairs:
    rmsd[f"{b}_vs_{a}"]=dict(zip(('lig_rmsd','protein_CA_rmsd'),lig_rmsd(a,b)))
json.dump(rmsd,open('results/ligand_rmsd.json','w'),indent=1)
print(json.dumps(rmsd,indent=1))
