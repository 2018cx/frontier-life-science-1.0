import json, warnings, math, os
warnings.filterwarnings('ignore')
from Bio.PDB import MMCIFParser, NeighborSearch, PPBuilder
from Bio.PDB.Polypeptide import is_aa
from Bio import Align

PDBIDS = ['6FS6','6FS7','6FS8','6FS9','8T5V','8T5W','7K0W','7KAF','7KBC']
REF = {'A':'sequences/PA_A_Cal09_C3W5S0.fasta','B':'sequences/PA_B_Memphis03_Q5V8Z9.fasta'}

def read_fasta(p):
    return ''.join(l.strip() for l in open(p) if not l.startswith('>'))

refseq = {k: read_fasta(v) for k,v in REF.items()}
parser = MMCIFParser(QUIET=True)
ppb = PPBuilder()

def representative_atoms(entity):
    out=[]
    for a in entity.get_atoms():
        if a.is_disordered():
            try:
                a = a.disordered_get('A')
            except Exception:
                a = a.disordered_get()
        out.append(a)
    return out

def atom_id(a):
    r=a.get_parent()
    return f"{r.get_resname()}{r.get_id()[1]}:{a.get_name()}"

results={}
for pid in PDBIDS:
    s = parser.get_structure(pid, f'pdb/{pid}.cif')
    model = s[0]
    chain = model['A']
    # ---- numbering validation ----
    pep = ppb.build_peptides(chain)
    struct_seq = ''.join(str(pp.get_sequence()) for pp in pep)
    kind = 'B' if pid in ('6FS8','6FS9') else 'A'
    al = Align.PairwiseAligner()
    al.mode='global'; al.open_gap_score=-10; al.extend_gap_score=-1
    ali = al.align(refseq[kind], struct_seq)[0]
    aligned = ali.aligned
    # map structure residue id -> canonical position
    res_list = [r for r in chain.get_residues() if is_aa(r) and r.id[0]==' ']
    res_id_min = min(r.id[1] for r in res_list); res_id_max=max(r.id[1] for r in res_list)
    # build mapping via alignment path
    coords_ref, coords_struct = aligned
    map_struct2canon={}
    for (rs,re),(ss,se) in zip(coords_ref, coords_struct):
        for k in range(re-rs):
            # structure sequence index ss+k -> residue in res_list (index equals ss+k given standard ordering)
            map_struct2canon[res_list[ss+k].id[1]] = rs+k+1
    numbering_ok = all(map_struct2canon.get(r.id[1])==r.id[1] for r in res_list if r.id[1] in map_struct2canon)
    # ---- ligand & metals ----
    lig_res = [r for r in chain.get_residues() if r.resname=='E4Z']
    mn_res  = [r for r in chain.get_residues() if r.resname=='MN']
    lig_atoms = representative_atoms(lig_res[0]) if lig_res else []
    mn_atoms = representative_atoms(mn_res[0]) if mn_res else []
    # E4Z may have 2 instances (8T5W)
    occ = sorted(set(round(a.get_occupancy(),2) for a in lig_atoms))
    bfac = round(sum(a.get_bfactor() for a in lig_atoms)/len(lig_atoms),1)
    prot_atoms = [a for r in res_list for a in representative_atoms(r)]
    ns = NeighborSearch(prot_atoms)
    # ---- pocket residues <=5A ----
    pocket={}
    for la in lig_atoms:
        for a in ns.search(la.coord, 5.0, level='A'):
            r=a.get_parent()
            pocket.setdefault(r.id[1], set()).add(a.get_name())
    # ---- metal coordination ----
    coord={'mn_mn':None,'ligand_mn':[],'protein_mn':[]}
    if len(mn_atoms)>=2:
        coord['mn_mn']=round(float(mn_atoms[0]-mn_atoms[1]),2)
    for mn in mn_atoms:
        for la in lig_atoms:
            d=mn-la
            if d<=2.8: coord['ligand_mn'].append((mn.get_id(),la.get_id(),round(float(d),2)))
        for pa in prot_atoms:
            if pa.element in ('O','N'):
                d=mn-pa
                if d<=2.8: coord['protein_mn'].append((mn.get_id(),atom_id(pa),round(float(d),2)))
    # ---- H bonds (N/O <=3.5A) and hydrophobic C-C <=4.0A ----
    hbonds=[]; hydroph=[]
    for la in lig_atoms:
        for pa in prot_atoms:
            d=la-pa
            if d<=3.5 and la.element in ('O','N') and pa.element in ('O','N'):
                hbonds.append((atom_id(pa), la.get_id(), round(float(d),2)))
            if d<=4.0 and la.element=='C' and pa.element=='C':
                hydroph.append((f"{pa.get_parent().get_resname()}{pa.get_parent().id[1]}", la.get_id(), round(float(d),2)))
    # dedupe hydrophobic per residue
    hydroph_res={}
    for rn,ln,d in hydroph:
        hydroph_res.setdefault(rn,[]).append((ln,d))
    results[pid]={
      'chain_residues':len(res_list),'res_id_range':[res_id_min,res_id_max],
      'numbering_identity_to_canonical':numbering_ok,
      'seq_aligned_len':len(struct_seq),'lig_occ':occ,'lig_meanB':bfac,
      'n_mn':len(mn_atoms),'mn_mn_dist':coord['mn_mn'],
      'lig_mn':sorted(coord['ligand_mn']),'prot_mn':sorted(coord['protein_mn']),
      'pocket5A':{str(k):sorted(v) for k,v in sorted(pocket.items())},
      'hbonds':sorted(hbonds),'hydroph_res':{k:v for k,v in sorted(hydroph_res.items())},
    }
json.dump(results, open('results/contacts_raw.json','w'), indent=1)
# print concise summary
for pid,d in results.items():
    print(f"\n===== {pid} ===== res {d['res_id_range']} numbering==canonical: {d['numbering_identity_to_canonical']} | E4Z occ {d['lig_occ']} meanB {d['lig_meanB']} | Mn {d['n_mn']} Mn-Mn {d['mn_mn_dist']}A")
    print(" pocket(5A):", ','.join(d['pocket5A'].keys()))
    print(" ligand->Mn:", d['lig_mn'])
    print(" protein->Mn:", d['prot_mn'])
    print(" H-bonds:", d['hbonds'])
    print(" hydrophobic residues:", {k:(min(x[1] for x in v)) for k,v in d['hydroph_res'].items()})
