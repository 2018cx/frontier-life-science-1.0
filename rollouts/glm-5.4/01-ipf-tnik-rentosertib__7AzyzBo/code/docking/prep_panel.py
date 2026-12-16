import gemmi, numpy as np, json
box = {}
for pid, lig in [('4U40', 'ANP'), ('9VOB', None), ('6P5S', None), ('1O43', '821'), ('2G1T', '112'), ('8X3M', 'B8Z')]:
    st = gemmi.read_structure(f'{pid}.cif.gz'); st.setup_entities()
    isaa = lambda r: gemmi.find_tabulated_residue(r.name).is_amino_acid()
    ligs = [r for ch in st[0] for r in ch if not isaa(r) and len(r) >= 10]
    if lig:
        ligs = [r for r in ligs if r.name == lig]
    L = max(ligs, key=lambda r: len(r))
    xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in L])
    best = None
    for ch in st[0]:
        n = 0
        for r in ch:
            if not isaa(r):
                continue
            for a in r:
                q = np.array([a.pos.x, a.pos.y, a.pos.z])
                if np.min(np.linalg.norm(xyz - q, axis=1)) < 5:
                    n += 1
        if best is None or n > best[0]:
            best = (n, ch)
    n, ch = best
    out = gemmi.Structure(); out.spacegroup_hm = 'P 1'; out.cell = gemmi.UnitCell(300, 300, 300, 90, 90, 90)
    out.add_model(gemmi.Model('1')); nc = out[0].add_chain('A')
    for r in ch:
        if not isaa(r):
            continue
        nr = nc.add_residue(r)
        for a in list(nr):
            if a.element.name == 'H' or a.occ == 0:
                nr.remove_atom(a)
    out.setup_entities(); out.write_pdb(f'rec_{pid}.pdb')
    box[pid] = dict(ligand=L.name, n_lig_atoms=len(L), center=xyz.mean(0).round(3).tolist(), chain=ch.name, n_contacts_lt5A=n)
    print(pid, box[pid])
json.dump(box, open('panel_boxes.json', 'w'), indent=1)
