import gemmi, json, math
# heavy-atom contact analysis: ligand vs protein within cutoff
def analyze(cif, lig_ids):
    st = gemmi.read_structure(cif)
    model = st[0]
    # find ligand atoms
    lig_atoms=[]
    for chain in model:
        for res in chain:
            if res.name in lig_ids:
                for a in res:
                    if a.element != gemmi.Element('H'):
                        lig_atoms.append((res.name, chain.name, res.seqid.num, a))
    contacts={}
    hbonds=[]
    for lname, lchain, lres, la in lig_atoms:
        for chain in model:
            cra = gemmi.ContactSearch(4.5)
            cra.ignore = gemmi.ContactSearch.Ignore.SameResidue
            # brute force: protein residues only
            for res in chain:
                if not gemmi.find_tabulated_residue(res.name).is_amino_acid():
                    continue
                for a in res:
                    if a.element == gemmi.Element('H'): continue
                    d=la.pos.dist(a.pos)
                    if d<=4.5:
                        key=(chain.name, res.seqid.num, res.name)
                        contacts.setdefault(key, set()).add((d, la.name, a.name))
                    # polar H-bond candidate N/O within 3.5 A
                    if d<=3.5 and a.element in (gemmi.Element('N'), gemmi.Element('O')) and la.element in (gemmi.Element('N'), gemmi.Element('O')):
                        hbonds.append((lname, la.name, res.name, res.seqid.num, a.name, round(d,2)))
    # summarize per residue minimal distance
    summ=[]
    for (ch,num,name), ds in sorted(contacts.items(), key=lambda kv: min(d for d,_,_ in kv[1])):
        mind=min(d for d,_,_ in ds)
        summ.append((num, name, round(mind,2), sorted({la for _,la,_ in ds})))
    return summ, sorted(set(hbonds), key=lambda x:x[-1])
for entry, ligs in [('6NZP',{'LB7','CL'}),('6NZQ',{'LB4'}),('6NZR',{'LAJ','SO4'})]:
    print('='*30, entry)
    summ, hb = analyze(f'/app/analysis/struct/pdb/{entry}.cif', ligs)
    print('residue contacts (<=4.5A), exclude solvent ions:')
    for num,name,d,las in summ:
        if name not in ('CL','SO4','HOH','EDO'):
            print(f'  {name:4s} {num:4d}  minD={d:4.2f}  ligand atoms={las}')
    print('polar contacts <=3.5A:')
    for h in hb: print('  ',h)
