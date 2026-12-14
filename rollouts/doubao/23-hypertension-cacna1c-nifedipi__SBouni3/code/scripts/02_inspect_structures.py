import gemmi
for pdb in ["6jp5","8we8","8hmb","8we6"]:
    st=gemmi.read_structure(f"/app/analysis/struct/{pdb}.cif.gz")
    print("="*70); print(pdb, "models:",len(st))
    for ent in st.entities:
        print(f"  entity {ent.name[:65]:65s} type={ent.entity_type.name}")
    seen=set()
    for chain in st[0]:
        for res in chain:
            if res.kind==gemmi.ResidueKind.NONPOLYMER and res.name not in seen:
                seen.add(res.name)
                comp=st.get_entity(res.name)
                cname=comp.name if comp else "?"
                print(f"    ligand chain={chain.name} comp={res.name:4s} name={cname[:95]}")
