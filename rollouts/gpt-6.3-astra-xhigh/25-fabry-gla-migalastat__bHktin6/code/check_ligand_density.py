from pathlib import Path
import gemmi,numpy as np,json
root=Path('/app/analysis/raw'); out=Path('/app/analysis/results')
# Convert observed structure factors and calculate a ligand-omit phase estimate from the deposited protein model.
doc=gemmi.cif.read_file(str(root/'3S5Y-sf.cif')); rb=gemmi.as_refln_blocks(doc)[0]; mtz=gemmi.CifToMtz().convert_block_to_mtz(rb)
# coordinates with every DGJ residue removed, leaving the protein and other modeled components.
st=gemmi.read_structure(str(root/'3S5Y.cif')); model=st[0]
for chain in model:
    for idx in range(len(chain)-1,-1,-1):
        if chain[idx].name=='DGJ': del chain[idx]
calc=gemmi.StructureFactorCalculatorX(st.cell)
arr=mtz.array.copy(); hkl=arr[:,:3].astype(int); fo=arr[:,4]
fc=np.array([calc.calculate_sf_from_model(model,h) for h in hkl])
arr=np.column_stack([arr,2*fo-np.abs(fc),np.angle(fc,deg=True)])
mtz.add_column('2FOFC_OMIT','F'); mtz.add_column('PHI_OMIT','P'); mtz.set_data(arr.astype(np.float32))
grid=mtz.transform_f_phi_to_map('2FOFC_OMIT','PHI_OMIT',sample_rate=3.0)
# map statistics and values at ligand atom positions, with nearby map points as context.
allvals=np.asarray(grid).ravel(); mean=float(allvals.mean()); sd=float(allvals.std())
S=gemmi.read_structure(str(root/'3S5Y.cif')); hits=[]
for chain_name in ['A','B']:
    lig=next(r for r in S[0][chain_name] if r.name=='DGJ')
    for atom in lig:
        if atom.element.name in ('H','D'):continue
        val=float(grid.interpolate_value(atom.pos)); hits.append({'chain':chain_name,'atom':atom.name,'element':atom.element.name,'density':val,'z_grid':(val-mean)/sd})
summary={'map':'2Fo-Fc approximate ligand-omit map; phases Fc calculated with all DGJ residues deleted, model not re-refined','reflections':mtz.nreflections,'grid_shape':list(grid.shape),'grid_mean':mean,'grid_sd':sd,'atoms':hits,'mean_ligand_atom_z':float(np.mean([x['z_grid'] for x in hits])),'min_ligand_atom_z':float(np.min([x['z_grid'] for x in hits]))}
(out/'ligand_omit_density.json').write_text(json.dumps(summary,indent=2))
print(json.dumps(summary,indent=2))
