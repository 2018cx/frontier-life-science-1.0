#!/usr/bin/env python3
"""Evaluate deposited 2mFo-DFc and mFo-DFc density at rentosertib atoms in PDB 8ZML."""
import gemmi, numpy as np, pandas as pd, json, os
ROOT='/app/data/raw/target_drug'; TAB='/app/analysis/tables'
doc=gemmi.cif.read_file(f'{ROOT}/8ZML-sf.cif'); rb=gemmi.as_refln_blocks(doc)[0]
mtz=gemmi.CifToMtz().convert_block_to_mtz(rb)
st=gemmi.read_structure(f'{ROOT}/8ZML.cif'); model=st[0]
maps={'2mFo-DFc':mtz.transform_f_phi_to_map('FWT','PHWT'),'mFo-DFc':mtz.transform_f_phi_to_map('DELFWT','PHDELWT')}
for g in maps.values(): g.normalize()
rows=[]
for chain in model:
    for res in chain:
        if res.name=='A1D8H':
            for atom in res:
                if atom.element.name=='H': continue
                rec={'chain':chain.name,'atom':atom.name,'element':atom.element.name,'b':atom.b_iso,'occupancy':atom.occ}
                for name,g in maps.items(): rec[name]=g.interpolate_value(atom.pos)
                rows.append(rec)
        elif res.entity_type==gemmi.EntityType.Polymer:
            for atom in res:
                if atom.element.name=='H': continue
                rec={'chain':chain.name,'atom':atom.name,'element':atom.element.name,'b':atom.b_iso,'occupancy':atom.occ,'residue':res.name,'seqid':res.seqid.num}
                for name,g in maps.items(): rec[name]=g.interpolate_value(atom.pos)
                rows.append({'chain':chain.name,'atom':atom.name,'element':atom.element.name,'b':atom.b_iso,'occupancy':atom.occ,'2mFo-DFc':rec['2mFo-DFc'],'mFo-DFc':rec['mFo-DFc'],'residue':res.name,'seqid':res.seqid.num})
lig=pd.DataFrame([r for r in rows if 'residue' not in r]); prot=pd.DataFrame([r for r in rows if 'residue' in r])
lig.to_csv(f'{TAB}/8ZML_rentosertib_atom_density.tsv',sep='\t',index=False)
out={'map_coefficients':{'2mFo-DFc':'FWT/PHWT','mFo-DFc':'DELFWT/PHDELWT'},'map_normalization':'each map normalized to zero mean and unit RMS over the unit cell','ligand':{},'protein':{}}
for label,d in [('ligand',lig),('protein',prot)]:
    for m in maps:
        x=d[m].to_numpy(float)
        out[label][m]={'n_atoms':len(x),'mean_sigma':float(x.mean()),'median_sigma':float(np.median(x)),'min_sigma':float(x.min()),'max_sigma':float(x.max()),'fraction_ge_1sigma':float((x>=1).mean()),'fraction_ge_2sigma':float((x>=2).mean()),'fraction_ge_3sigma':float((x>=3).mean())}
out['ligand_by_chain']={}
for ch,d in lig.groupby('chain'):
    out['ligand_by_chain'][ch]={m:{k:float(v) for k,v in {'mean_sigma':d[m].mean(),'median_sigma':d[m].median(),'min_sigma':d[m].min(),'fraction_ge_1sigma':(d[m]>=1).mean(),'fraction_ge_2sigma':(d[m]>=2).mean()}.items()} for m in maps}
json.dump(out,open(f'{TAB}/8ZML_ligand_density_summary.json','w'),indent=1)
print(json.dumps(out,indent=1))
