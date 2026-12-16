import numpy as np, networkx as nx
from rdkit import Chem
from itertools import islice
from pathlib import Path

def crystal_graph_and_coords(pdb,resname):
    lines=Path(pdb).read_text().splitlines(); atoms=[]; ser_to_i={}
    for l in lines:
        if l.startswith(('ATOM  ','HETATM')) and l[17:20].strip()==resname:
            serial=int(l[6:11]); elem=l[76:78].strip() or l[12:16].strip()[0]; name=l[12:16].strip()
            if elem!='H': ser_to_i[serial]=len(atoms);atoms.append((elem,name,np.array([float(l[30:38]),float(l[38:46]),float(l[46:54])])))
    G=nx.Graph();
    for i,(e,n,x) in enumerate(atoms):G.add_node(i,element=e)
    for l in lines:
        if l.startswith('CONECT'):
            nums=[int(l[j:j+5]) for j in range(6,len(l),5) if l[j:j+5].strip().isdigit()]
            if nums[0] in ser_to_i:
                a=ser_to_i[nums[0]]
                for s in nums[1:]:
                    if s in ser_to_i:G.add_edge(a,ser_to_i[s])
    # CONECT can contain only one direction and duplicated bonds; NetworkX removes duplicates.
    return G,np.array([x for e,n,x in atoms]),atoms

def mol_graph(m):
    G=nx.Graph(); mh=Chem.RemoveHs(m)
    conf=mh.GetConformer()
    for a in mh.GetAtoms():G.add_node(a.GetIdx(),element=a.GetSymbol())
    for b in mh.GetBonds():G.add_edge(b.GetBeginAtomIdx(),b.GetEndAtomIdx())
    coords=np.array([[conf.GetAtomPosition(i).x,conf.GetAtomPosition(i).y,conf.GetAtomPosition(i).z] for i in range(mh.GetNumAtoms())])
    return G,coords,[a.GetSymbol() for a in mh.GetAtoms()]

def min_sym_rmsd(pdb,resname,sdf):
    # Use the PDB chemical-component atom IDs to map the resolved PDB atoms onto
    # the ideal SDF atom order. The crystal model can omit a disordered terminal group.
    import gemmi
    b=gemmi.cif.read_file(f'/app/analysis/structures/{resname}.cif').sole_block()
    ids=list(b.find_values('_chem_comp_atom.atom_id'))
    name_to_ideal={name:i for i,name in enumerate(ids)}
    _,xc,atoms=crystal_graph_and_coords(pdb,resname)
    ideal=Chem.SDMolSupplier(f'/app/analysis/structures/{resname}_ideal.sdf',removeHs=False)[0]
    GI,xi,ei=mol_graph(ideal)
    out=[]
    for m in Chem.SDMolSupplier(sdf,removeHs=False):
        if m is None:continue
        GD,xd,el=mol_graph(m)
        nm=lambda a,b:(a['element']==b['element'])
        gm=nx.algorithms.isomorphism.GraphMatcher(GI,GD,node_match=nm)
        vals=[]
        for mp in islice(gm.isomorphisms_iter(),100000):
            # mp ideal index -> docked index
            crystal_ideal=[name_to_ideal[a[1]] for a in atoms]
            dock_idx=[mp[i] for i in crystal_ideal]
            vals.append(np.sqrt(np.mean(np.sum((xc-xd[dock_idx])**2,axis=1))))
        out.append(min(vals) if vals else np.nan)
    return out

if __name__=='__main__':
 import sys
 vals=min_sym_rmsd(sys.argv[1],sys.argv[2],sys.argv[3])
 for i,v in enumerate(vals,1):print(i,f'{v:.3f}',sep='\t')
