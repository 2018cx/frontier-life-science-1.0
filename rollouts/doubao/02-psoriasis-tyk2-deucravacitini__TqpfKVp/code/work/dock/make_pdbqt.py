import sys
# Minimal AD4 PDBQT writer for protein receptors (no hydrogens, Gasteiger omitted -> 0 charge; Vina derives terms from AD types)
AD4_N_DONOR_RES={'LYS':['NZ'],'ARG':['NH1','NH2','NE'],'ASN':['ND2'],'GLN':['NE2'],'TRP':['NE1'],'HIS':['NE2']}
AD4_N_ACC_HIS=['ND1']
AD4_A_CARB={'ASP':['CG'],'GLU':['CD']}
def ad4_type(resname, atom):
    el=atom.element; name=atom.name
    if el=='O': return 'OA'
    if el=='S': return 'S'
    if el=='N':
        if resname=='HIS' and name in AD4_N_ACC_HIS: return 'NA'
        return 'N'
    if el=='C':
        if name=='C' or (resname in AD4_A_CARB and name in AD4_A_CARB[resname]): return 'A'
        return 'C'
    if el in ('F','CL','BR','I'): return el.capitalize()[:2]
    if el=='MG': return 'Mg'
    return el
def convert(pdb, pdbqt):
    from Bio.PDB.PDBParser import PDBParser
    st=PDBParser(QUIET=True).get_structure('s',pdb)
    lines=[]; serial=0
    for atom in st.get_atoms():
        if atom.element=='H': continue
        res=atom.get_parent(); ch=res.get_parent()
        rn=res.resname
        t=ad4_type(rn,atom)
        serial+=1
        an=atom.name
        an4=(an.ljust(4) if len(an)<4 else an)[:4]
        x,y,z=atom.coord
        lines.append(f"ATOM  {serial:5d} {an4} {rn:>3s} {ch.id:1s}{res.id[1]:4d}    {x:8.3f}{y:8.3f}{z:8.3f}{1.0:6.2f}{0.0:6.2f}    {0.0:6.3f} {t:<2s}")
    lines.append('TER')
    open(pdbqt,'w').write('\n'.join(lines)+'\n')
    print(pdbqt,'atoms',serial)
if __name__=='__main__':
    convert(sys.argv[1],sys.argv[2])
