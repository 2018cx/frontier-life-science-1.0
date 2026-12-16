from Bio.PDB import PDBParser
import numpy as np, json, math

def distance(a,b): return float(np.linalg.norm(a.coord-b.coord))
results={}
for pid,ligand_chains in [('5YLU',['1']),('5YLV',['2'])]:
    m=PDBParser(QUIET=True).get_structure(pid,f'/app/analysis/data/{pid}.pdb')[0]
    protein={c.id:[r for r in c if r.id[0]==' '] for c in m if c.id in ('A','B')}
    ligatoms=[]
    for cid in ligand_chains:
        for atom in m[cid].get_atoms():
            if atom.element!='H' and atom.get_parent().resname not in {'HOH','NAG','PCW'}: ligatoms.append(atom)
    cys=[]
    for ch,residues in protein.items():
        for r in residues:
            if r.resname=='CYS' and 'SG' in r:
                d=min(distance(r['SG'],a) for a in ligatoms)
                cys.append({'chain':ch,'residue':r.id[1],'min_A':round(d,3)})
    cys=sorted(cys,key=lambda x:x['min_A'])
    contacts=[]
    for ch,residues in protein.items():
        for r in residues:
            dist=[]
            for atom in r.get_atoms():
                for a in ligatoms:
                    d=distance(atom,a)
                    if d <= 4.5: dist.append((d,atom.name,a.name,a.get_parent().resname,a.id[1]))
            if dist:
                best=min(dist)
                contacts.append({'chain':ch,'residue':r.id[1],'resname':r.resname,'min_A':round(best[0],2),'protein_atom':best[1],'ligand_atom':best[2]})
    contacts=sorted(contacts,key=lambda x:x['min_A'])
    results[pid]={'ligand_residues':sorted(set(a.get_parent().resname for a in ligatoms)),'n_ligand_heavy_atoms':len(ligatoms),'nearest_cysteines':cys[:10],'contacts_within_4p5A':contacts}

# K+ site in 6JXH using NCBI PDB text (some records have missing coordinates)
def atom_rows(fn):
    out=[]
    for line in open(fn,errors='ignore'):
        if line.startswith(('ATOM  ','HETATM')):
            try:
                out.append({'rec':line[:6].strip(),'atom':line[12:16].strip(),'resname':line[17:20].strip(),
                            'chain':line[21],'resseq':int(line[22:26]),'xyz':np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])})
            except ValueError: pass
    return out
rows=atom_rows('/app/analysis/data/6JXH.pdb')
kions=[r for r in rows if r['resname']=='K']
kcontacts=[]
for ki,k in enumerate(kions):
    cs=[]
    for r in rows:
        if r['rec']!='ATOM': continue
        d=float(np.linalg.norm(k['xyz']-r['xyz']))
        if d<=4.0: cs.append({'chain':r['chain'],'residue':r['resseq'],'resname':r['resname'],'atom':r['atom'],'A':round(d,2)})
    kcontacts.append({'ion_index':ki,'chain':k['chain'],'contacts_within_4A':sorted(cs,key=lambda x:x['A'])})
results['6JXH']={'potassium_sites':kcontacts}
with open('/app/analysis/structure_results.json','w') as f: json.dump(results,f,indent=2)
print(json.dumps(results,indent=2)[:12000])
