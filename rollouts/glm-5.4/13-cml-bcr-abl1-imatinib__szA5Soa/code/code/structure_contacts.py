"""Measure imatinib (STI) engagement of ABL kinase domain from PDB coordinates.
Direct measurement from deposited X-ray models: protein-ligand contacts, H-bonds,
DFG motif geometry, alphaC Glu-Lys salt bridge, ligand displacement between entries."""
import warnings, json, itertools, math
warnings.filterwarnings('ignore')
from Bio.PDB import MMCIFParser, Superimposer
from Bio.PDB.vectors import Vector
import numpy as np

OUT = '/app/analysis/tables'
parser = MMCIFParser(QUIET=True)
resnames = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def dihedral(p0,p1,p2,p3):
    b0 = p0-p1; b1 = p2-p1; b2 = p3-p2
    b1n = b1/np.linalg.norm(b1)
    v = b0 - np.dot(b0,b1n)*b1n
    w = b2 - np.dot(b2,b1n)*b1n
    x = np.dot(v,w); y = np.dot(np.cross(b1n,v),w)
    return math.degrees(math.atan2(y,x))

def ring_centroid(res, atoms):
    return np.mean([a.get_coord() for a in res if a.get_id() in atoms], axis=0)

def analyse(entry, chains):
    s = parser.get_structure(entry, f'/app/data/raw/pdb/{entry}.cif')
    recs=[]
    for ch in s[0]:
        if ch.id not in chains: continue
        res = list(ch)
        lig = [r for r in res if r.id[0]=='H_STI']
        prot = [r for r in res if r.id[0]==' ']
        if not lig: continue
        lig = lig[0]
        resmap = {r.id[1]: r for r in prot}
        seq3 = {i: resnames.get(resmap[i].get_resname(),'X') for i in resmap}
        # sanity: locate DFG and HRD motifs by sequence
        dfg=[i for i in resmap if seq3[i]=='D' and seq3.get(i+1)=='F' and seq3.get(i+2)=='G' and 350<i<420]
        hrd=[i for i in resmap if seq3[i]=='H' and seq3.get(i+1)=='R' and seq3.get(i+2)=='D']
        d = dfg[0]
        contacts={}
        for a in lig:
            if a.element=='H': continue
            for r in prot:
                for b in r:
                    if b.element=='H': continue
                    dist=np.linalg.norm(a.get_coord()-b.get_coord())
                    if dist<4.0:
                        contacts.setdefault((r.id[1], seq3[r.id[1]]),[]).append((a.get_id(),b.get_id(),round(float(dist),2)))
        hb=[]
        for a in lig:
            if a.element not in ('N','O'): continue
            for r in prot:
                for b in r:
                    if b.element not in ('N','O'): continue
                    dist=np.linalg.norm(a.get_coord()-b.get_coord())
                    if dist<3.5:
                        hb.append((f"{seq3[r.id[1]]}{r.id[1]}", b.get_id(), a.get_id(), round(float(dist),2)))
        # buried fraction of ligand heavy atoms: atoms with no solvent probe (1.4A) position not clashing
        D=resmap[d]; F=resmap[d+1]
        chi1_asp = dihedral(D['N'].get_coord(),D['CA'].get_coord(),D['CB'].get_coord(),D['CG'].get_coord())
        chi1_phe = dihedral(F['N'].get_coord(),F['CA'].get_coord(),F['CB'].get_coord(),F['CG'].get_coord())
        chi2_phe = dihedral(F['CA'].get_coord(),F['CB'].get_coord(),F['CG'].get_coord(),F['CD1'].get_coord())
        # Phe382 ring position relative to catalytic His (R-spine) and to alphaC
        phe_c = ring_centroid(F,['CE1'])
        his = [i for i in resmap if seq3[i]=='H' and 355<i<370 and i in hrd]
        h361 = resmap[hrd[0]]
        his_c = ring_centroid(h361,['CE1'])
        # alphaC Glu-Lys
        # catalytic Lys by VAIK motif; alphaC Glu = nearest Glu to catalytic Lys NZ
        lys=[i for i in resmap if seq3[i]=='K' and seq3.get(i-3)=='V' and seq3.get(i-2)=='A' and seq3.get(i-1)=='V']
        k=resmap[lys[0]]
        knz=k['NZ'].get_coord()
        glu=sorted([i for i in resmap if seq3[i]=='E' and 200<i<320], key=lambda i: min(np.linalg.norm(a.get_coord()-knz) for a in resmap[i] if a.element=='O'))
        g=resmap[glu[0]]
        offset = d - 381  # 1IEP/2HYY numbering (DFG Asp = 381); 1OPJ/3K5V are +19
        oes=[a.get_coord() for a in g if a.element=='O']
        dz=min(np.linalg.norm(o-knz) for o in oes); dz1=max(np.linalg.norm(o-knz) for o in oes)
        recs.append(dict(entry=entry, chain=ch.id, res_range=f"{min(resmap)}-{max(resmap)}", dfg_asp=d, numbering_offset=offset, his361=hrd[0],
                         chi1_dfg_asp=round(chi1_asp,1), chi1_dfg_phe=round(chi1_phe,1), chi2_dfg_phe=round(chi2_phe,1),
                         dist_phe382CE1_his361CE1=round(float(np.linalg.norm(phe_c-his_c)),2),
                         glu=glu[0], lys=lys[0], salt_Glu_OE2_Lys_NZ=round(float(dz),2), salt_Glu_OE1_Lys_NZ=round(float(dz1),2),
                         n_contacts=len(contacts), contacts={f"{k[1]}{k[0]}":sorted(set((x[1],x[0],x[2]) for x in v)) for k,v in contacts.items()},
                         hbonds=hb, lig_atoms=len(lig)))
    return recs, s

allrecs=[]
for e,ch in [('1IEP',['A','B']),('1OPJ',['A','B']),('2HYY',['A','B','C','D']),('3K5V',['A','B'])]:
    r,s = analyse(e,ch)
    allrecs+=r
json.dump(allrecs, open(f'{OUT}/structure_contacts.json','w'), indent=1)
for r in allrecs:
    print(r['entry'], r['chain'], r['res_range'], 'offset', r['numbering_offset'], 'DFG-Asp', r['dfg_asp'], 'His', r['his361'], 'chi1Asp', r['chi1_dfg_asp'], 'chi1Phe', r['chi1_dfg_phe'], 'chi2Phe', r['chi2_dfg_phe'], 'PheCE1-HisCE1', r['dist_phe382CE1_his361CE1'], 'saltE', r['glu'], 'K', r['lys'], 'salt', r['salt_Glu_OE2_Lys_NZ'], r['salt_Glu_OE1_Lys_NZ'], 'ncontacts', r['n_contacts'])
    print('   contact residues (auth):', ' '.join(sorted(r['contacts'], key=lambda x:int(x[1:]))))
    print('   hbonds:', r['hbonds'])
