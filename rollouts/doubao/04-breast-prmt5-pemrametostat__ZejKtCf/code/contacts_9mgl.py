from Bio.PDB import MMCIFParser
import numpy as np, warnings, json
warnings.filterwarnings('ignore')
p=MMCIFParser(QUIET=True)
s=p.get_structure('9MGL','/app/data/pdb/9MGL.cif')
m=next(s.get_models()); A=m['A']

def heavy(atoms):
    out=[]
    for a in atoms:
        if a.element and a.element.strip()!='H':
            out.append(a)
    return out

lig=[r for r in A.get_residues() if r.get_resname()=='A1BLM'][0]
mta=[r for r in A.get_residues() if r.get_resname()=='MTA'][0]
lat=heavy(lig.get_atoms()); mat=heavy(mta.get_atoms())
prot_res=[r for r in A.get_residues() if r.id[0]==' ']

# 1. all protein residues with a heavy atom within 4.5 A of A1BLM
contacts={}
for r in prot_res:
    ds=[]
    for pa in heavy(r.get_atoms()):
        d=np.linalg.norm(pa.coord[:,None]-np.array([la.coord for la in lat]).T, axis=0).min()
        ds.append((d,pa.get_name()))
    dmin=min(ds)[0]
    if dmin<=4.5:
        contacts[(r.get_resname(),r.id[1])]=round(dmin,2)
print('A1BLM protein residues within 4.5A (resname,resseq:mindist):')
for k,v in sorted(contacts.items(), key=lambda kv: kv[1]): print(' ',k,v)

# 2. polar contacts N/O within 3.5 A
DON={'N','ND1','ND2','NE','NE1','NE2','NH1','NH2','NZ','OG','OG1','OH'}
ACC={'O','OD1','OD2','OE1','OE2','OG','OG1','OH','ND1','NE2'}
pairs=[]
for r in prot_res:
    for pa in heavy(r.get_atoms()):
        if pa.get_name() not in DON and pa.get_name() not in ACC: continue
        for la in lat:
            if la.element not in ('N','O'): continue
            d=np.linalg.norm(pa.coord-la.coord)
            if d<=3.5:
                kind=[]
                if pa.get_name() in DON and la.element in ('N','O'): kind.append('protD->ligA')
                if pa.get_name() in ACC and la.element=='N': kind.append('ligD->protA')
                pairs.append((round(d,2), r.get_resname()+str(r.id[1])+'.'+pa.get_name(), la.get_name(), ';'.join(kind)))
print('\nPolar contacts <=3.5A:')
for x in sorted(pairs): print(' ',x)

# 3. functional residue distances
key_res={324:'SAM-binding',327:'substrate/site',333:'SAM-binding',334:'SAM-binding',392:'SAM-binding',
         419:'SAM-binding',420:'SAM-binding',435:'catalytic E435',444:'catalytic E444'}
print('\nDistance A1BLM -> functional residues:')
for rn,lab in key_res.items():
    r=A[(' ',rn,' ')]
    d=min(np.linalg.norm(pa.coord-la.coord) for pa in heavy(r.get_atoms()) for la in lat)
    print(f'  {rn} ({lab}): {d:.2f} A')

# 4. MTA relationship
dmin=min(np.linalg.norm(a.coord-b.coord) for a in lat for b in mat)
cen_l=np.mean([a.coord for a in lat],axis=0); cen_m=np.mean([b.coord for b in mat],axis=0)
print(f'\nA1BLM-MTA min heavy-atom distance: {dmin:.2f} A; centroid distance: {np.linalg.norm(cen_l-cen_m):.2f} A')
for rn,lab in [(324,'SAM site'),(435,'E435'),(444,'E444')]:
    r=A[(' ',rn,' ')]
    d=min(np.linalg.norm(pa.coord-b.coord) for pa in heavy(r.get_atoms()) for b in mat)
    print(f'MTA -> {rn} ({lab}): {d:.2f} A')

# 5. solvent exposure rough: centroid depth vs protein radius
allc=np.array([a.coord for r in prot_res for a in heavy(r.get_atoms())])
cen=allc.mean(0)
print(f'\nA1BLM centroid distance from protein centroid: {np.linalg.norm(cen_l-cen):.1f} A; MTA: {np.linalg.norm(cen_m-cen):.1f} A')
json.dump({'contacts_4.5':{f'{k[0]}{k[1]}':float(v) for k,v in contacts.items()},'polar':[(float(d),a,b,k) for d,a,b,k in pairs]}, open('/app/analysis/outputs/contacts_9mgl.json','w'), indent=1)
