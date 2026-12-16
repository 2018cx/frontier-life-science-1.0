#!/usr/bin/env python3
from Bio.PDB import PDBParser
import math, json, csv, os
base='/app/data/raw/pdb'; out='/app/analysis/tables'
parser=PDBParser(QUIET=True)
# UniProt P30613 ligand/active-site annotations from the downloaded JSON
u=json.load(open('/app/data/raw/uniprot_json.json'))
active=[]; fbp=[]
for f in u['features']:
    if f['type']=='Binding site':
        s=f['location']['start']['value']; e=f['location']['end']['value']; lig=f.get('ligand',{}).get('name','')
        if 'fructose' in lig.lower(): fbp.append((s,e,lig))
        else: active.append((s,e,lig))
print('UNIPROT_ACTIVE_SITES',active)
print('UNIPROT_FBP_SITES',fbp)
rows=[]
for sid in ['9WDQ','9WDR','9WDT','9WDO','8XFD','14CK','9WEZ']:
    s=parser.get_structure(sid,f'{base}/{sid}.pdb'); model=next(iter(s))
    ligs=[]
    for c in model:
        for r in c:
            if r.resname.strip()=='WV2': ligs.append((c,r))
    # all non-water hetero ligands
    hetero=[]
    for c in model:
        for r in c:
            if r.id[0].strip()!='' and r.resname.strip() not in ('HOH','WV2'):
                hetero.append((c,r))
    for c,lig in ligs:
        la=[a for a in lig if a.element!='H']
        def mind(r):
            ra=[a for a in r if a.element!='H']
            return min(math.dist(a.coord,b.coord) for a in ra for b in la)
        # nearest other hetero ligand
        near=[]
        for c2,r2 in hetero:
            d=mind(r2); near.append((d,c2.id,r2.resname.strip(),r2.id[1]))
        near.sort()
        # distance to annotated active/FBP residues by residue number, across all chains
        def annotated_distance(spans):
            ds=[]
            for c2 in model:
                for r2 in c2:
                    if r2.id[0].strip()!='': continue
                    ri=r2.id[1]
                    if any(s<=ri<=e for s,e,_ in spans):
                        ra=[a for a in r2 if a.element!='H']
                        ds.append(min(math.dist(a.coord,b.coord) for a in ra for b in la))
            return min(ds) if ds else None
        row={'entry':sid,'ligand_chain':c.id,'ligand_resseq':lig.id[1],'nearest_other_hetero':';'.join(f'{x[1]}:{x[2]}{x[3]}={x[0]:.3f}' for x in near[:5]),'min_to_uniprot_active_site_A':annotated_distance(active),'min_to_uniprot_FBP_site_A':annotated_distance(fbp)}
        rows.append(row); print(row)
with open(f'{out}/pdb_pocket_distances.tsv','w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0].keys()),delimiter='\t'); w.writeheader(); w.writerows(rows)
