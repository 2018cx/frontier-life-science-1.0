from Bio.PDB.MMCIFParser import MMCIFParser
import numpy as np
p=MMCIFParser(QUIET=True); s=p.get_structure('6NZP','data/struct/6NZP.cif'); m=s[0]
POLAR={'N':('N',),'O':('O',),'S':('S',)}
def dist(a,b): return np.linalg.norm(a.coord-b.coord)
for chain_id in ('A','B'):
    ch=m[chain_id]
    lig=[r for r in ch if r.resname=='LB7'][0]
    prot=[r for r in ch if r.id[0]==' ']
    # occupancy / bfactor of ligand
    occ=np.mean([a.occupancy for a in lig]); bf=np.mean([a.bfactor for a in lig])
    print(f'--- chain {chain_id}: LB7 occupancy={occ:.2f} mean B={bf:.1f}')
    contacts={}
    hbonds=[]
    for lat in lig:
        if lat.element=='H': continue
        for r in prot:
            for pat in r:
                if pat.element=='H': continue
                dd=dist(lat,pat)
                if dd<=4.0:
                    contacts.setdefault(r.id[1],[]).append((pat.name,lat.name,round(dd,2)))
                if dd<=3.5 and pat.element in ('N','O') and lat.element in ('N','O'):
                    hbonds.append((r.id[1],r.resname,pat.name,lat.name,round(dd,2)))
    print('contact residues (UniProt numbering):', sorted(contacts))
    for res in sorted(contacts):
        rs=ch[res].resname
        print(f'  {rs}{res}:', ', '.join(f'{p_a}-{l_a}={d}' for p_a,l_a,d in contacts[res]))
    print('polar contacts <=3.5A:', hbonds)
