import csv,gzip,xml.etree.ElementTree as X, numpy as np
from pathlib import Path
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from scipy.spatial.distance import cdist
P=Path('analysis/raw'); T=Path('analysis/tables'); sets=[]
for f in sorted(T.glob('interface*')):
 d=list(csv.DictReader(f.open(),delimiter='\t')); z={x['KLKB1 atom'].split(':')[0] for x in d}; sets.append(z);
 print(f.name,len(z),'mutant contacts',z&{'E396','E453','E494','S503'});
 print('S1 and D483 charged contacts',[(x['KLKB1 atom'],x['Fab atom'],x['distance_A']) for x in d if x['KLKB1 atom'] in {'D572:OD2','D483:OD2'} and x['Fab atom'] in {'R106:NH1','R105:NH1'}]);
 p=f.stem.split('_')[1]; c=f.stem.split('_')[2]; hc={'A':'H','B':'M'}[c]; mm=MMCIF2Dict(str(P/(p+'.cif'))); print('heavy-chain H1 segment missing label positions',sorted(set(range(26,33))-{int(n) for g,a,n in zip(mm['_atom_site.group_PDB'],mm['_atom_site.auth_asym_id'],mm['_atom_site.label_seq_id']) if g=='ATOM' and a==hc}));
 print('Fab S1/Ser atom geometry',[(ch,n,at,v) for ch,n,at,v in zip(mm['_atom_site.auth_asym_id'],mm['_atom_site.label_seq_id'],mm['_atom_site.label_atom_id'],mm['_atom_site.occupancy']) if (ch,n,at) in {(hc,'106','CZ'),(c,'188','OG')}]);
print('common epitope',len(set.intersection(*sets)), sorted(set.intersection(*sets),key=lambda s:int(s[1:])));
v=X.parse(gzip.open(P/'4OGX_validation.xml.gz')).getroot(); print('depositor R/Rfree',*(v.find('Entry').get(k) for k in ('PDB-R','PDB-Rfree')));
for r in v.findall('ModelledSubgroup'):
 if (r.get('chain'),r.get('resnum')) in {('A','572'),('A','578'),('A','483'),('H','106'),('H','105'),('H','29')}:print('wwPDB residue validation',*(r.get(k) for k in ('chain','resnum','resname','rscc','rsrz','avgoccu')))
