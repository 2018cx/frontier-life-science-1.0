import json, warnings
warnings.filterwarnings('ignore')
from Bio import SeqIO
from Bio.PDB import MMCIFParser
three={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G','HIS':'H','ILE':'I',
'LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T','TRP':'W','TYR':'Y','VAL':'V'}
p=MMCIFParser(QUIET=True); s=p.get_structure('7DHI','/tmp/7DHI.cif'); model=next(s.get_models())
lch=ligres=None
for ch in model:
    for r in ch:
        if r.resname.strip()=='68H' and r.id[0]!=' ': lch,ligres=ch,r
latoms=[a for a in ligres if a.element!='H']
best=None
for ch in model:
    dmin=min((a-la for r in ch if r.id[0]==' ' for a in r if a.element!='H' for la in latoms), default=9e9)
    if best is None or dmin<best[1]: best=(ch,float(dmin))
rec=best[0]
up=str(next(SeqIO.parse('/app/data/raw/uniprot/P07550.fasta','fasta')).seq)
ids=[r.id[1] for r in rec if r.id[0]==' ']
same=sum(1 for k in ids if three.get(rec[k].resname,'X')==up[k-1])
print(f'receptor chain {rec.id}, auth range {ids[0]}-{ids[-1]}, direct-numbering identity to UniProt {same}/{len(ids)}')
contacts=[]
for r in rec:
    if r.id[0]!=' ': continue
    dmin=9e9; pair=None
    for a in r:
        if a.element=='H': continue
        for la in latoms:
            d=float(a-la)
            if d<dmin: dmin,pair=d,(a.name,la.name)
    if dmin<=4.5:
        contacts.append({'uniprot_pos':r.id[1],'residue':r.resname.capitalize(),'min_dist_A':round(dmin,2),'atom_pair':pair})
contacts.sort(key=lambda x:x['uniprot_pos'])
for c in contacts: print(c)
uniprot_bs={113,118,203,293,312,316}
got={c['uniprot_pos'] for c in contacts}
print('UniProt-annotated binding sites recovered:', sorted(uniprot_bs & got), 'of', sorted(uniprot_bs))
# polar contacts <=3.3 A
print('polar/close contacts <=3.3A:', [c for c in contacts if c['min_dist_A']<=3.3])
json.dump(contacts, open('/app/analysis/tables/7DHI_salbutamol_contacts.json','w'), indent=1)
