from Bio.PDB import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.Data.IUPACData import protein_letters_3to1
from Bio.Align import PairwiseAligner
from pathlib import Path

def read_fasta(path):
    return ''.join(x.strip() for x in open(path) if not x.startswith('>'))
def contacts(pdb, protein_chain, ligand_resname, cutoff=4.0):
    s=MMCIFParser(QUIET=True).get_structure(pdb,f'/app/analysis/data/{pdb}_cif.cif')
    lig=[r for r in s[0][protein_chain] if r.resname==ligand_resname][0]
    la=[a for a in lig if a.element!='H']
    out=[]
    for chain in s[0]:
        for r in chain:
            if r.id[0]!=' ': continue
            dists=[(a-b, a.name,b.name) for a in la for b in r if b.element!='H']
            if dists:
                md, an,bn=min(dists,key=lambda x:x[0])
                if md<=cutoff:
                    out.append((r.id[1],r.resname,md,an,bn))
    return sorted(out)

def align_map(ref,mob):
    a=PairwiseAligner();a.mode='global';a.match_score=2;a.mismatch_score=-1;a.open_gap_score=-10;a.extend_gap_score=-0.5
    al=a.align(ref,mob)[0]
    mp={}
    blocks=al.aligned
    for (r0,r1),(m0,m1) in zip(blocks[0],blocks[1]):
        for k in range(r1-r0): mp[m0+k+1]=r0+k+1
    ident=sum(ref[x-1]==mob[y-1] for y,x in mp.items())
    return mp,ident,len(mp)

human=read_fasta('/app/analysis/data/uniprot_Q99814.fasta')
mouse=read_fasta('/app/analysis/data/uniprot_P97481.fasta')
mp,ident,n=align_map(human,mouse)
print(f'Human Q99814 length={len(human)}; mouse P97481 length={len(mouse)}; aligned={n}; identity={ident}/{n} ({100*ident/n:.1f}%)')
for pdb,protchain,lig in [('7W80','B','72Q'),('5UFP','A','86D')]:
    cs=contacts(pdb,protchain,lig,4.0)
    print(f'\n{pdb}: protein chain {protchain}; ligand {lig}; heavy-atom contacts <=4.0 A: {len(cs)}')
    print('mouse_pos\tmAA\thuman_pos\thAA\tidentical\tPDB_dist_A\tligand_atom\tprotein_atom')
    for pos,aa,dist,la,pa in cs:
        hp=mp.get(pos); haa=human[hp-1] if hp else '-'
        one=protein_letters_3to1[aa.capitalize()]
        print(f'{pos}\t{one}\t{hp or "-"}\t{haa}\t{str(one==haa).lower()}\t{dist:.2f}\t{la}\t{pa}')
    if pdb=='7W80':
        mapped=[(pos,aa,mp.get(pos),human[mp[pos]-1] if mp.get(pos) else '-') for pos,aa,*_ in cs]
        same=sum(protein_letters_3to1[aa.capitalize()]==haa for _,aa,_,haa in mapped)
        print(f'Contact-residue homolog identity: {same}/{len(mapped)}')
c7={mp.get(x[0]) for x in contacts('7W80','B','72Q',4.0)}
c5={x[0] for x in contacts('5UFP','A','86D',4.0)}
print(f'\nHuman-coordinate contact-set overlap between belzutifan-bound mouse 7W80 and PT2399-bound human 5UFP: {len(c7&c5)}/{len(c7)} 7W80 contacts; shared positions={[int(x) for x in sorted(c7&c5)]}')
print('7W80-only human-coordinate contact:',[int(x) for x in sorted(c7-c5)],'5UFP-only contact:',[int(x) for x in sorted(c5-c7)])
