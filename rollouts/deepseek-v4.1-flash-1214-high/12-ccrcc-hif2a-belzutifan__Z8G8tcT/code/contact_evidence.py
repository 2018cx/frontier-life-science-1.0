from Bio.PDB import MMCIFParser
from Bio.Data.PDBData import protein_letters_3to1
from Bio import Align

def contacts(cif,lig):
    s=MMCIFParser(QUIET=True).get_structure('s',cif)[0]
    ligatoms=[]
    for c in s:
        for r in c:
            if r.get_resname()==lig:
                ligatoms.extend(a for a in r if a.element!='H')
    out={}
    for c in s:
        for r in c:
            if r.id[0]!=' ': continue
            aa=protein_letters_3to1.get(r.get_resname(),'X')
            ds=[a-b for a in r if a.element!='H' for b in ligatoms]
            if ds and min(ds)<=4.0: out[(c.id,r.id[1],aa)]=min(ds)
    return out

def chain_seq(cif,cid):
    s=MMCIFParser(QUIET=True).get_structure('s',cif)[0][cid]
    rs=[r for r in s if r.id[0]==' ']
    return ''.join(protein_letters_3to1.get(r.get_resname(),'X') for r in rs),[r.id[1] for r in rs]

def map_to_human(cif,cid,human):
    seq,ids=chain_seq(cif,cid)
    al=Align.PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-10; al.extend_gap_score=-0.5
    a=al.align(seq,human)[0]
    mp={}
    for (s0,s1),(h0,h1) in zip(a.aligned[0],a.aligned[1]):
        for k in range(s1-s0): mp[ids[s0+k]]=h0+k+1
    return mp

human=''.join(l.strip() for l in open('/app/analysis/data/Q99814.fasta') if not l.startswith('>'))
for pid,lig,cid in [('7W80','72Q','B'),('5TBM','79A','A'),('5UFP','86D','A')]:
    ct=contacts(f'/app/analysis/data/{pid}.cif',lig)
    mp=map_to_human(f'/app/analysis/data/{pid}.cif',cid,human)
    print(f'{pid}: ligand={lig}, EPAS1 chain={cid}, contact residues <=4A={len(ct)}, nearest={min(ct.values()):.3f} A')
    print('  contacts:', ' '.join(f'{c}{pos}{aa}' for c,pos,aa in sorted(ct)))
    print('  canonical_identity:',sum(aa==human[mp[pos]-1] for c,pos,aa in ct),'/',len(ct))
    print('  mapped:', ' '.join(f'{pos}->{mp[pos]}{human[mp[pos]-1]}' for c,pos,aa in sorted(ct)))
# Exact correspondence between mouse belzutifan pocket and human PT2385 pocket
m=contacts('/app/analysis/data/7W80.cif','72Q'); h=contacts('/app/analysis/data/5TBM.cif','79A')
mi={(pos,aa) for c,pos,aa in m}; hi={(pos,aa) for c,pos,aa in h}
print('7W80/human-structure author-number residue-set intersection:',len(mi&hi),'of',len(mi),'belzutifan contacts;',len(mi&hi),'of',len(hi),'human PT2385 contacts')
