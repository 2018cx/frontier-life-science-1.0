import numpy as np
from Bio.PDB import PDBParser, MMCIFParser
from Bio.PDB.Polypeptide import protein_letters_3to1
from Bio.Align import PairwiseAligner
S='/app/data/struct/'
pp=PDBParser(QUIET=True); mp=MMCIFParser(QUIET=True)
def chain_seq(ch):
    rs=[r for r in ch.get_residues() if r.get_id()[0]==' ']
    seq=''.join(protein_letters_3to1.get(r.get_resname(),'X') for r in rs)
    return rs,seq
s6=pp.get_structure('6F7B', __import__('gzip').open(S+'6F7B.pdb.gz','rt'))
ch6=list(s6[0].get_chains())[0]; res6,seq6=chain_seq(ch6)
cvq=[a for a in s6[0].get_atoms() if a.get_parent().get_resname()=='CVQ']
def contact_idxs(atoms, res):
    out=set()
    for i,r in enumerate(res):
        for pa in r.get_atoms():
            if any(np.linalg.norm(pa.get_coord()-la.get_coord())<=4.0 for la in atoms):
                out.add(i); break
    return out
ci6=contact_idxs(cvq,res6)
aligner=PairwiseAligner(); aligner.mode='global'; aligner.open_gap_score=-10; aligner.extend_gap_score=-1
for pdb,lig in [('9RJ4','A1JG7'),('9RJ2','A1JG6')]:
    st=mp.get_structure(pdb, f'{S}{pdb}.cif'); ch=list(st[0].get_chains())[0]
    res,seq=chain_seq(ch)
    lat=[a for a in st[0].get_atoms() if a.get_parent().get_resname()==lig and a.element!='H']
    ci=contact_idxs(lat,res)
    al=aligner.align(seq6,seq)[0]
    # build index map new->6F7B from aligned blocks
    a6, an = al.aligned
    mapnew2six={}
    for (s6b,e6b),(snb,enb) in zip(a6,an):
        for k in range(e6b-s6b): mapnew2six[snb+k]=s6b+k
    mapped={mapnew2six[i] for i in ci if i in mapnew2six}
    auth6=sorted({res6[i].get_id()[1] for i in mapped})
    auth6_pocket=sorted({res6[i].get_id()[1] for i in ci6})
    overlap=set(auth6)&set(auth6_pocket)
    rng=np.random.default_rng(7); dom=list(range(len(res6)))
    null=[len(ci6 & set(rng.choice(dom,size=len(mapped),replace=False))) for _ in range(1000)]
    z=(len(overlap)-np.mean(null))/np.std(null)
    print(f'{pdb} {lig}: contact={len(ci)} mapped={len(mapped)} overlap={len(overlap)}/{len(auth6_pocket)} z={z:.1f} emp_p={(np.array(null)>=len(overlap)).mean():.3f}')
    print('  shared auth residues:', sorted(overlap))
