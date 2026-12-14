import json

from Bio import SeqIO
from Bio.Align import PairwiseAligner

def seq(acc):
    r=next(SeqIO.parse(f'/app/data/raw/uniprot/{acc}.fasta','fasta'))
    return str(r.seq)
s2, s1 = seq('P07550'), seq('P08588')
al=PairwiseAligner(); al.mode='global'; al.match_score=1; al.mismatch_score=-1; al.open_gap_score=-10; al.extend_gap_score=-0.5; al=al.align(s1,s2)[0]
a,b=al.aligned
# build gapped strings
g1=al[0]; g2=al[1]
matches=sum(1 for x,y in zip(g1,g2) if x==y and x!='-')
ngap=sum(1 for x,y in zip(g1,g2) if x=='-' or y=='-')
ident=matches/(len(g1)-ngap)
print(f'global alignment length(gapped)={len(g1)}, identical={matches}, gap-aligned cols={ngap}, identity(ungapped)={ident:.4f}')

# map ADRB2 position -> ADRB1 position through alignment
i=j=0; map21={}
for x,y in zip(g1,g2):
    if x!='-' and y!='-': map21[j]=i
    if x!='-': i+=1
    if y!='-': j+=1

d2=json.load(open('/app/data/raw/uniprot/P07550.json'))
print('\nADRB2 UniProt binding-site features (ligands):')
for f in d2['features']:
    if f['type']=='Binding site':
        pos=f['location']['start']['value']
        lig=f.get('ligand',{}).get('name','?')
        print(f"  ADRB2 {pos} {s2[pos-1]}  ligand={lig}  -> aligned ADRB1 pos {map21.get(pos)} residue {s1[map21[pos]-1] if pos in map21 else '-'}")

# orthosteric pocket residues from structural numbering (Ballesteros positions) checked against sequence
pocket_b2={'Asp3.32':113,'Val3.33':114,'res117(3.36)':117,'Asn5.39?':196,'Ser5.42':203,'Ser5.43':204,
           'Ser5.46':207,'Trp6.48':286,'Phe6.51':289,'Phe6.52':290,'Asn6.55':293,
           'Tyr7.35':308,'Asn7.39':312,'Tyr7.43':316}
print('\nOrthosteric-pocket residue mapping (ADRB2 seq pos -> aligned ADRB1):')
same=diff=0
for k,p in pocket_b2.items():
    q=map21.get(p)
    r2=s2[p-1]; r1=s1[q-1] if q else '-'
    tag='IDENTICAL' if r1==r2 else 'DIFFERENT'
    if r1==r2: same+=1
    else: diff+=1
    print(f'  {k:10s} B2 {p:3d} {r2} | B1 {q if q else "-":>3} {r1}  {tag}')
print(f'pocket residues identical {same}/{same+diff}')

# transmembrane topology counts
for acc,name in [('P07550','ADRB2'),('P08588','ADRB1')]:
    d=json.load(open(f'/app/data/raw/uniprot/{acc}.json'))
    tm=[f for f in d['features'] if f['type']=='Transmembrane']
    print(name, 'transmembrane segments annotated:', len(tm))
# variants at pocket positions (ADRB2)
print('\nADRB2 natural-variant features:')
for f in d2['features']:
    if f['type']=='Natural variant':
        loc=f['location']; p=loc['start']['value']
        print(' ', p, f.get('description','')[:80], '| in pocket:', p in pocket_b2.values())
