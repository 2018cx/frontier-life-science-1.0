import gzip, json, warnings, sys, urllib.request
warnings.filterwarnings("ignore")
sys.path.insert(0,'/app/analysis/struct')
import numpy as np, pandas as pd
from Bio.PDB import PDBParser, Selection
from Bio.PDB.SASA import ShrakeRupley
from Bio import SeqIO, pairwise2
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from imgt import imgt_number, region

PDB='/app/data/raw/6UMG.pdb.gz'
p=PDBParser(QUIET=True); s=p.get_structure('x', gzip.open(PDB,'rt')); model=s[0]
three2one={'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S','THR':'T',
'TRP':'W','TYR':'Y','VAL':'V'}
def chain_seq(ch):
    return ''.join(three2one[r.get_resname()] for r in ch if r.id[0]==' ' and r.get_resname() in three2one)
def reslist(ch):
    return [r for r in ch if r.id[0]==' ' and r.get_resname() in three2one]

import time
def uniprot(acc):
    import os
    cache=f'/app/data/raw/{acc}.fasta'
    if os.path.exists(cache): return ''.join(open(cache).read().split('\n')[1:])
    url=f'https://rest.uniprot.org/uniprotkb/{acc}.fasta'
    last=None
    for i in range(6):
        try:
            txt=urllib.request.urlopen(url, timeout=40).read().decode(); break
        except Exception as e:
            last=e; time.sleep(3)
    else: raise last
    open(cache,'w').write(txt)
    return ''.join(txt.split('\n')[1:])
unp={'C':uniprot('Q16602'),'R':uniprot('O60894')}
def map_to_unp(letter):
    from Bio.Align import PairwiseAligner
    seq=chain_seq(model[letter]); ref=unp[letter]
    resnums=[r.id[1] for r in reslist(model[letter])]
    al=PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1
    al.open_gap_score=-2; al.extend_gap_score=-0.5
    alignment=al.align(seq, ref)[0]
    a,b=alignment[0],alignment[1]
    mapping={}; ai=0; bi=0
    for x,y in zip(a,b):
        if x!='-': ai+=1
        if y!='-': bi+=1
        if x!='-' and y!='-': mapping[resnums[ai-1]]=bi
    return seq, mapping
maps={}
for L in 'CR':
    seq,mapping=map_to_unp(L); maps[L]=mapping
    print(f'chain {L}: {len(seq)} residues, {len(mapping)} mapped to UniProt')

hseq=chain_seq(model['H']); lseq=chain_seq(model['L'])
hmap,hhmm,hsc,hend=imgt_number(hseq); lmap,lhmm,lsc,lend=imgt_number(lseq)
print(f'IMGT numbering: H via {hhmm} (score {hsc:.0f}), {len(hmap)} V-domain residues; L via {lhmm} (score {lsc:.0f}), {len(lmap)} V residues')

def analyze(case, fab, rec):
    H,L=fab; C,R=rec
    fab_atoms=[a for a in Selection.unfold_entities(model[H],'A')+Selection.unfold_entities(model[L],'A') if a.element!='H']
    rec_atoms=[a for a in Selection.unfold_entities(model[C],'A')+Selection.unfold_entities(model[R],'A') if a.element!='H']
    pairs={}
    for a in fab_atoms:
        for b in rec_atoms:
            d=a-b
            if d<=4.5:
                key=(a.get_parent().get_id()[1], a.get_parent().get_parent().id,
                     b.get_parent().get_id()[1], b.get_parent().get_parent().id)
                pairs.setdefault(key,[]).append(round(d,2))
    chain_pair={}
    for (ra,rc,ba,bc),v in pairs.items():
        chain_pair[(rc,bc)]=chain_pair.get((rc,bc),0)+len(v)
    print(f'\n=== {case}: heavy-atom (<=4.5A) contacts by chain pair ===')
    for k in sorted(chain_pair): print(k, chain_pair[k])
    epitope={}; paratope={}
    for (ra,rc,ba,bc),v in pairs.items():
        epitope.setdefault((bc,ba),set()).update(v)
        paratope.setdefault((rc,ra),set()).update(v)
    sr=ShrakeRupley(); allch=[model[x] for x in (H,L,C,R)]
    sr.compute(model, level='R')
    sasa_complex={(ch.id,r.id[1]):r.sasa for ch in allch for r in reslist(ch)}
    for ch in allch: sr.compute(ch, level='R')
    sasa_sep={(ch.id,r.id[1]):r.sasa for ch in allch for r in reslist(ch)}
    bsa_res={k:(sasa_sep[k]-sasa_complex[k])/2 for k in sasa_complex}
    total_bsa=sum(v for v in bsa_res.values() if v>0)
    print(f'total BSA (A^2): {total_bsa:.1f}')
    bsa_by_chain={}
    for (ch,rn),v in bsa_res.items():
        if v>0 and ch in (C,R): bsa_by_chain[ch]=bsa_by_chain.get(ch,0)+v
    print('receptor BSA by chain:', {k:round(v,1) for k,v in bsa_by_chain.items()})
    rows=[]
    for (bc,ba),ds in sorted(epitope.items()):
        rows.append(dict(case=case,side='epitope',chain=bc,pdb_res=ba,unp_res=maps[bc.upper()].get(ba),
                         n_contacts=len(ds),min_dist=min(ds),bsa=round(bsa_res.get((bc,ba),0),2)))
    for (rc,ra),ds in sorted(paratope.items()):
        ip = hmap.get(ra) if rc==H else lmap.get(ra)
        rows.append(dict(case=case,side='paratope',chain=rc,pdb_res=ra,unp_res=ip,region=region(ip),
                         n_contacts=len(ds),min_dist=min(ds),bsa=round(bsa_res.get((rc,ra),0),2)))
    df=pd.DataFrame(rows); df.to_csv(f'/app/analysis/struct/{case}_contacts.csv', index=False)
    ep=df[df.side=='epitope']; pa=df[df.side=='paratope']
    print('epitope residues:', len(ep), '| CALCRL:', int((ep.chain==C).sum()), '| RAMP1:', int((ep.chain==R).sum()))
    print('paratope residues:', len(pa), '| heavy:', int((pa.chain==H).sum()), '| light:', int((pa.chain==L).sum()))
    print('paratope region split:', pa.region.value_counts().to_dict())
    return df, chain_pair, total_bsa, bsa_by_chain

df1,cp1,bsa1,bp1=analyze('copy_HLCR',('H','L'),('C','R'))
df2,cp2,bsa2,bp2=analyze('copy_hlcr',('h','l'),('c','r'))
e1=set(df1[df1.side=='epitope'].apply(lambda r:(r.chain,r.unp_res),axis=1))
e2=set(df2[df2.side=='epitope'].apply(lambda r:(r.chain.upper(),r.unp_res),axis=1))
print('\nEpitope overlap across two AU complexes (UNP pos):', len(e1&e2), 'of', len(e1),'/',len(e2),
      '| Jaccard', round(len(e1&e2)/len(e1|e2),3))
json.dump({'bsa_copy1':bsa1,'bsa_copy2':bsa2,
           'chain_pairs_1':{f'{k[0]}-{k[1]}':v for k,v in cp1.items()},
           'chain_pairs_2':{f'{k[0]}-{k[1]}':v for k,v in cp2.items()}},
          open('/app/analysis/struct/summary.json','w'), indent=1)
SeqIO.write([SeqRecord(Seq(hseq),id='6UMG_H_erenumab',description='erenumab Fab heavy chain'),
             SeqRecord(Seq(lseq),id='6UMG_L_erenumab',description='erenumab Fab light chain')],
            '/app/analysis/struct/erenumab_6umg.fasta','fasta')
print('\nHeavy len', len(hseq), '| Light len', len(lseq))
