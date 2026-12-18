#!/usr/bin/env python3
"""Recalculate how structurally defined pocket mutations compare with ClinVar disease
annotations, plus structural mapping and ligand conformations, with explicit controls."""
import json, pathlib, re, gzip, tempfile, os, warnings
import numpy as np, pandas as pd
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB import MMCIFParser
from Bio import Align
from scipy.stats import fisher_exact
warnings.simplefilter('ignore')
DATA=pathlib.Path('/app/data'); OUT=pathlib.Path('/app/analysis')

def cif(p):
    with gzip.open(DATA/'pdb'/f'{p}.cif.gz','rt') as f:return MMCIF2Dict(f)
with open(DATA/'NM_000298.6.gb') as f: ref=next(l for l in f if l.startswith('ORIGIN'))
# use SeqIO
from Bio import SeqIO
rec=SeqIO.read(DATA/'NM_000298.6.gb','genbank'); cds=next(f for f in rec.features if f.type=='CDS')
refseq_prot=str(cds.extract(rec.seq).translate()).rstrip('*')
rseq=json.load(open(DATA/'uniprot_P30613.json'))['sequence']['value']
lseq=''.join(open(DATA/'uniprot_P30613-2.fasta').read().splitlines()[1:])
print('RefSeq protein length',len(refseq_prot),'matches R isoform',refseq_prot==rseq,'R length',len(rseq),'L length',len(lseq))

# Build exact L -> R mapping from global alignment (the two UniProt isoforms)
al=Align.PairwiseAligner(); al.mode='global'; al.match_score=2; al.mismatch_score=-1; al.open_gap_score=-5; al.extend_gap_score=-0.5
align=al.align(rseq,lseq)[0]; l2r={}
for (rs,re), (ls,le) in zip(align.aligned[0],align.aligned[1]):
    for off in range(int(re-rs)): l2r[int(ls)+off+1]=int(rs)+off+1
print('isoform identity alignment:',sum(1 for k,v in l2r.items() if lseq[k-1]==rseq[v-1]),'of',len(l2r),'mapped residues')

# Recompute sites on mmCIF label_seq numbering: 8XFD is L, others R. Definition <=5.0 A from any WV2 copy.
def site(p):
    d=cif(p)
    keys=['_atom_site.group_PDB','_atom_site.label_entity_id','_atom_site.label_seq_id','_atom_site.label_asym_id','_atom_site.label_comp_id','_atom_site.label_atom_id','_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z','_atom_site.label_alt_id']
    prot=[]; ligs={}
    for v in zip(*[d.get(k,['?']*len(d['_atom_site.group_PDB'])) for k in keys]):
        g,e,s,ch,c,an,x,y,z,alt=v
        if alt not in ('?','A','.'): continue
        xyz=np.array([float(x),float(y),float(z)])
        if g=='ATOM' and e=='1': prot.append((int(s),ch,an,xyz))
        elif g=='HETATM' and c=='WV2': ligs.setdefault(ch,[]).append((an,xyz))
    # cluster each label chain's ligand atoms at 2.5A to separate two copies in one chain
    copies=[]
    for ch,ls in ligs.items():
        rem=list(ls)
        while rem:
            seed=rem.pop(0); comp=[seed]; changed=True
            while changed:
                changed=False
                for x in rem[:]:
                    if any(np.linalg.norm(x[1]-y[1])<2.5 for y in comp): comp.append(x); rem.remove(x); changed=True
            copies.append((ch,comp))
    hit=set(); atomhits=[]
    for li,(ch,comp) in enumerate(copies):
        for s,pc,an,xyz in prot:
            dist=min(np.linalg.norm(xyz-la[1]) for la in comp)
            if dist<=5.0: hit.add(s); atomhits.append((li,s,pc,an,dist))
    return sorted(hit), copies, atomhits
sites={p:site(p)[0] for p in ['8XFD','9WDO','9WDQ','9WDR','9WDT']}
for p,v in sites.items(): print('site',p,len(v),v)
print('8XFD L site maps to R:',[l2r[x] for x in sites['8XFD']])
print('R site 9WDO:',sites['9WDO'])
print('overlap mapped:',sorted(set(l2r[x] for x in sites['8XFD'])&set(sites['9WDO'])))

# ClinVar parsed by primary title (canonical NM_000298.6 p.) and classification
import re as _re
cl=json.load(open(DATA/'clinvar_pklr_esummary.json'))
cv=[]
for uid,v in cl.items():
    if uid=='uids':continue
    m=_re.search(r'\(p\.([A-Za-z]+)(\d+)',v.get('title',''))
    if m:
        cv.append({'uid':uid,'position':int(m.group(2)), 'title':v['title'],
                   'classification':v['germline_classification']['description'],
                   'traits':'|'.join(x.get('trait_name','') for x in v['germline_classification'].get('trait_set',[]))})
cv=pd.DataFrame(cv)
cv['plp']=cv.classification.isin(['Pathogenic','Likely pathogenic','Pathogenic/Likely pathogenic'])
Rsite=set(sites['9WDO']); Lsite=set(sites['8XFD'])
# R and L ClinVar numbering is R (NM_000298.6), so only compare R-site directly. Compare 8XFD by mapping L-site to R.
rsite_all=set(sites['9WDO'])|set(sites['9WDQ'])|set(sites['9WDR'])|set(sites['9WDT'])
# Use 9WDO primary full tetramer dual-bound site for main comparison; controls are two alternative definitions
for name,S in [('9WDO <=5A site',Rsite)]:
    a=int(cv.loc[cv.position.isin(S),'plp'].sum()); n1=int(cv.position.isin(S).sum())
    b=int(cv.loc[~cv.position.isin(S),'plp'].sum()); n2=int((~cv.position.isin(S)).sum())
    odds,p=fisher_exact([[a,n1-a],[b,n2-b]])
    print(f'{name}: n={n1}, P/LP={a}/{n1} ({a/n1:.3f}); outside={b}/{n2} ({b/n2:.3f}); OR={odds:.2f}, Fisher p={p:.3f}')
# Sensitivity to 4A cutoff using actual atom coords: rerun quickly from atomhits
for cutoff in [4.0,5.0,6.0]:
    d=cif('9WDO'); keys=['_atom_site.group_PDB','_atom_site.label_entity_id','_atom_site.label_seq_id','_atom_site.label_asym_id','_atom_site.label_comp_id','_atom_site.label_atom_id','_atom_site.Cartn_x','_atom_site.Cartn_y','_atom_site.Cartn_z','_atom_site.label_alt_id']
    prot=[]; ligs={}
    for v in zip(*[d.get(k,['?']*len(d['_atom_site.group_PDB'])) for k in keys]):
        g,e,s,ch,c,an,x,y,z,alt=v
        if alt not in ('?','A','.'):continue
        xyz=np.array([float(x),float(y),float(z)])
        if g=='ATOM' and e=='1':prot.append((int(s),ch,an,xyz))
        elif g=='HETATM' and c=='WV2':ligs.setdefault(ch,[]).append((an,xyz))
    S=set()
    for ch,ls in ligs.items():
        for s,pc,an,xyz in prot:
            if min(np.linalg.norm(xyz-a[1]) for a in ls)<=cutoff:S.add(s)
    a=int(cv.loc[cv.position.isin(S),'plp'].sum());n1=int(cv.position.isin(S).sum());b=int(cv.loc[~cv.position.isin(S),'plp'].sum());n2=int((~cv.position.isin(S)).sum()); odds,p=fisher_exact([[a,n1-a],[b,n2-b]])
    print('cutoff',cutoff,'n',n1,'P/LP',a,'OR',round(odds,2),'p',round(p,3))
# List known disease positions and whether they contact mitapivat in 9WDO (site atoms)
print('\nKey ClinVar alleles at structurally near/in/near B-site residues:')
for pos in [354,397,433,440,479,490,510]:
    print('\nposition',pos,'in 9WDO <=5A site:',pos in Rsite)
    print(cv[cv.position==pos][['uid','title','classification','traits']].to_string(index=False))
