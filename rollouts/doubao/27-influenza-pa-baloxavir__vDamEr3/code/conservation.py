import json, math
from Bio import AlignIO
import numpy as np

A_AL = AlignIO.read('sequences/aligned_A.fasta','fasta')
B_AL = AlignIO.read('sequences/aligned_B.fasta','fasta')
AB   = AlignIO.read('sequences/aligned_AB.fasta','fasta')

def find_ref(al, key):
    for i,rec in enumerate(al):
        if key in rec.id: return i
    raise KeyError(key)

iA, iB = find_ref(AB,'UNIPROT_A'), find_ref(AB,'UNIPROT_B')
rA = str(AB[iA].seq); rB = str(AB[iB].seq)
# canonical position (1-based) -> combined alignment column
def pos2col(row):
    m={}; p=0
    for c,ch in enumerate(row):
        if ch!='-': p+=1; m[p]=c
    return m
colA, colB = pos2col(rA), pos2col(rB)
# species membership in combined alignment
def _isA(rec):
    # B records came from B fasta sets; mark via id lookup table built below
    return rec.id in A_ids
A_ids = {r.id for r in A_AL}
B_ids = {r.id for r in B_AL}
isA = np.array([r.id in A_ids for r in AB])
isB = np.array([r.id in B_ids for r in AB])

def col_stats(al, col, refchar=None):
    chars=np.array([rec.seq[col] for rec in al])
    ng=chars[chars!='-']
    vals,counts=np.unique(ng,return_counts=True)
    n=len(ng); freqs=dict(zip(vals.tolist(),(counts/n).tolist()))
    ent=-sum(p*math.log2(p) for p in freqs.values())
    ident=(ng==refchar).mean() if refchar else max(counts)/n
    return {'n':int(n),'gap_frac':round(1-n/len(chars),4),'ref_identity':round(float(ident),4),
            'entropy':round(ent,3),'freq':{k:round(v,4) for k,v in sorted(freqs.items(),key=lambda x:-x[1])}}

# structure-derived positions (A numbering)
CATALYTIC=[41,80,108,119,134]
POCKET5A=[20,21,24,26,34,37,38,41,80,106,108,119,120,121,130,134,137]
RESIST=[23,29,36,37,38,91,103,119]
NDOM=range(1,198)

out={'catalytic':{},'pocket_A':{},'pocket_B_equiv':{},'resistance_positions':{},'domain_identity':{},'entropy_compare':{}}
# within-species alignments: map canonical->column using their own included uniprot ref
def own_map(al,key):
    i=find_ref(al,key); row=str(al[i].seq); return i,pos2col(row)
iAw,mAw=own_map(A_AL,'UNIPROT_A'); iBw,mBw=own_map(B_AL,'UNIPROT_B')

for pos in CATALYTIC:
    out['catalytic'][pos]={'A':col_stats(A_AL,mAw[pos],str(A_AL[iAw].seq)[mAw[pos]]),
                           'B_equiv_pos':None,'B':None}
# B-equivalent canonical positions via combined alignment
B_equiv={}
for pos in sorted(set(POCKET5A+RESIST+CATALYTIC)):
    c=colA[pos]; bchar=rB[c]
    # B canonical position at this column
    bpos=sum(1 for ch in rB[:c+1] if ch!='-')
    B_equiv[pos]=(bpos,bchar)
for pos in CATALYTIC:
    bpos,bchar=B_equiv[pos]
    out['catalytic'][pos]['B_equiv_pos']=bpos
    out['catalytic'][pos]['B']=col_stats(B_AL,mBw[bpos],str(B_AL[iBw].seq)[mBw[bpos]])

for pos in POCKET5A:
    out['pocket_A'][pos]=col_stats(A_AL,mAw[pos],str(A_AL[iAw].seq)[mAw[pos]])
    bpos,bchar=B_equiv[pos]
    out['pocket_B_equiv'][f"A{pos}->B{bpos}"]=col_stats(B_AL,mBw[bpos],str(B_AL[iBw].seq)[mBw[bpos]])

for pos in RESIST:
    bpos,_=B_equiv[pos]
    out['resistance_positions'][f"A{pos}/B{bpos}"]={
        'A':col_stats(A_AL,mAw[pos],str(A_AL[iAw].seq)[mAw[pos]]),
        'B':col_stats(B_AL,mBw[bpos],str(B_AL[iBw].seq)[mBw[bpos]])}

# average pairwise identity per column set, within species (1 - mean mismatch over non-gap pairs)
def avg_pairwise_identity(al, mapping, positions):
    M=np.array([list(str(rec.seq)) for rec in al])
    ids=[]
    for pos in positions:
        col=M[:,mapping[pos]]; ok=col!='-'
        vals,counts=np.unique(col[ok],return_counts=True)
        n=counts.sum(); same=(counts*counts).sum()-n
        ids.append(same/(n*(n-1)))
    return round(float(np.mean(ids)),4)
out['domain_identity']['A_Nterm_1_197']=avg_pairwise_identity(A_AL,mAw,list(NDOM))
out['domain_identity']['A_full']=avg_pairwise_identity(A_AL,mAw,list(range(1,len([1 for ch in str(A_AL[iAw].seq) if ch!='-'])+1)))
out['domain_identity']['B_Nterm_1_197']=avg_pairwise_identity(B_AL,mBw,list(NDOM))
out['domain_identity']['B_full']=avg_pairwise_identity(B_AL,mBw,list(range(1,len([1 for ch in str(B_AL[iBw].seq) if ch!='-'])+1)))
# A vs B reference identity on combined alignment
def ungapped_identity(r1,r2,region_cols):
    pairs=[(a,b) for c in region_cols for a,b in [(r1[c],r2[c])] if a!='-' and b!='-']
    return round(sum(a==b for a,b in pairs)/len(pairs),4), len(pairs)
ncols=[colA[p] for p in NDOM]
out['domain_identity']['A_vs_B_Nterm']=ungapped_identity(rA,rB,ncols)
allcols=sorted(set(colA.values()))
out['domain_identity']['A_vs_B_full']=ungapped_identity(rA,rB,allcols)

# entropy / identity distributions: pocket (non-catalytic) vs other N-domain positions
def dist(al,mapping,refrow,positions):
    e=[];idn=[]
    for pos in positions:
        st=col_stats(al,mapping[pos],refrow[mapping[pos]])
        e.append(st['entropy']); idn.append(st['ref_identity'])
    return {'entropy_median':round(float(np.median(e)),3),'identity_median':round(float(np.median(idn)),4),
            'entropy_mean':round(float(np.mean(e)),3),'identity_mean':round(float(np.mean(idn)),4)}
otherA=[p for p in NDOM if p not in POCKET5A]
otherB=[p for p in NDOM if p not in {B_equiv[x][0] for x in POCKET5A}]
out['entropy_compare']['A_pocket']=dist(A_AL,mAw,str(A_AL[iAw].seq),POCKET5A)
out['entropy_compare']['A_other_Ndom']=dist(A_AL,mAw,str(A_AL[iAw].seq),otherA)
bpock=sorted({B_equiv[x][0] for x in POCKET5A})
out['entropy_compare']['B_pocket']=dist(B_AL,mBw,str(B_AL[iBw].seq),bpock)
out['entropy_compare']['B_other_Ndom']=dist(B_AL,mBw,str(B_AL[iBw].seq),otherB)

# catalytic pentad exact match across ALL combined sequences
pent=[]
for pos in CATALYTIC:
    c=colA[pos]
    col=np.array([rec.seq[c] for rec in AB]); col=col[col!='-']
    ref=rA[c]
    pent.append((pos,ref,int((col==ref).sum()),len(col)))
out['catalytic_pentad_all_1111']=[{'A_pos':p,'aa':a,'identical':n,'total':t,'pct':round(n/t,5)} for p,a,n,t in pent]
json.dump(out,open('results/conservation.json','w'),indent=1)

print('sample sizes: A',len(A_AL),'B',len(B_AL),'combined',len(AB))
print('\nCatalytic pentad across all 1111 (A/B pooled, A numbering):')
for x in out['catalytic_pentad_all_1111']: print(' ',x)
print('\nCatalytic per species (ref identity):')
for pos,d in out['catalytic'].items():
    print(' A',pos,d['A']['ref_identity'],'ent',d['A']['entropy'],'| B pos',d['B_equiv_pos'],d['B']['ref_identity'],'ent',d['B']['entropy'])
print('\nDomain identities:',json.dumps(out['domain_identity'],indent=0))
print('\nEntropy compare:',json.dumps(out['entropy_compare'],indent=0))
print('\nResistance positions:')
for k,d in out['resistance_positions'].items():
    print(' ',k,'A top:',list(d['A']['freq'].items())[:4],'| B top:',list(d['B']['freq'].items())[:4])
