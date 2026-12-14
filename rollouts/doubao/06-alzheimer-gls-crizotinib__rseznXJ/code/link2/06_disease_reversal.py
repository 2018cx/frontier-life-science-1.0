import pandas as pd, numpy as np, json
from scipy.stats import fisher_exact

def load_lib(path):
    lib={}
    for line in open(path):
        p=line.rstrip('\n').split('\t'); lib[p[0]]=set(g for g in p[2:] if g)
    return lib
chem=load_lib('/app/data/raw/lincs/chem_consensus.txt')
ko=load_lib('/app/data/raw/lincs/ko_consensus.txt')
sig=json.load(open('/app/analysis/link1/results/ad_braak_signature.json'))
ad_up, ad_dn = set(sig['up']), set(sig['down'])
universe=set().union(*chem.values()) | set().union(*ko.values())
ad_up &= universe; ad_dn &= universe
print('AD up/down in L1000 universe:', len(ad_up), len(ad_dn), 'universe', len(universe))

def ov(a,b):
    inter=a&b; tab=[[len(inter),len(a-b)],[len(b-a),len(universe)-len(a|b)]]
    orr,p=fisher_exact(tab,alternative='greater'); return len(inter),orr,p

crz_up,crz_dn=chem['Crizotinib Up'],chem['Crizotinib Down']
gls_up,gls_dn=ko['GLS Up'],ko['GLS Down']
print('\n=== crizotinib reversal of AD Braak signature ===')
for nm,a,b in [('Criz DOWN vs AD UP',crz_dn,ad_up),('Criz UP vs AD DOWN',crz_up,ad_dn),
               ('Criz UP vs AD UP (anti-reversal)',crz_up,ad_up),('Criz DOWN vs AD DOWN (anti-reversal)',crz_dn,ad_dn)]:
    i,orr,p=ov(a,b); print(f'{nm:34s} n={i:3d} OR={orr:5.2f} p={p:.3e}')
print('\n=== GLS-KO signature vs AD Braak signature ===')
for nm,a,b in [('GLS-KO DOWN vs AD UP',gls_dn,ad_up),('GLS-KO UP vs AD DOWN',gls_up,ad_dn),
               ('GLS-KO UP vs AD UP',gls_up,ad_up),('GLS-KO DOWN vs AD DOWN',gls_dn,ad_dn)]:
    i,orr,p=ov(a,b); print(f'{nm:34s} n={i:3d} OR={orr:5.2f} p={p:.3e}')

# background: reversal score for every chem consensus signature (down-set vs AD-up OR)
terms=[t for t in chem if t.endswith(' Down')]
rows=[]
for t in terms:
    i,orr,p=ov(chem[t],ad_up)
    rows.append((t.replace(' Down',''),i,orr,p))
bg=pd.DataFrame(rows,columns=['compound','overlap','OR','p']).sort_values('OR',ascending=False).reset_index(drop=True)
bg.to_csv('/app/analysis/link2/results/chem_ad_reversal_background.csv',index=False)
rank=int(bg.index[bg.compound=='Crizotinib'][0])+1
print(f'\nCrizotinib AD-reversal rank: {rank}/{len(bg)} (top {100*rank/len(bg):.1f}%), OR={bg[bg.compound=="Crizotinib"].OR.values[0]:.2f}')
print('Top 12 reversal compounds:'); print(bg.head(12).to_string(index=False))
