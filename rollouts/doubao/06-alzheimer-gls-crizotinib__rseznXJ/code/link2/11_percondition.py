import pandas as pd, numpy as np
from scipy.stats import fisher_exact

def load(path):
    lib={}
    for line in open(path):
        p=line.rstrip('\n').split('\t'); lib[p[0]]=set(g for g in p[2:] if g)
    return lib
dn=load('/app/data/raw/lincs/chem_down.txt'); up=load('/app/data/raw/lincs/chem_up.txt')
ko=load('/app/data/raw/lincs/ko_consensus.txt')
gls_dn, gls_up = ko['GLS Down'], ko['GLS Up']
universe=set().union(*ko.values())
for L in (dn,up):
    universe |= set().union(*L.values())
def ov(a,b):
    inter=a&b; tab=[[len(inter),len(a-b)],[len(b-a),len(universe)-len(a|b)]]
    return fisher_exact(tab,alternative='greater')
terms=[t for t in dn if 'crizotinib' in t.lower()]
print('crizotinib conditions:', len(terms))
rows=[]
for t in terms:
    o1,p1=ov(dn[t],gls_dn)
    if t in up: o2,p2=ov(up[t],gls_up)
    else: o2,p2=np.nan,np.nan
    rows.append(dict(condition=t, OR_down=o1, p_down=p1, OR_up=o2, p_up=p2,
                     n_down=len(dn[t]&gls_dn), n_up=len(up[t]&gls_up)))
r=pd.DataFrame(rows)
r['sig_either']=(r.p_down<0.05)|(r.p_up<0.05); r['sig_both']=(r.p_down<0.05)&(r.p_up<0.05)
print(r[['condition','OR_down','p_down','n_down','OR_up','p_up','n_up']].to_string(index=False,float_format=lambda x:f'{x:.3g}'))
print(f"\nconditions with p<0.05 same-direction overlap: either={r.sig_either.sum()}/{len(r)} both={r.sig_both.sum()}/{len(r)}")
print('median OR down=%.2f up=%.2f'%(r.OR_down.median(), r.OR_up.median()))
r.to_csv('/app/analysis/link2/results/crizotinib_per_condition.csv',index=False)
# how many conditions contain any GLS-KO genes at all (coverage)
print('median down-set size', np.median([len(dn[t]) for t in terms]))
