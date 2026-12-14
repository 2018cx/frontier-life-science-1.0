import pandas as pd, numpy as np
from scipy.stats import fisher_exact, hypergeom
from statsmodels.stats.multitest import multipletests

def load_lib(path):
    lib={}
    for line in open(path):
        parts=line.rstrip('\n').split('\t')
        term=parts[0]; genes=set(g for g in parts[2:] if g)
        lib[term]=genes
    return lib
chem=load_lib('/app/data/raw/lincs/chem_consensus.txt')
ko=load_lib('/app/data/raw/lincs/ko_consensus.txt')
crz_up, crz_dn = chem['Crizotinib Up'], chem['Crizotinib Down']
gls_up, gls_dn = ko['GLS Up'], ko['GLS Down']
print('set sizes: criz up/dn:', len(crz_up), len(crz_dn), ' GLS-KO up/dn:', len(gls_up), len(gls_dn))

universe = set().union(*chem.values()).union(*ko.values())
print('universe:', len(universe))

def fisher(a,b,label):
    a=a & universe; b=b & universe
    inter=a & b
    table=[[len(inter), len(a-b)],[len(b-a), len(universe)-len(a|b)]]
    orr,p=fisher_exact(table, alternative='greater')
    print(f'{label:38s} overlap={len(inter):3d}  OR={orr:6.2f}  Fisher p={p:.3e}  J={len(inter)/len(a|b):.4f}')
    return inter, orr, p

print('\n=== mimicry (same direction: crizotinib acts like GLS KO) ===')
i1,_,_=fisher(crz_dn, gls_dn, 'Criz DOWN ∩ GLS-KO DOWN')
i2,_,_=fisher(crz_up, gls_up, 'Criz UP ∩ GLS-KO UP')
print('shared down:', sorted(i1)); print('shared up:', sorted(i2))
print('\n=== inverse (opposite direction) ===')
fisher(crz_up, gls_dn, 'Criz UP ∩ GLS-KO DOWN')
fisher(crz_dn, gls_up, 'Criz DOWN ∩ GLS-KO UP')

# background: score every KO gene for directional concordance with crizotinib
ko_genes=sorted({t.replace(' Up','').replace(' Down','') for t in ko})
rows=[]
for gname in ko_genes:
    u=ko.get(gname+' Up',set()); d=ko.get(gname+' Down',set())
    if not u or not d: continue
    # signed concordance: log2 OR same-direction combined
    def lor(a,b):
        inter=len(a&b); na=len(a&universe); nb=len(b&universe)
        exp=na*nb/len(universe)
        return (inter+0.5)/(exp+0.5)
    same = lor(crz_dn,d)*lor(crz_up,u)
    opp  = lor(crz_up,d)*lor(crz_dn,u)
    rows.append(dict(ko_gene=gname, same_dir_score=same, opp_dir_score=opp,
                     down_overlap=len(crz_dn&d), up_overlap=len(crz_up&u)))
bg=pd.DataFrame(rows)
bg['rank_same']=bg['same_dir_score'].rank(ascending=False)
bg.to_csv('/app/analysis/link2/results/ko_background_concordance.csv', index=False)
glsrow=bg[bg['ko_gene']=='GLS'].iloc[0]
print(f"\nGLS rank among {len(bg)} KO genes by same-direction concordance: {int(glsrow['rank_same'])}/{len(bg)} (percentile {100*(1-glsrow['rank_same']/len(bg)):.1f})")
print(bg.sort_values('same_dir_score',ascending=False).head(15).to_string(index=False))
