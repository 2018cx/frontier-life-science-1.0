#!/usr/bin/env python3
import json, numpy as np, pandas as pd
from Bio.PDB import PDBParser, Superimposer
from Bio.SeqUtils import seq1
ROOT='/app/analysis'; parser=PDBParser(QUIET=True)
CDR={'H':{'H1':range(26,34),'H2':range(51,59),'H3':range(97,112)},'L':{'L1':range(27,33),'L2':range(50,53),'L3':range(89,97)}}
VAR={'H':range(1,123),'L':range(1,107)}

def model(pdb): return parser.get_structure(pdb,f'{ROOT}/{pdb}.pdb')[0]
def res(ch,seq):
    for r in ch:
        if r.id[0]==' ' and r.id[1]==seq and r.id[2].strip()=='': return r
    return None
def ca(ch,seq):
    r=res(ch,seq); return r['CA'] if r is not None and 'CA' in r else None
def heavy(ch,seq):
    r=res(ch,seq)
    if r is None:return []
    return [a for a in r.get_atoms() if (a.element or a.get_name()[0]).upper()!='H']
def framework_positions(ct):
    cdr=set().union(*[set(v) for v in CDR[ct].values()])
    return [i for i in VAR[ct] if i not in cdr]

def compare(ref_pdb,ref_chains,mov_pdb,mov_chains,label):
    ref=model(ref_pdb);mov=model(mov_pdb)
    ref_at=[];mov_at=[]
    for ct in 'HL':
        for i in framework_positions(ct):
            a=ca(ref[ref_chains[ct]],i);b=ca(mov[mov_chains[ct]],i)
            if a is not None and b is not None:ref_at.append(a);mov_at.append(b)
    sup=Superimposer();sup.set_atoms(ref_at,mov_at);sup.apply(mov.get_parent())
    rows=[]
    regions={ct:{'framework':framework_positions(ct),**{k:list(v) for k,v in CDR[ct].items()},'variable':list(VAR[ct])} for ct in 'HL'}
    for ct in 'HL':
        for region,positions in regions[ct].items():
            ca_ref=[];ca_mov=[]
            heavy_ref=[];heavy_mov=[]
            for i in positions:
                a=ca(ref[ref_chains[ct]],i);b=ca(mov[mov_chains[ct]],i)
                if a is not None and b is not None:ca_ref.append(a);ca_mov.append(b)
                ha={x.get_name():x for x in heavy(ref[ref_chains[ct]],i)};hb={x.get_name():x for x in heavy(mov[mov_chains[ct]],i)}
                for n in sorted(set(ha)&set(hb)):heavy_ref.append(ha[n]);heavy_mov.append(hb[n])
            def rms(a,b):
                if not a:return np.nan
                return float(np.sqrt(np.mean([(x.coord-y.coord)**2 for x,y in zip(a,b)])))
            rows.append(dict(comparison=label,chain_type=ct,region=region,n_ca=len(ca_ref),ca_rmsd=rms(ca_ref,ca_mov),n_heavy=len(heavy_ref),heavy_rmsd=rms(heavy_ref,heavy_mov)))
    return rows,float(sup.rms),len(ref_at)
def main():
    jobs=[('4PUB',{'H':'H','L':'L'},'4OGY',{'H':'H','L':'L'},'free_4PUB_vs_4OGY_HL'),
          ('4PUB',{'H':'H','L':'L'},'4OGX',{'H':'H','L':'L'},'free_4PUB_vs_4OGX_HL'),
          ('4PUB',{'H':'H','L':'L'},'4OGY',{'H':'M','L':'N'},'free_4PUB_vs_4OGY_MN'),
          ('4OGY',{'H':'H','L':'L'},'4OGX',{'H':'H','L':'L'},'4OGY_HL_vs_4OGX_HL'),
          ('4OGY',{'H':'H','L':'L'},'4OGY',{'H':'M','L':'N'},'4OGY_HL_vs_4OGY_MN')]
    rows=[];summary=[]
    for j in jobs:
        r,fit,n=compare(*j);rows+=r;summary.append(dict(comparison=j[4],framework_fit_rmsd=fit,framework_ca=n))
    pd.DataFrame(rows).to_csv(f'{ROOT}/tables/fab_conformation.tsv',sep='\t',index=False)
    pd.DataFrame(summary).to_csv(f'{ROOT}/tables/fab_conformation_fit.tsv',sep='\t',index=False)
    print(pd.DataFrame(summary).to_string(index=False))
    print('\nCDR rows')
    print(pd.DataFrame(rows)[pd.DataFrame(rows).region.str.contains('H1|H2|H3|L1|L2|L3')].to_string(index=False))
if __name__=='__main__':main()
