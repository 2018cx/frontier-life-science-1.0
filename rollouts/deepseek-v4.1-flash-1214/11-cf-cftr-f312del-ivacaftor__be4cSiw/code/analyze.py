#!/usr/bin/env python3
"""Recompute contrasts from observation values in the JCI Insight source-data workbook."""
import itertools, json, math
from pathlib import Path
import numpy as np
import openpyxl
from scipy import stats

ROOT=Path('/app/analysis')
WB=openpyxl.load_workbook(ROOT/'workbook.xlsx',data_only=False,read_only=False)

def arr(ws, a,b, rows):
    out=[]
    for r in rows:
        for c in range(a,b+1):
            v=ws.cell(r,c).value
            if isinstance(v,(int,float)) and not isinstance(v,bool): out.append(float(v))
    return np.array(out,float)

def summary(x):
    x=np.asarray(x,float); n=len(x); sd=float(np.std(x,ddof=1)) if n>1 else None
    return {'n':n,'mean':float(np.mean(x)),'sd':sd,'sem':float(sd/math.sqrt(n)) if sd is not None else None}

def welch(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float)
    t=stats.ttest_ind(a,b,equal_var=False)
    df=(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))**2/((a.var(ddof=1)/len(a))**2/(len(a)-1)+(b.var(ddof=1)/len(b))**2/(len(b)-1))
    diff=a.mean()-b.mean(); se=math.sqrt(a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b)); crit=stats.t.ppf(.975,df)
    return {'mean_difference_first_minus_second':float(diff),'difference_95ci':[float(diff-crit*se),float(diff+crit*se)],'welch_t':float(t.statistic),'df':float(df),'p_two_sided':float(t.pvalue)}

def perm_diff(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float); pooled=np.r_[a,b]; n=len(a); obs=abs(a.mean()-b.mean())
    vals=[]
    for ix in itertools.combinations(range(len(pooled)),n):
        mask=np.zeros(len(pooled),dtype=bool); mask[list(ix)]=True
        vals.append(abs(pooled[mask].mean()-pooled[~mask].mean()))
    return {'exact_randomization_p_two_sided':float(np.mean(np.asarray(vals)>=obs-1e-12)),'n_assignments':len(vals)}

def two(a,b): return {'first':summary(a),'second':summary(b),**welch(a,b),**perm_diff(a,b),'ratio_first_over_second':float(np.mean(a)/np.mean(b))}

res={}
# Fig 2: individual means (explicitly means of four technical replicates)
ws=WB['Source Data for Figure 2']
f312f508=arr(ws,2,2,range(7,10)); f508wt=arr(ws,4,4,range(7,10)); wtwt=arr(ws,6,6,range(7,19))
res['figure2_delta_Isc_uA']={'F312del_F508del':summary(f312f508),'F508del_WT':summary(f508wt),'WT_WT':summary(wtwt),
    'oneway_anova':{'F':float(stats.f_oneway(f312f508,f508wt,wtwt).statistic),'p':float(stats.f_oneway(f312f508,f508wt,wtwt).pvalue)}}

# Fig 4: single channel observation rows
ws=WB['Source Data for Figure 4']
for label,start in [('current_amplitude',6),('open_probability',15),('MBD',24),('IBI',33)]:
    wt=arr(ws,2,9,[start]); mutant=arr(ws,2,9,[start+1])
    res['figure4_'+label]=two(mutant,wt)

# Fig 5: concentration series, recalculate each row and compare the high dose with control
ws=WB['Source Data for Figure 5']
for label,start in [('current_amplitude',6),('open_probability',18)]:
    groups=[arr(ws,2,9,[start+i]) for i in range(5)]
    names=['control','10_nM','100_nM','1_uM','10_uM']
    gs={n:summary(x) for n,x in zip(names,groups)}
    a=stats.f_oneway(*groups)
    contrast=two(groups[4],groups[0])
    # OLS trend on ordinal dose rank; concentration spacing is log-like except absent zero
    x=np.repeat(np.arange(5), [len(g) for g in groups]); y=np.concatenate(groups)
    ols=stats.linregress(x,y)
    res['figure5_'+label]={'groups':gs,'oneway_anova':{'F':float(a.statistic),'p':float(a.pvalue)},
        '10uM_vs_control':contrast,'ordinal_dose_slope':float(ols.slope),'ordinal_slope_p':float(ols.pvalue)}

# Fig 6A maturation: each row is normalized ratio; three row values
ws=WB['Source Data for Figure 6A']
trans={'F312del':arr(ws,2,4,[6]),'F508del':arr(ws,2,4,[7]),'WT':arr(ws,2,4,[8])}
stable={'WT':arr(ws,2,4,[21]),'F312del_C1':arr(ws,2,4,[22]),'F312del_C2':arr(ws,2,4,[23])}
res['figure6A_maturation']={'transient':{k:summary(v) for k,v in trans.items()},
    'F312del_vs_WT_transient':two(trans['F312del'],trans['WT']),
    'stable':{k:summary(v) for k,v in stable.items()},
    'F312del_C1_vs_WT_stable':two(stable['F312del_C1'],stable['WT']),
    'F312del_C2_vs_WT_stable':two(stable['F312del_C2'],stable['WT'])}

# Fig 6B qPCR: average the three technical Cq values in each of four columns, then 2^-dCq.
# Report both CFTR amplicon sets because the workbook has no raw WT comparator and its displayed selection is a formula output.
ws=WB['Source Data for Figure 6B']
def cq_cols(rows):
    return np.mean(np.array([[float(ws.cell(r,c).value) for c in range(2,6)] for r in rows]),axis=0)
c2,c5,hp=cq_cols(range(4,7)),cq_cols(range(7,10)),cq_cols(range(10,13))
res['figure6B_mRNA_2minus_deltaCt']={'CFTR2_vs_HPRT1':{'technical_column_estimates':[float(x) for x in 2**(-(c2-hp))],
        'mean_across_columns':float(np.mean(2**(-(c2-hp))))},
    'CFTR5_vs_HPRT1':{'technical_column_estimates':[float(x) for x in 2**(-(c5-hp))],
        'mean_across_columns':float(np.mean(2**(-(c5-hp))))}}

# Fig 7: means are the finest observations supplied. Quantify response directly; do not trust stored fit outputs.
ws=WB['Source Data for Figure 7']
names=['F312del_C1','F312del_C2','G551D_C4','G551D_C5','WT','F508C']
starts=[2,5,8,11,14,17]
dose={float(ws.cell(r,1).value):r for r in range(6,12)}
vals={}
for n,s in zip(names,starts):
    vals[n]={'basal_0.005uM':float(ws.cell(dose[0.005],s).value),
             'at_10uM':float(ws.cell(dose[10],s).value),
             'reported_n_at_10uM':int(ws.cell(dose[10],s+2).value)}
res['figure7_forskolin_response']={'groups':vals,
    'at_10uM_relative_to_WT':{n:vals[n]['at_10uM']/vals['WT']['at_10uM'] for n in names},
    'at_10uM_fold_over_0.005uM':{n:vals[n]['at_10uM']/vals[n]['basal_0.005uM'] for n in names if vals[n]['basal_0.005uM']!=0}}

# Structure: atom-distance analysis (also retained as its own script for direct reproduction)
from Bio.PDB import MMCIFParser
s=MMCIFParser(QUIET=True).get_structure('6O2P',str(ROOT/'6O2P.cif'))[0]
chain=s['A']; ligand=list(chain[' ',1601,' ']) if (' ',1601,' ') in chain else [r for r in chain if r.resname=='VX7'][0]
def mindist(r1,r2):
    d=[]
    for a in r1:
        if a.element=='H': continue
        for b in r2:
            if b.element=='H': continue
            d.append((float(np.linalg.norm(a.coord-b.coord)),a.name,b.name))
    return min(d)
f312=chain[(' ',312,' ')]
contacts=[]
for r in chain:
    if r.resname=='VX7' or 'H_' in r.resname: continue
    try: d=mindist(r,ligand)
    except ValueError: continue
    if d[0] <= 5.0: contacts.append({'residue':r.resname+str(r.id[1]),'distance_A':d[0],'atom_pair':[d[1],d[2]]})
res['structure_6O2P']={'F312_contact':mindist(f312,ligand),'contacts_within_5A':sorted(contacts,key=lambda z:z['distance_A'])}

(ROOT/'results.json').write_text(json.dumps(res,indent=2)+'\n')
print(json.dumps(res,indent=2))
