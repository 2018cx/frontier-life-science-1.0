"""Reanalyse selected raw individual-animal endpoints in Nature Communications source data."""
from pathlib import Path
import json, math, re
import numpy as np
import openpyxl
from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

XLS=Path('/app/analysis/41467_2025_63782_MOESM7_ESM.xlsx')
wb=openpyxl.load_workbook(XLS,data_only=True)

def nums(row,start=1,end=9):
    return np.array([float(row.cell(1,c).value) for c in range(start,end) if isinstance(row.cell(1,c).value,(int,float))],float)
def fmt(a): return {'n':len(a),'mean':float(np.mean(a)),'sd':float(np.std(a,ddof=1)),'sem':float(np.std(a,ddof=1)/np.sqrt(len(a)))}
def rowvals(sh,row): return np.array([float(sh.cell(row,c).value) for c in range(2,10)],float)
def welch(a,b):
    r=ttest_ind(a,b,equal_var=False)
    return {'mean_difference_a_minus_b':float(np.mean(a)-np.mean(b)),'welch_t':float(r.statistic),'p_unadjusted':float(r.pvalue)}
def group_rows(sh, stop_before=None):
    """group label -> (time -> array) from longitudinal sheets with 8 animal columns."""
    groups={}; current=None
    for r in range(1,(stop_before or sh.max_row+1)):
        a=sh.cell(r,1).value
        if isinstance(a,str) and a.strip() and a.strip().lower() not in ('time (h)','time (days)','threshold (g) hma','paw thickness (mm)','statisitical analysis','statistical analysis') and 'Bonferroni' not in a:
            if not any(isinstance(sh.cell(r,c).value,(int,float)) for c in range(2,10)) and not a.strip().lower().startswith(('bl','time')):
                current=a.strip()
                groups[current]={}
        if current and isinstance(a,(int,float)):
            vals=[sh.cell(r,c).value for c in range(2,10)]
            if all(isinstance(x,(int,float)) for x in vals): groups[current][float(a)]=np.asarray(vals,float)
    return groups

res={}
# PGE2 dose response: acute non-evoked nociception (Fig. 1a), mechanical threshold at 1 h (Fig. 1b).
s=wb['Fig 1a']; groups={s.cell(r,1).value:rowvals(s,r) for r in range(4,9)}
comp=[]
for lab,a in groups.items():
    if lab=='Veh': continue
    test=welch(a,groups['Veh']); comp.append((lab,test['p_unadjusted']))
ps=multipletests([p for _,p in comp],method='holm')[1]
res['fig1a_nociception_seconds']={'groups':{str(k):fmt(v) for k,v in groups.items()},'welch_vs_vehicle_holm':{str(l):{'p_holm':float(p),**welch(groups[l],groups['Veh'])} for (l,_),p in zip(comp,ps)}}
s=wb['Fig 1b']; dose={};
for start,label in [(4,'Veh'),(12,'PGE2_0.1'),(20,'PGE2_0.5'),(28,'PGE2_1.5'),(36,'PGE2_5')]:
    # time 1h is start + 2 (BL row then 0.5 row, 1h row)
    dose[label]=rowvals(s,start+2)
comp=[(lab,welch(a,dose['Veh'])['p_unadjusted']) for lab,a in dose.items() if lab!='Veh']
ps=multipletests([p for _,p in comp],method='holm')[1]
res['fig1b_mechanical_threshold_g_1h']={'groups':{k:fmt(v) for k,v in dose.items()},'welch_vs_vehicle_holm':{l:{'p_holm':float(p),**welch(dose[l],dose['Veh'])} for (l,_),p in zip(comp,ps)}}
# Receptor-cell control: PGE2 1.5 nmol at 1h in cell-specific knockdown and Adv-Cre negative control.
for sheet,labels,base_row in [('Fig 1n',['Control/Pge2','Plp-Ptger4/Pge2'],19),('Fig 1p',['Control/Pge2','Plp-Ptger2/Pge2'],19),('Fig 1q',['Control/Pge2','Adv-Ptger2/Pge2'],19)]:
    s=wb[sheet]; groups={}
    for r in range(1,s.max_row+1):
        lab=s.cell(r,1).value
        if lab in labels and r > 8:
            groups[lab]=rowvals(s,r+4) # label, header, BL, 0.5h, then 1h
    # correct time row: group label, header next, BL next, .5 next, 1h next
    result={'groups_1h':{k:fmt(v) for k,v in groups.items()}}
    if len(groups)==2: result['welch_control_PGE2_vs_knockdown_PGE2']=welch(groups[labels[0]],groups[labels[1]])
    res[sheet+'_PGE2_allodynia_threshold_1h']=result
# Biochemical PGE2 in paw after upstream substrate delivery +/- indomethacin (8 animals/group).
s=wb['Fig 2f']; bio={}
for row,lab in [(4,'PLAA_vehicle'),(5,'PLAA_no_inhibitor'),(6,'PLAA_indomethacin'),(11,'AA_vehicle'),(12,'AA_no_inhibitor'),(13,'AA_indomethacin')]: bio[lab]=rowvals(s,row)
res['fig2f_paw_PGE2_pg_per_mg']={'groups':{k:fmt(v) for k,v in bio.items()},'indomethacin_percent_reduction_vs_no_inhibitor':{'PLAA':float(100*(np.mean(bio['PLAA_no_inhibitor'])-np.mean(bio['PLAA_indomethacin']))/np.mean(bio['PLAA_no_inhibitor'])),'AA':float(100*(np.mean(bio['AA_no_inhibitor'])-np.mean(bio['AA_indomethacin']))/np.mean(bio['AA_no_inhibitor']))},'welch_no_inhibitor_vs_indomethacin':{'PLAA':welch(bio['PLAA_no_inhibitor'],bio['PLAA_indomethacin']),'AA':welch(bio['AA_no_inhibitor'],bio['AA_indomethacin'])}}
# PLAA -> EP2 dependent mechanical allodynia; groups at 2h (peak) from Fig. 2g.
for sheet,time,selected in [('Fig 2g',2,['Control/Veh/Veh','Control/Veh/PLAA','Plp-Ptger2/Veh/PLAA','Control/Indo/PLAA','Plp-Ptger2/Indo/PLAA']),('Fig 2h',2,['Control/Veh/Veh','Control/Veh/AA','Plp-Ptger2/Veh/AA','Control/Indo/AA','Plp-Ptger2/Indo/AA']),('Fig 2i',3,['Control/Veh/Veh','Control/Veh/Cg','Plp-Ptger2/Veh/Cg','Control/Indo/Cg','Plp-Ptger2/Indo/Cg'])]:
    stop=None
    if sheet=='Fig 2i':
        stop=next((r for r in range(1,wb[sheet].max_row+1) if wb[sheet].cell(r,1).value=='Paw thickness (mm)'),None)
    gs=group_rows(wb[sheet],stop_before=stop); out={}
    for label in selected:
        # group naming in Excel may include a different capitalization; exact lookup
        if label in gs and time in gs[label]:out[label]=fmt(gs[label][time])
        else: out[label]={'missing':list(gs.keys())[:30]}
    pairs=[]
    if sheet in ('Fig 2g','Fig 2h'):
        challenge='Control/Veh/PLAA' if sheet=='Fig 2g' else 'Control/Veh/AA'
        comparisons=[('challenge_vs_vehicle','Control/Veh/Veh',challenge),('Ptger2_silencing_vs_challenge',challenge,'Plp-Ptger2/Veh/PLAA' if sheet=='Fig 2g' else 'Plp-Ptger2/Veh/AA'),('indomethacin_vs_challenge',challenge,'Control/Indo/PLAA' if sheet=='Fig 2g' else 'Control/Indo/AA')]
        pvals=[welch(gs[a][time],gs[b][time])['p_unadjusted'] for _,a,b in comparisons]
        adj=multipletests(pvals,method='holm')[1]
        pairs={label:{'p_holm':float(p),**welch(gs[a][time],gs[b][time])} for (label,a,b),p in zip(comparisons,adj)}
    else: pairs={}
    res[sheet+'_mechanical_threshold_g_at_'+str(time)+'h']={'groups':out,'preselected_welch_pairs_holm':pairs}
# write concise JSON and machine-readable printed values
outpath=Path('/app/analysis/pain_source_data_reanalysis.json');outpath.write_text(json.dumps(res,indent=2))
for name,obj in res.items(): print(name,json.dumps(obj,ensure_ascii=False))
