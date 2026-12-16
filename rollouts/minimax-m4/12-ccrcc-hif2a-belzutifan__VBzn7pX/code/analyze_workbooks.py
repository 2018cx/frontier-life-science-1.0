#!/usr/bin/env python3
"""Observation-level extraction and descriptive effect estimates from the two workbooks."""
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter, column_index_from_string
from pathlib import Path
import csv, json, math, statistics
import numpy as np

root=Path('/app/analysis')
wdir=root/'workbooks'; out=root/'workbook_results'; out.mkdir(exist_ok=True)
A=load_workbook(wdir/'JCI201639.sdval.xlsx',data_only=True)
B=load_workbook(wdir/'JCI204613.sdval.xlsx',data_only=True)

def vals(ws, cell_range):
    rows=ws[cell_range]
    out=[]
    for row in rows:
        for c in row:
            if c.value is not None: out.append(float(c.value))
    return out

def summary(v):
    v=list(map(float,v)); n=len(v); mean=statistics.fmean(v)
    sd=statistics.stdev(v) if n>1 else float('nan')
    gm=math.exp(statistics.fmean(math.log(x) for x in v)) if all(x>0 for x in v) else float('nan')
    return {'n':n,'values':v,'mean':mean,'sd':sd,'min':min(v),'max':max(v),'geometric_mean':gm}

def ratio(a,b): return a/b

def add_group(store,panel,label,values,unit='workbook-normalized value'):
    s=summary(values); s.update({'panel':panel,'group':label,'unit':unit}); store.append(s); return s

all_groups=[]; effects=[]

def effect(panel,contrast,estimate,kind,notes=''):
    effects.append({'panel':panel,'contrast':contrast,'estimate':estimate,'kind':kind,'notes':notes})

# Workbook A, Figure 1J: three cell lines x five guide groups, n=3 each.
ws=A['Figure 1']; f1j={}
for row,cell in [(3,'786-O'),(4,'A498'),(5,'HKC8')]:
    f1j[cell]={
      'sgCtrl':vals(ws,f'B{row}:D{row}'), 'THOC2 sg1':vals(ws,f'E{row}:G{row}'),
      'THOC2 sg2':vals(ws,f'H{row}:J{row}'), 'ALYREF sg1':vals(ws,f'K{row}:M{row}'),
      'ALYREF sg2':vals(ws,f'N{row}:P{row}')}
for cell,groups in f1j.items():
    for label,v in groups.items(): add_group(all_groups,'A:Figure 1J',f'{cell} | {label}',v)
    ctrl=summary(groups['sgCtrl'])['mean']
    for label,v in groups.items():
        if label=='sgCtrl': continue
        m=summary(v)['mean']; r=m/ctrl
        effect('A:Figure 1J',f'{cell}: {label} / sgCtrl',r,'ratio of means',f'mean={m:.6f}; sgCtrl mean={ctrl:.6f}; reduction={100*(1-r):.2f}%')
# Selectivity relative to HKC8, matched guide.
for cell in ['786-O','A498']:
    for label in ['THOC2 sg1','THOC2 sg2','ALYREF sg1','ALYREF sg2']:
        r=summary(f1j[cell][label])['mean']/summary(f1j['HKC8'][label])['mean']
        effect('A:Figure 1J',f'{cell} / HKC8 matched {label}',r,'ratio of means','ccRCC line divided by non-ccRCC HKC8 under same guide')

# Workbook A, Figure 1L: 786-O EV vs HIF-2alpha WT, n=3 per cell.
ws=A['Figure 1']; f1l={}
for row,label in [(8,'sgCtrl'),(9,'THOC2 sg1'),(10,'THOC2 sg2'),(11,'ALYREF sg1'),(12,'ALYREF sg2')]:
    f1l[label]={'786-O EV':vals(ws,f'B{row}:D{row}'),'786-O HIF-2alpha WT':vals(ws,f'E{row}:G{row}')}
    for cond,v in f1l[label].items(): add_group(all_groups,'A:Figure 1L',f'{cond} | {label}',v)
for label,groups in f1l.items():
    ev=summary(groups['786-O EV'])['mean']; hi=summary(groups['786-O HIF-2alpha WT'])['mean']
    effect('A:Figure 1L',f'{label}: HIF-2alpha WT / EV',hi/ev,'ratio of means',f'EV mean={ev:.6f}; HIF-2alpha WT mean={hi:.6f}; absolute difference={hi-ev:.6f}')
# Guide-level rescue, excluding sgCtrl, plus normalization to each vector's sgCtrl.
guide_labels=['THOC2 sg1','THOC2 sg2','ALYREF sg1','ALYREF sg2']
ev_means=[summary(f1l[x]['786-O EV'])['mean'] for x in guide_labels]
hi_means=[summary(f1l[x]['786-O HIF-2alpha WT'])['mean'] for x in guide_labels]
diffs=[h-e for h,e in zip(hi_means,ev_means)]
ratios=[h/e for h,e in zip(hi_means,ev_means)]
ev_ctrl=summary(f1l['sgCtrl']['786-O EV'])['mean']; hi_ctrl=summary(f1l['sgCtrl']['786-O HIF-2alpha WT'])['mean']
norm_ratios=[(h/hi_ctrl)/(e/ev_ctrl) for h,e in zip(hi_means,ev_means)]
did=[(h-e)-(hi_ctrl-ev_ctrl) for h,e in zip(hi_means,ev_means)]
effect('A:Figure 1L','four knockdown guides: mean HIF-2alpha WT / EV',statistics.fmean(ratios),'mean of guide-level ratios',f'guide ratios={[round(x,6) for x in ratios]}')
effect('A:Figure 1L','four knockdown guides: mean absolute rescue',statistics.fmean(diffs),'mean of guide-level differences',f'guide differences={[round(x,6) for x in diffs]}')
effect('A:Figure 1L','four knockdown guides: sgCtrl-normalized rescue ratio',statistics.fmean(norm_ratios),'mean of normalized guide-level ratios',f'normalized ratios={[round(x,6) for x in norm_ratios]}')
effect('A:Figure 1L','four knockdown guides: difference-in-differences rescue',statistics.fmean(did),'mean interaction contrast',f'(HIF2A-EV under guide) minus (HIF2A-EV under sgCtrl); values={[round(x,6) for x in did]}')
# A t interval treating the four guide means as paired units (descriptive sensitivity only).
if len(diffs)>1:
    md=statistics.fmean(diffs); sd=statistics.stdev(diffs); se=sd/math.sqrt(len(diffs))
    tcrit=3.182446305284263 # df=3, two-sided 95%
    effect('A:Figure 1L','four knockdown guides: paired mean absolute rescue 95% t interval','%.6f to %.6f'%(md-tcrit*se,md+tcrit*se),'95% t interval',f'n=4 guide means; SD={sd:.6f}; not a biological-replicate interval')

# Workbook A, Figure 3C/D: HIF2a readout, EV vs SOCS3 OE, n=6 each.
ws=A['Figure 3']
for panel,row in [('A:Figure 3C',3),('A:Figure 3D',7)]:
    ev=vals(ws,f'B{row}:G{row}'); oe=vals(ws,f'H{row}:M{row}')
    add_group(all_groups,panel,'EV',ev); add_group(all_groups,panel,'SOCS3 OE',oe)
    effect(panel,'SOCS3 OE / EV',summary(oe)['mean']/summary(ev)['mean'],'ratio of means',f'EV mean={summary(ev)["mean"]:.6f}; SOCS3 OE mean={summary(oe)["mean"]:.6f}')
# Workbook A, Figure 3H/I/J: four conditions, n=3 each; model and endpoint absent.
for panel,row in [('A:Figure 3H',11),('A:Figure 3I',15),('A:Figure 3J',19)]:
    groups={'EV':vals(ws,f'B{row}:D{row}'),'SOCS3':vals(ws,f'E{row}:G{row}'),'SOCS3 + GFP':vals(ws,f'H{row}:J{row}'),'SOCS3 + HIF-2alpha':vals(ws,f'K{row}:M{row}')}
    for label,v in groups.items(): add_group(all_groups,panel,label,v)
    effect(panel,'SOCS3 + HIF-2alpha / SOCS3 + GFP',summary(groups['SOCS3 + HIF-2alpha'])['mean']/summary(groups['SOCS3 + GFP'])['mean'],'ratio of means','model and assay endpoint are not labeled in workbook')
# Workbook A, Supplement Figure 4L: two unlabeled rows; model is 786-O.
ws=A['Supplement Figure 4']
for row in [15,16]:
    ev=vals(ws,f'B{row}:D{row}'); hi=vals(ws,f'E{row}:G{row}')
    add_group(all_groups,'A:Supplement Figure 4L',f'786-O EV | unlabeled row {row}',ev)
    add_group(all_groups,'A:Supplement Figure 4L',f'786-O HIF-2alpha OE | unlabeled row {row}',hi)
    effect('A:Supplement Figure 4L',f'unlabeled row {row}: HIF-2alpha OE / EV',summary(hi)['mean']/summary(ev)['mean'],'ratio of means','condition represented by row is unlabeled')

# Workbook A, Supplement Figure 4N: PT2977 is a PubChem synonym of belzutifan.
# The model and assay endpoint are not labeled in the workbook.
ws=A['Supplement Figure 4']
f4n={'Ctrl':vals(ws,'B20:D20'),'Ruxo 2 uM':vals(ws,'E20:G20'),'Ruxo 5 uM':vals(ws,'H20:J20'),'PT2977 2 uM':vals(ws,'K20:M20')}
for label,v in f4n.items(): add_group(all_groups,'A:Supplement Figure 4N',label,v)
for label in ['Ruxo 2 uM','Ruxo 5 uM','PT2977 2 uM']:
    effect('A:Supplement Figure 4N',f'{label} / Ctrl',summary(f4n[label])['mean']/summary(f4n['Ctrl'])['mean'],'ratio of means','model and assay endpoint are not labeled; PT2977=belzutifan by PubChem synonym record')

# Workbook A, Figure 6F/I: guide identities and model are not labeled. Preserve the
# measurements, but do not call these EPAS1 perturbations without external annotation.
ws=A['FIgure 6']
f6f={}
for col,label in [('B','sgCtrl'),('E','sg1'),('H','sg2'),('K','sg3'),('N','sg4'),('Q','sg5'),('T','sg6'),('W','sg7'),('Z','sg8'),('AC','sg9')]:
    end=get_column_letter(column_index_from_string(col)+2)
    f6f[label]=vals(ws,f'{col}7:{end}7')
    add_group(all_groups,'A:Figure 6F',label,f6f[label])
for label,v in f6f.items():
    if label!='sgCtrl':
        effect('A:Figure 6F',f'{label} / sgCtrl',summary(v)['mean']/summary(f6f['sgCtrl'])['mean'],'ratio of means','guide target and model are not labeled')
f6i={}
for row,construct in [(11,'SOCS3 + GFP'),(12,'SOCS3 + HIF-2alpha')]:
    f6i[construct]={}
    for col,label in [('B','sgCtrl'),('E','sg3'),('H','sg5'),('K','sg8'),('N','sg9')]:
        end=get_column_letter(column_index_from_string(col)+2)
        f6i[construct][label]=vals(ws,f'{col}{row}:{end}{row}')
        add_group(all_groups,'A:Figure 6I',f'{construct} | {label}',f6i[construct][label])
for label in ['sgCtrl','sg3','sg5','sg8','sg9']:
    g=summary(f6i['SOCS3 + GFP'][label])['mean']; h=summary(f6i['SOCS3 + HIF-2alpha'][label])['mean']
    effect('A:Figure 6I',f'{label}: SOCS3 + HIF-2alpha / SOCS3 + GFP',h/g,'ratio of means','guide target and model are not labeled; cannot establish EPAS1 specificity')

# Workbook B, Fig S1B: six donors, HIF-2alpha KO vs non-targeting, three values each.
ws=B['Fig S1B']; donor_rows=[16,17,18,19,20,21]; donor=[]
for row in donor_rows:
    sample=ws[f'B{row}'].value
    nt=vals(ws,f'D{row}:F{row}'); ko=vals(ws,f'H{row}:J{row}')
    donor.append({'sample':sample,'non_targeting':summary(nt),'HIF2alpha_KO':summary(ko),'ratio_KO_over_NT':summary(ko)['mean']/summary(nt)['mean']})
    add_group(all_groups,'B:Fig S1B',f'{sample} | Non-Targeting',nt)
    add_group(all_groups,'B:Fig S1B',f'{sample} | HIF-2alpha KO',ko)
log_ratios=[math.log(x['ratio_KO_over_NT']) for x in donor]
mean_log=statistics.fmean(log_ratios); sd_log=statistics.stdev(log_ratios); se=sd_log/math.sqrt(len(log_ratios)); tcrit=2.5705818356363146 # df=5
effect('B:Fig S1B','HIF-2alpha KO / Non-Targeting',math.exp(mean_log),'geometric mean of donor-level ratios',f'donor ratios={[round(x["ratio_KO_over_NT"],6) for x in donor]}')
effect('B:Fig S1B','HIF-2alpha KO / Non-Targeting 95% t interval on log scale','%.6f to %.6f'%(math.exp(mean_log-tcrit*se),math.exp(mean_log+tcrit*se)),'95% t interval',f'n={len(donor)} donors; endpoint label absent; values are likely normalized expression')

# Workbook B, Fig S2B: condition x gene, usually n=3; one missing value.
ws=B['Fig S2B']; genes={'HIF1a':'B','HIF2a':'E','NDRG1':'H','GLUT1':'K','VEGF':'N','Cyclin D1':'Q','PGK1':'T'}
conditions={2:'Normoxia DMSO',3:'Normoxia Belzutifan',4:'Normoxia PT2399',5:'Hypoxia DMSO',6:'Hypoxia Belzutifan',7:'Hypoxia PT2399'}
f2b={}
for row,cond in conditions.items():
    f2b[cond]={}
    for gene,col in genes.items():
        end=chr(ord(col)+2)
        v=vals(ws,f'{col}{row}:{end}{row}')
        f2b[cond][gene]=summary(v); add_group(all_groups,'B:Fig S2B',f'{cond} | {gene}',v)
for oxygen in ['Normoxia','Hypoxia']:
    for drug in ['Belzutifan','PT2399']:
        for gene in genes:
            a=f2b[f'{oxygen} {drug}'][gene]['mean']; b=f2b[f'{oxygen} DMSO'][gene]['mean']
            effect('B:Fig S2B',f'{oxygen}: {drug} / DMSO | {gene}',a/b,'ratio of means',f'drug mean={a:.6f}; DMSO mean={b:.6f}; n_drug={f2b[f"{oxygen} {drug}"][gene]["n"]}')
# Concordance of log drug effects across the 14 gene/oxygen combinations.
for oxygen in ['Normoxia','Hypoxia']:
    x=[]; y=[]; labels=[]
    for gene in genes:
        x.append(math.log(f2b[f'{oxygen} Belzutifan'][gene]['mean']/f2b[f'{oxygen} DMSO'][gene]['mean']))
        y.append(math.log(f2b[f'{oxygen} PT2399'][gene]['mean']/f2b[f'{oxygen} DMSO'][gene]['mean']))
        labels.append(gene)
    r=float(np.corrcoef(x,y)[0,1])
    effect('B:Fig S2B',f'{oxygen}: correlation of Belzutifan and PT2399 log ratios across genes',r,'Pearson correlation',f'genes={labels}; ratios are means of n=3 workbook replicates')

# Workbook B, Fig S7B/C: pocket-variant-labeled experiment, endpoint absent.
ws=B['Fig S7B']; s7b=[]
for row in [3,4,5]:
    donor_id=ws[f'A{row}'].value
    for genotype,ctrl_col,drug_col in [('G323E Baseline','B','C'),('WT_Baseline','E','F')]:
        c=vals(ws,f'{ctrl_col}{row}:{ctrl_col}{row}'); d=vals(ws,f'{drug_col}{row}:{drug_col}{row}')
        s7b.append({'donor':donor_id,'genotype':genotype,'control':c[0],'belzutifan':d[0],'difference':d[0]-c[0],'ratio':d[0]/c[0]})
        add_group(all_groups,'B:Fig S7B',f'donor {donor_id} | {genotype} | Control',c)
        add_group(all_groups,'B:Fig S7B',f'donor {donor_id} | {genotype} | Belzutifan',d)
for genotype in ['G323E Baseline','WT_Baseline']:
    rows=[x for x in s7b if x['genotype']==genotype]
    effect('B:Fig S7B',f'{genotype}: Belzutifan / Control',statistics.fmean(x['ratio'] for x in rows),'mean of paired donor ratios',f'donor ratios={[round(x["ratio"],6) for x in rows]}; endpoint absent')
    effect('B:Fig S7B',f'{genotype}: Belzutifan - Control',statistics.fmean(x['difference'] for x in rows),'mean paired difference',f'donor differences={[round(x["difference"],6) for x in rows]}; endpoint absent')
ws=B['Fig S7C']; s7c=[]
for row in [2,3,4]:
    donor_id=ws[f'A{row}'].value; c=vals(ws,f'B{row}:B{row}')[0]; d=vals(ws,f'C{row}:C{row}')[0]
    s7c.append({'donor':donor_id,'control':c,'belzutifan':d,'difference':d-c,'ratio':d/c})
    add_group(all_groups,'B:Fig S7C',f'donor {donor_id} | Control',[c]); add_group(all_groups,'B:Fig S7C',f'donor {donor_id} | Belzutifan',[d])
effect('B:Fig S7C','Belzutifan / Control',statistics.fmean(x['ratio'] for x in s7c),'mean of paired donor ratios',f'donor ratios={[round(x["ratio"],6) for x in s7c]}; genotype and endpoint absent')
effect('B:Fig S7C','Belzutifan - Control',statistics.fmean(x['difference'] for x in s7c),'mean paired difference',f'donor differences={[round(x["difference"],6) for x in s7c]}; genotype and endpoint absent')

# Write outputs.
with open(out/'group_summaries.csv','w',newline='') as f:
    fields=['panel','group','unit','n','mean','sd','min','max','geometric_mean','values']
    w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
    for g in all_groups: w.writerow({k:g[k] for k in fields})
with open(out/'effects.csv','w',newline='') as f:
    fields=['panel','contrast','kind','estimate','notes']; w=csv.DictWriter(f,fieldnames=fields); w.writeheader(); w.writerows(effects)
json.dump({'figure1J':f1j,'figure1L':f1l,'S1B_HIF2A_KO':donor,'S7B':s7b,'S7C':s7c},open(out/'selected_raw_groups.json','w'),indent=2)

# Human-readable audit output.
lines=[]
lines.append('WORKBOOK HASHES')
import hashlib
for p in sorted(wdir.glob('*.xlsx')):
    lines.append(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}  {p.stat().st_size} bytes')
lines.append('')
for panel in sorted(set(g['panel'] for g in all_groups)):
    lines.append(f'## {panel}')
    for g in all_groups:
        if g['panel']!=panel: continue
        lines.append(f"{g['group']}: n={g['n']} mean={g['mean']:.6f} sd={g['sd']:.6f} min={g['min']:.6f} max={g['max']:.6f} values={g['values']}")
    lines.append('EFFECTS')
    for e in effects:
        if e['panel']==panel:
            est=e['estimate']; est=f'{est:.6f}' if isinstance(est,float) else est
            lines.append(f"{e['contrast']} = {est} [{e['kind']}] {e['notes']}")
    lines.append('')
(out/'workbook_analysis_output.txt').write_text('\n'.join(lines))
print('\n'.join(lines))
