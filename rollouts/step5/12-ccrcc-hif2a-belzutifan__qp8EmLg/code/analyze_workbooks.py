from pathlib import Path
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter
import csv, json, statistics

ROOT=Path('/app/analysis')
books={'A':load_workbook(ROOT/'workbook_A.xlsx',data_only=True),'B':load_workbook(ROOT/'workbook_B.xlsx',data_only=True)}
groups=[]
contrasts=[]

def add_group(book,sheet,panel,context,condition,start_col,end_col,row):
    ws=books[book][sheet]
    cells=[ws.cell(row=row,column=c) for c in range(start_col,end_col+1)]
    vals=[float(c.value) for c in cells if c.value is not None]
    groups.append({'workbook':book,'sheet':sheet,'panel':panel,'context':context,'condition':condition,'n':len(vals),'values':vals,'mean':statistics.mean(vals),'sd':statistics.stdev(vals) if len(vals)>1 else 0.0,'min':min(vals),'max':max(vals),'source_cells':f'{cells[0].coordinate}:{cells[-1].coordinate}'})

def group(context,condition,panel=None):
    matches=[g for g in groups if g['context']==context and g['condition']==condition and (panel is None or g['panel']==panel)]
    if len(matches)!=1:
        raise ValueError((context,condition,panel,len(matches)))
    return matches[0]

def add_contrast(panel,context,name,num_cond,den_cond,num_group=None,den_group=None):
    num=num_group or group(context,num_cond,panel)
    den=den_group or group(context,den_cond,panel)
    contrasts.append({'panel':panel,'context':context,'contrast':name,'numerator_condition':num_cond,'denominator_condition':den_cond,'numerator_n':num['n'],'denominator_n':den['n'],'numerator_mean':num['mean'],'numerator_sd':num['sd'],'denominator_mean':den['mean'],'denominator_sd':den['sd'],'ratio_of_means':num['mean']/den['mean'],'percent_change':100*(num['mean']/den['mean']-1),'numerator_source':f"{num['sheet']}!{num['source_cells']}",'denominator_source':f"{den['sheet']}!{den['source_cells']}"})

# Workbook A, Figure 1J: normalized growth/viability-like signal after THOC2/ALYREF perturbation.
for row,context in [(3,'786-O'),(4,'A498'),(5,'HKC8')]:
    for cond,c1,c2 in [('sgCtrl',2,4),('THOC2 sg1',5,7),('THOC2 sg2',8,10),('ALYREF sg1',11,13),('ALYREF sg2',14,16)]:
        add_group('A','Figure 1','Figure 1J',context,cond,c1,c2,row)
    for cond in ['THOC2 sg1','THOC2 sg2','ALYREF sg1','ALYREF sg2']:
        add_contrast('Figure 1J',context,f'{cond} / sgCtrl',cond,'sgCtrl')

# Workbook A, Figure 1L: HIF-2A WT rescue in 786-O.
for cond,c1,c2 in [('EV',2,4),('HIF2A WT',5,7)]:
    add_group('A','Figure 1','Figure 1L','786-O rescue',cond,c1,c2,8)
for row,guide in [(9,'THOC2 sg1'),(10,'THOC2 sg2'),(11,'ALYREF sg1'),(12,'ALYREF sg2')]:
    for cond,c1,c2 in [('EV',2,4),('HIF2A WT',5,7)]:
        add_group('A','Figure 1','Figure 1L',f'786-O rescue {guide}',f'{cond} {guide}',c1,c2,row)
    add_contrast('Figure 1L',f'786-O rescue {guide}',f'HIF2A WT / EV, {guide}',f'HIF2A WT {guide}',f'EV {guide}')
    add_contrast('Figure 1L',f'786-O rescue {guide}',f'EV {guide} / EV sgCtrl',f'EV {guide}','EV sgCtrl',den_group=group('786-O rescue','EV','Figure 1L'))
    add_contrast('Figure 1L',f'786-O rescue {guide}',f'HIF2A WT {guide} / HIF2A WT sgCtrl',f'HIF2A WT {guide}','HIF2A WT sgCtrl',den_group=group('786-O rescue','HIF2A WT','Figure 1L'))
add_contrast('Figure 1L','786-O rescue','HIF2A WT sgCtrl / EV sgCtrl','HIF2A WT','EV')

# Workbook A, Figure 3H/I/J: SOCS3 +/- HIF-2A, with GFP control.
for panel,row in [('Figure 3H',11),('Figure 3I',15),('Figure 3J',19)]:
    for cond,c1,c2 in [('EV',2,4),('SOCS3',5,7),('SOCS3 + GFP',8,10),('SOCS3 + HIF2A',11,13)]:
        add_group('A','Figure 3',panel,panel,cond,c1,c2,row)
    add_contrast(panel,panel,'SOCS3 / EV','SOCS3','EV')
    add_contrast(panel,panel,'SOCS3 + HIF2A / SOCS3 + GFP','SOCS3 + HIF2A','SOCS3 + GFP')
    add_contrast(panel,panel,'SOCS3 + GFP / SOCS3','SOCS3 + GFP','SOCS3')

# Workbook A, Supplement Figure 4J: Ruxolitinib dose response, context only.
for row,context in [(9,'786-O'),(10,'A498'),(11,'UMRC2')]:
    for cond,c1,c2 in [('0 uM',2,4),('2 uM',5,7),('5 uM',8,10)]:
        add_group('A','Supplement Figure 4','Supplement Figure 4J',context,cond,c1,c2,row)
    for dose in ['2 uM','5 uM']:
        add_contrast('Supplement Figure 4J',context,f'Ruxolitinib {dose} / 0 uM',dose,'0 uM')

# Workbook B, Fig S2B: cellular pharmacodynamics in human T cells.
genes=[('HIF1a',2,4),('HIF2a',5,7),('NDRG1',8,10),('GLUT1',11,13),('VEGF',14,16),('Cyclin D1',17,19),('PGK1',20,22)]
for context,row_drug,row_dmso,row_pt in [('Normoxia',3,2,4),('Hypoxia',6,5,7)]:
    for gene,c1,c2 in genes:
        for drug,row in [('Belzutifan',row_drug),('PT2399',row_pt),('DMSO',row_dmso)]:
            add_group('B','Fig S2B','Fig S2B',f'{context} {gene}',drug,c1,c2,row)
        add_contrast('Fig S2B',f'{context} {gene}',f'Belzutifan / DMSO, {context} {gene}','Belzutifan','DMSO')
        add_contrast('Fig S2B',f'{context} {gene}',f'PT2399 / DMSO, {context} {gene}','PT2399','DMSO')

with (ROOT/'selected_groups.tsv').open('w',newline='') as handle:
    fields=['workbook','sheet','panel','context','condition','n','mean','sd','min','max','values','source_cells']
    w=csv.DictWriter(handle,fieldnames=fields,delimiter='\t'); w.writeheader()
    for g in groups:
        row={k:g[k] for k in fields}; row['values']=';'.join(f'{v:.12g}' for v in g['values']); w.writerow(row)
with (ROOT/'selected_contrasts.tsv').open('w',newline='') as handle:
    w=csv.DictWriter(handle,fieldnames=list(contrasts[0]),delimiter='\t'); w.writeheader(); w.writerows(contrasts)

# Concise, report-oriented output.
lines=[]
def emit(s=''):
    lines.append(s)
emit('SELECTED WORKBOOK EFFECT ESTIMATES')
emit('Adjacent replicate cells (usually triplicates; missing cells not imputed) are summarized as recorded values; SD is sample SD. The workbook does not identify technical vs independent biological replication.')
emit('\nFigure 1J (guide / sgCtrl):')
for c in contrasts:
    if c['panel']=='Figure 1J':
        emit(f"{c['context']:6s} {c['contrast']:24s} mean={c['numerator_mean']:.6f} SD={c['numerator_sd']:.6f}; control={c['denominator_mean']:.6f}; ratio={c['ratio_of_means']:.6f}; change={c['percent_change']:.2f}% [{c['numerator_source']} vs {c['denominator_source']}]")
emit('\nFigure 1L (786-O HIF-2A WT rescue):')
for c in contrasts:
    if c['panel']=='Figure 1L':
        emit(f"{c['context']:24s} {c['contrast']:48s} mean={c['numerator_mean']:.6f} SD={c['numerator_sd']:.6f}; denominator={c['denominator_mean']:.6f}; ratio={c['ratio_of_means']:.6f} [{c['numerator_source']} vs {c['denominator_source']}]")
rescue_ratios=[c['ratio_of_means'] for c in contrasts if c['panel']=='Figure 1L' and c['contrast'].startswith('HIF2A WT / EV')]
emit(f'Four-guide rescue ratio: mean={statistics.mean(rescue_ratios):.6f}, range={min(rescue_ratios):.6f}-{max(rescue_ratios):.6f}')
emit('\nFigure 3H/I/J (SOCS3 rescue and GFP control):')
for c in contrasts:
    if c['panel'].startswith('Figure 3'):
        emit(f"{c['panel']:9s} {c['contrast']:34s} mean={c['numerator_mean']:.6f} SD={c['numerator_sd']:.6f}; denominator={c['denominator_mean']:.6f}; ratio={c['ratio_of_means']:.6f}")
emit('\nSupplement Figure 4J (Ruxolitinib, context only):')
for c in contrasts:
    if c['panel']=='Supplement Figure 4J':
        emit(f"{c['context']:6s} {c['contrast']:28s} mean={c['numerator_mean']:.6f}; control={c['denominator_mean']:.6f}; ratio={c['ratio_of_means']:.6f}; change={c['percent_change']:.2f}%")
emit('\nWorkbook B Fig S2B (human T-cell pharmacodynamics):')
for context in ['Normoxia','Hypoxia']:
    emit(context)
    for gene,_,_ in genes:
        c=next(c for c in contrasts if c['panel']=='Fig S2B' and c['context']==f'{context} {gene}' and c['contrast'].startswith('Belzutifan'))
        pt=next(c for c in contrasts if c['panel']=='Fig S2B' and c['context']==f'{context} {gene}' and c['contrast'].startswith('PT2399'))
        emit(f"  {gene:9s} belzutifan mean={c['numerator_mean']:.6f} SD={c['numerator_sd']:.6f}; DMSO={c['denominator_mean']:.6f}; ratio={c['ratio_of_means']:.6f}; change={c['percent_change']:.2f}%; PT2399 ratio={pt['ratio_of_means']:.6f}")
(ROOT/'selected_results.txt').write_text('\n'.join(lines)+'\n')
print('\n'.join(lines))
