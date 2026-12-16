from pathlib import Path
import openpyxl, statistics, math

def vals(ws,row,c1,c2):
    return [float(ws.cell(row,c).value) for c in range(c1,c2+1) if ws.cell(row,c).value is not None]
def mean(v): return statistics.mean(v)
def sd(v): return statistics.stdev(v) if len(v)>1 else float('nan')
def fmt(v): return f'{v:.3f}'
def show_contrast(label,a,b,denom=None):
    d=mean(a)-mean(b)
    rel=100*d/mean(b) if mean(b)!=0 else float('nan')
    extra=f'; closure={d/denom:.3f}' if denom else ''
    print(f'{label}: A(n={len(a)}) mean={fmt(mean(a))} sd={fmt(sd(a))}; B(n={len(b)}) mean={fmt(mean(b))} sd={fmt(sd(b))}; A-B={fmt(d)} ({rel:+.1f}% of B){extra}')

pa=Path('/app/analysis/data/JCI201639.sdval.xlsx')
wa=openpyxl.load_workbook(pa,data_only=True)
print('=== JCI201639: HIF-2A rescue experiments ===')
ws=wa['Figure 1']
ctrl_ev=vals(ws,8,2,4); ctrl_wt=vals(ws,8,5,7)
print('Figure 1L, 786-O EV sgCtrl',ctrl_ev,'HIF-2A WT sgCtrl',ctrl_wt)
for r,name in [(9,'THOC2 sg1'),(10,'THOC2 sg2'),(11,'ALYREF sg1'),(12,'ALYREF sg2')]:
    ev=vals(ws,r,2,4); wt=vals(ws,r,5,7)
    loss=mean(ctrl_ev)-mean(ev)
    rescue_net=(mean(wt)-mean(ctrl_wt))-(mean(ev)-mean(ctrl_ev))
    print(f'{name}: EV={ev} HIF2A-WT={wt}')
    show_contrast('  WT vs EV in perturbed cells',wt,ev)
    print(f'  interaction={(mean(wt)-mean(ctrl_wt))-(mean(ev)-mean(ctrl_ev)):.3f}; fraction of EV loss closed={rescue_net/loss:.3f}')

ws=wa['Figure 3']
for row in [11,15,19]:
    ev=vals(ws,row,2,4); socs=vals(ws,row,5,7); gfp=vals(ws,row,8,10); hif=vals(ws,row,11,13)
    label={11:'Figure 3H',15:'Figure 3I',19:'Figure 3J'}[row]
    closure=(mean(hif)-mean(gfp))/(mean(ev)-mean(gfp))
    print(f'\n{label}: EV={ev}; SOCS3={socs}; SOCS3+GFP={gfp}; SOCS3+HIF2A={hif}')
    show_contrast('  HIF2A vs GFP within SOCS3',hif,gfp,denom=mean(ev)-mean(gfp))
    print(f'  fraction of EV-to-GFP gap closed={closure:.3f}')

ws=wa['FIgure 6']
ctrl_gfp=vals(ws,11,2,4); ctrl_hif=vals(ws,12,2,4)
print('\nFigure 6I (model not named in workbook):')
for col,name in [(5,'sg3'),(8,'sg5'),(11,'sg8'),(14,'sg9')]:
    gfp=vals(ws,11,col,col+2); hif=vals(ws,12,col,col+2)
    closure=(mean(hif)-mean(gfp))/(mean(ctrl_gfp)-mean(gfp))
    print(f'{name}: GFP={gfp} HIF2A={hif}; HIF-GFP={mean(hif)-mean(gfp):.3f}; closure={closure:.3f}')
print(f'sgCtrl: GFP={ctrl_gfp} HIF2A={ctrl_hif}; HIF-GFP={mean(ctrl_hif)-mean(ctrl_gfp):.3f}')

# Search labels to establish whether a direct HIF2A/EPAS1 loss-of-function group exists in workbook A.
terms=[]
for ws in wa.worksheets:
    for row in ws.iter_rows():
        for c in row:
            s=str(c.value).lower() if c.value is not None else ''
            if any(t in s for t in ['hif-2','hif2','epas1']):
                loss=any(t in s for t in ['sg','sirna','shrna','ko','knock'])
                terms.append((ws.title,c.coordinate,str(c.value),loss))
print('\nHIF/EPAS1 labels found:',len(terms),'; labels combining HIF/EPAS1 with loss-of-function words:',sum(x[3] for x in terms))
for x in terms:
    if x[3]: print(' ',x)

pb=Path('/app/analysis/data/JCI204613.sdval.xlsx')
wb=openpyxl.load_workbook(pb,data_only=True)
print('\n=== JCI204613: belzutifan functional measurements (human cells; not binding) ===')
ws=wb['Fig S2B']
genes={2:'HIF1a',5:'HIF2a',8:'NDRG1',11:'GLUT1',14:'VEGFA',17:'Cyclin D1',20:'PGK1'}
for cond_row,cond in [(2,'Normoxia DMSO'),(3,'Normoxia Belzutifan'),(5,'Hypoxia DMSO'),(6,'Hypoxia Belzutifan')]:
    print(cond)
    for col,g in genes.items():
        v=vals(ws,cond_row,col,col+2)
        print(f'  {g}: mean={mean(v):.3f}, values={[round(x,3) for x in v]}')
print('Belzutifan minus matched DMSO means (S2B):')
for ctrl,bz,dose in [(2,3,'Normoxia'),(5,6,'Hypoxia')]:
    for col,g in genes.items():
        a=vals(ws,bz,col,col+2);b=vals(ws,ctrl,col,col+2)
        print(f'  {dose} {g}: {mean(a)-mean(b):+.3f} ({mean(a)/mean(b):.3f}x)')

ws=wb['Fig S2C']
blocks=[(6,'HIF-2a'),(10,'GLUT1'),(14,'NDRG1'),(18,'VEGFA'),(22,'CCND1'),(26,'PGK1')]
print('\nFig S2C: Belzutifan minus matched Control means (4 listed observations each; normoxia cols C:F, hypoxia G:J)')
for row,g in blocks:
    ctrl_n=vals(ws,row,3,6); bz_n=vals(ws,row+1,3,6); ctrl_h=vals(ws,row,7,10); bz_h=vals(ws,row+1,7,10)
    print(f'  {g} normoxia: control={mean(ctrl_n):.3f}, belzutifan={mean(bz_n):.3f}, diff={mean(bz_n)-mean(ctrl_n):+.3f}, ratio={mean(bz_n)/mean(ctrl_n):.3f}x')
    print(f'  {g} hypoxia: control={mean(ctrl_h):.3f}, belzutifan={mean(bz_h):.3f}, diff={mean(bz_h)-mean(ctrl_h):+.3f}, ratio={mean(bz_h)/mean(ctrl_h):.3f}x')

print('\nFig S7B: paired Belzutifan minus Control (human donors)')
ws=wb['Fig S7B']
for name,c1,c2 in [('G323E',2,3),('WT',5,6)]:
    paired=[float(ws.cell(r,c2).value)-float(ws.cell(r,c1).value) for r in range(3,6)]
    print(f'  {name}: paired differences={paired}; mean={mean(paired):+.3f}')
diff_g=[float(ws.cell(r,3).value)-float(ws.cell(r,2).value) for r in range(3,6)]
diff_w=[float(ws.cell(r,6).value)-float(ws.cell(r,5).value) for r in range(3,6)]
print(f'  drug-by-genotype interaction (WT-G323E)={mean(diff_w)-mean(diff_g):+.3f}')
ws=wb['Fig S7C']
paired=[float(ws.cell(r,3).value)-float(ws.cell(r,2).value) for r in range(2,5)]
print(f'Fig S7C: paired differences={paired}; mean={mean(paired):+.3f}')
