from pathlib import Path
from statistics import mean, stdev
from openpyxl import load_workbook
from openpyxl.utils import get_column_letter as letter
from scipy.stats import t

ROOT=Path(__file__).resolve().parent
A,B=(load_workbook(ROOT/f'{k}.xlsx',data_only=True) for k in 'AB')

def get(s,r,c,n=3):
    return [s.cell(r,i).value for i in range(c,c+n) if s.cell(r,i).value is not None]

def group(s,r,c,n=3):
    z=get(s,r,c,n)
    return f'{letter(c)}{r}:{letter(c+n-1)}{r} {mean(z):.4f} ± {stdev(z):.4f} (n={len(z)})'

def groups(s,r,starts,n=3):
    return ' | '.join(group(s,r,c,n) for c in starts)

def m(s,r,c,n=3): return mean(get(s,r,c,n))

def ri(x): return f'{100*x:+.1f}%'

s=A['Figure 1']
print('A Figure 1J: sgCtrl, THOC2 sg1/2, ALYREF sg1/2')
for r in [3,4,5]:
    c=m(s,r,2)
    print(s.cell(r,1).value,groups(s,r,range(2,17,3)), 'relative to sgCtrl',*[ri(m(s,r,j)/c-1) for j in range(5,17,3)])
print('\nA Figure 1L 786-O EV vs HIF-2α WT: ratios normalized to like-vector sgCtrl, ratio-scale interaction and fraction recovered')
for r in range(8,13):
    ev,wt=m(s,r,2)/m(s,8,2),m(s,r,5)/m(s,8,5)
    rec=(wt-ev)/(1-ev) if r>8 else float('nan')
    print(s.cell(r,1).value,groups(s,r,[2,5]), f'normalized EV={ev:.4f} WT={wt:.4f} delta={wt-ev:+.4f} recovery={ri(rec)}')

s=A['Figure 3']
print('\nA Figure 3C/D: EV, SOCS3 OE HIF2a; model unstated')
for r in [3,7]:
    print(groups(s,r,[2,8],6),ri(m(s,r,8,6)/m(s,r,2,6)-1))
print('\nA Figure 3H/I/J: EV, SOCS3, SOCS3+GFP, SOCS3+HIF2A; models unstated')
for r in [11,15,19]:
    ev,soc,gfp,hif=[m(s,r,c) for c in [2,5,8,11]]
    rec=(hif-gfp)/(ev-gfp)
    print(s.cell(r-2,1).value,groups(s,r,[2,5,8,11]), f'HIF-GFP {hif-gfp:+.4f}; frac GFP-to-EV gap recovered {ri(rec)}')

s=A['Supplement Figure 2']
print('\nA Supplement Figure 2L: molecular measurements after SOCS3 guides relative to sgCtrl; VEGFA/CCND1/NDRG1')
for r in [54,59,64,69,74,79]:
    print(s.cell(r,1).value)
    for i in range(r+1,r+4):
        print(s.cell(i,2).value,groups(s,i,[3,6,9]),'ratios',*[f'{m(s,i,c)/m(s,i,3):.3f}' for c in [6,9]])

s=A['Supplement Figure 4']
print('\nA Supplement Figure 4J: 0, 2 and 5 concentration groups (agent not named in J)')
for r in [9,10,11]:
    print(s.cell(r,1).value, groups(s,r,[2,5,8]),*[ri(m(s,r,c)/m(s,r,2)-1) for c in [5,8]])
print('A Supplement Figure 4L: unnamed rows 15 and 16, control add-back vs HIF2A OE')
for r in [15,16]: print(groups(s,r,[2,5]))

s=A['FIgure 6']
print('\nA Figure 6D and F: all guide means relative to sgctrl, guide target and cell model unstated')
for r,last in [(3,32),(7,29)]:
    for c in range(2,last+1,3): print(r,s.cell(r-1,c).value, group(s,r,c), ri(m(s,r,c)/m(s,r,2)-1))
print('A Figure 6I: SOCS3+GFP vs SOCS3+HIF2A within each generic guide, normalized to each vector sgCtrl')
for c in [2,5,8,11,14]:
    ev,wt=m(s,11,c)/m(s,11,2),m(s,12,c)/m(s,12,2)
    print(s.cell(10,c).value, group(s,11,c),group(s,12,c),f'normalized GFP={ev:.4f} WT={wt:.4f} delta={wt-ev:+.4f}')

s=B['Fig S2B']
print('\nB Fig S2B: same-oxygen DMSO vs belzutifan vs PT2399 by column block; ratio of group means; model unstated on sheet')
for r in [2,5]:
    for c in range(2,23,3):
        print(s.cell(r,1).value,s.cell(1,c).value,group(s,r,c),group(s,r+1,c),group(s,r+2,c),*[ri(m(s,r+i,c)/m(s,r,c)-1) for i in [1,2]])

s=B['Fig S7B']
print('\nB Fig S7B: donor-matched variant/WT by treatment interaction (as labeled), unit unstated')
changes=[[],[]]; ints=[]
for r in range(3,6):
    variant=s.cell(r,3).value-s.cell(r,2).value
    wt=s.cell(r,6).value-s.cell(r,5).value
    print(f'row {r}: variant {variant:+.4f}, WT {wt:+.4f}, interaction {variant-wt:+.4f}')
    changes[0].append(variant); changes[1].append(wt); ints.append(variant-wt)
n=len(ints); d=mean(ints); margin=t.ppf(.975,n-1)*stdev(ints)/n**.5
print(f'means: variant {mean(changes[0]):+.4f}, WT {mean(changes[1]):+.4f}, interaction {d:+.4f}; paired t interval [{d-margin:+.4f},{d+margin:+.4f}]')

s=B['Fig S2C']
print('\nB Fig S2C: separate gene-labeled readout, same oxygen control vs belzutifan')
for r in [2,6,10,14,18,22,26]:
    print(s.cell(r,1).value, *[f'{group(s,r,c,4)} vs {group(s,r+1,c,4)} {ri(m(s,r+1,c,4)/m(s,r,c,4)-1)}' for c in [3,7]])

print('\nExact controls reused across unlabeled or differently labeled blocks (do not assume independence or use as sample IDs):')
for sh,r in [('Figure 1',3),('FIgure 6',7),('Supplement Figure 4',11)]:
    print(sh,r, get(A[sh],r,2))
