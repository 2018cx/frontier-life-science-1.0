from fetch import *
import re,pymupdf as fitz,numpy as np,pandas as pd
from scipy.stats import fisher_exact,mannwhitneyu
from hashlib import md5
import json
for deposit,file in [(32082786,63950532),(32818529,66056750)]:
    m=json.load(open(get(f'deposit{deposit}.json',f'https://api.figshare.com/v2/articles/{deposit}/files')))[0]
    p=get(f'dataset{file}.pdf',f'https://ndownloader.figshare.com/files/{file}');print(deposit,file,'size and MD5',p.stat().st_size,md5(p.read_bytes()).hexdigest());assert m['id']==file and md5(p.read_bytes()).hexdigest()==m['computed_md5']
# Extract only numerical table cells (ignoring annotations) and their labels from Figshare data files.
P=fitz.open(raw/'dataset63950532.pdf');rows=[]
for page,source in [(6,'B-thal major'),(8,'healthy')]:
    blocks=P[page-1].get_text('blocks');print(page,[b[4].strip() for b in blocks if 'Supplemental Table' in b[4] or '0 hour' in b[4]])
    for b in blocks:
        fields=b[4].strip().splitlines();
        if len(fields)!=6 or not fields[0].strip().endswith('μmol/L'):continue
        dose=float(fields[0].split('μ')[0]);
        for hour,cell in zip([0,2,4,8,12],fields[1:]):
            m=re.match(r'(\d+)±(\d+)',cell.strip())
            if m:val,sd=map(float,m.groups())
            else:print('invalid excluded',page,dose,hour,cell);val=sd=np.nan
            rows.append(dict(source=source,dose=dose,hour=hour,value=val,sd=sd))
a=pd.DataFrame(rows);assert len(a)==70
ref=a[a.dose==0][['source','hour','value']].rename(columns={'value':'control'});a=a.merge(ref,on=['source','hour']);a['pct']=100*(a.value/a.control-1)
print(a.pivot(index=['source','dose'],columns='hour',values='pct').round(2));print('all nonzero conc & time',a[(a.dose>0)&(a.hour>0)].pct.agg(['count','min','max']));print('3uM 2h\n',a[(a.dose==3)&(a.hour==2)].to_string(index=False));a.to_csv(tab/'ex_vivo_ATP.tsv',sep='\t',index=False)
# Extract point centres and axis calibration. No tests assume pairing or independence.
doc=fitz.open(raw/'dataset66056750.pdf');pg=doc[2];ds=pg.get_drawings();words=pg.get_text('words');rr=[]
for name,lo,hi in [('healthy',185,380),('sickle',385,555)]:
    ticks=sorted([(int(w[4]),(w[1]+w[3])/2) for w in words if w[4] in ['0','200','400','600','800'] and w[0]<100 and lo<w[1]<hi]);assert len(ticks)==5
    scale,intercept=np.polyfit(*np.array(ticks).T,1);print(name,'axis',ticks,'y=',scale,intercept)
    for group in ['DMSO','AG-348']:
        w=next(w for w in words if w[4]==group and lo<w[1]<hi and w[0]<260);mid=(w[0]+w[2])/2;pts=[]
        for i,d in enumerate(ds):
            rect=d['rect'];x,y=(rect.tl+rect.br)/2
            if abs(x-mid)<20 and lo<y<hi and 4.8<rect.height<7 and 4.8<rect.width<7 and len(d['items']) in (4,192):
                val=(y-intercept)/scale;pts.append(val);rr.append((name,group,i,x,y,val))
        print(group,'n mean sd',len(pts),np.mean(pts),np.std(pts,ddof=1))
r=pd.DataFrame(rr,columns=['type','group','path','x','y','DPG']);r.to_csv(tab/'ex_vivo_DPG.tsv',sep='\t',index=False);means=r.groupby(['type','group']).DPG.mean().unstack();print('DPG drug minus DMSO',means['AG-348']-means.DMSO)
z=pd.read_csv(tab/'contrasts.tsv',sep='\t');key=['study','time','nM','meanM','sdM','nP','meanP','sdP'];dup=z[z.duplicated(key,keep=False)];print('identical ATP and DPG counts + means + SDs',dup.groupby(['study','analyte']).size());print('pre-dose treatment contrasts (no duplicates)',z[z.time.str.contains('Pre-dose at Week')].groupby('analyte')['diff'].agg(['size','min','max']))
# Test whether missense sites occupy substrate/FBP contacts more than other missense sites. L D499N itself excluded; site distance depends on resolved atoms.
s=pd.read_csv(tab/'observations.tsv',sep='\t');v=pd.read_csv(tab/'pop_coding.tsv',sep='\t');d=pd.read_csv(tab/'site_distances.tsv',sep='\t');cases=set(s.loc[(s.affected=='yes')&(s.csq=='missense'),'res']);pop=set(v.loc[v.csq=='missense','res'])-cases
print('unique missense sites',len(cases),len(pop));print('R532 excluded due to 6NN4 substitution');
for which in ['both','PEP','FBP','WV2']:
    cols=['PEP','FBP'] if which=='both' else [which];x=d[~d.res.isin([532])].dropna(subset=cols).copy();x['sep']=x[cols].min(axis=1)
    for cut in [4,6]:
        mat=[]
        for sites in [cases,pop]:
            u=x[x.res.isin(sites)];mat.append([int((u.sep<=cut).sum()),int((u.sep>cut).sum())]);
        print(which,cut,'contact,other',mat,'Fisher2',fisher_exact(mat))
print('affected cases with indicated PK level',s[(s.affected=='yes')&s.features.str.contains('Reduced red cell pyruvate kinase level',na=False)].shape[0]);print('R510Q and R486W status',pd.crosstab(s.aa,s.affected).loc[['R510Q','R486W']]);print('SCV counts phenotype and affected, by genes',pd.crosstab(s.genes,s.affected)); print('R only positions S2L',s[s.aa=='S2L'][['id','scv','AC','AN','zyg','features']].to_string(index=False))
