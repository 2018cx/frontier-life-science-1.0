import numpy as np, json
from lxml import etree
from scipy.optimize import least_squares
from scipy.stats import t
path='/app/analysis/raw/Wang_etal_Refits.pzfx'
root=etree.parse(path)
out=[]
for t in root.xpath('//*[local-name()="Table"]')[:11]:
    name=t.xpath('./*[local-name()="Title"]/text()')[0]
    xs=[e.text for e in t.xpath('./*[local-name()="XColumn"]//*[local-name()="d"]')]
    ys=[e.text for e in t.xpath('./*[local-name()="YColumn"]//*[local-name()="d"]')]
    pts=[(float(x),float(y)) for x,y in zip(xs,ys) if x is not None and y is not None]
    x=np.array([p[0] for p in pts]); y=np.array([p[1] for p in pts])
    def pred(par):
        lic,h=par
        return 1/(1+10**(h*(lic-x)))
    fit=least_squares(lambda p:pred(p)-y,[-7.5,1],bounds=([-10,.1],[-1,3]))
    lic,h=fit.x; yp=pred(fit.x); resid=y-yp
    r2=1-np.sum(resid**2)/np.sum((y-y.mean())**2)
    # Approximate standard error from the Gauss-Newton covariance when estimable.
    try:
        cov=np.linalg.inv(fit.jac.T@fit.jac)*(np.sum(resid**2)/(len(x)-2)); se=np.sqrt(np.diag(cov))
    except Exception: se=[np.nan,np.nan]
    initial=[min(0.45,max(-0.15,y.min()-.05)), min(1.15,max(0.65,y.max()+.05)), -7, .8]
    fit4=least_squares(lambda q:(q[0]+(q[1]-q[0])/(1+10**(q[3]*(q[2]-x))))-y,initial,bounds=([-0.2,0.6,-10,0.1],[0.5,1.2,0,4]))
    b4,t4,l4,h4=fit4.x; r24=1-np.sum((b4+(t4-b4)/(1+10**(h4*(l4-x)))-y)**2)/np.sum((y-y.mean())**2)
    out.append({'construct':name,'n':len(x),'log10_IC50_M':lic,'IC50_nM':10**(lic+9),'SE_log10':se[0],'hill':h,'R2':r2,'RMSE_inhibition_fraction':np.sqrt(np.mean(resid**2)),'free_4PL':{'bottom':b4,'top':t4,'IC50_nM':10**(l4+9),'hill':h4,'R2':r24},'observed':pts})
open('/app/analysis/output/nifedipine_curve_fits.json','w').write(json.dumps(out,indent=2))
for z in out: print(f"{z['construct']:<18} n={z['n']} IC50={z['IC50_nM']:.2f} nM (SE log10={z['SE_log10']:.3f}) hill={z['hill']:.2f} R2={z['R2']:.4f} RMSE={z['RMSE_inhibition_fraction']:.3f}")
by={z['construct']:z for z in out}
for a,b in [('Cav1.3','Cav1.2 Nifed'),('Cav1.3 S1100A','Cav1.2 Nifed'),('Cav1.3+','Cav1.2 Nifed'),('Cav1.3+V','Cav1.2 Nifed')]:
 print(a,'/',b,'fixed-endpoint IC50 ratio',by[a]['IC50_nM']/by[b]['IC50_nM'],'free-4PL ratio',by[a]['free_4PL']['IC50_nM']/by[b]['free_4PL']['IC50_nM'])
for z in out:
 q=z['free_4PL']; print('4PL',z['construct'],round(q['IC50_nM'],2),'nM R2',round(q['R2'],4))
