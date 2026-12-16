import xml.etree.ElementTree as et,numpy as np,re
from scipy.optimize import curve_fit
s=open('wang.jnb','rb').read().decode('latin1');print(sorted(set(re.findall('Fraction (?:Current )?Blocked|1.2 Nifed vs 1.2 mean|Nifed uM vs 1.3 Mean|Nifedipine.{0,12}',s))))
def hill(x,k,n,m=1): return m/(1+10**((k-x)*n))
for t in et.parse('wang.pzfx').findall('.//{*}Table')[:6]:
 x,y=[np.array([float(d.text) for d in t.findall('.//{*}'+col+'/{*}Subcolumn/{*}d')]) for col in ['XColumn','YColumn']];print(t[0].text,x,y)
 for f,p0 in [(hill,[-7,1,.9]),(lambda x,k,n:hill(x,k,n),[-7,1])]:
  fit=lambda a,b:curve_fit(f,a,b,p0=p0,bounds=([-12,.1,0][:len(p0)],[-2,5,1][:len(p0)]),maxfev=5000)[0];p=fit(x,y);loo=[10**(fit(np.delete(x,i),np.delete(y,i))[0]+9) for i in range(len(x))];print(p,'mid nM',10**(p[0]+9),'LOO',min(loo),max(loo),'rmse',np.mean((f(x,*p)-y)**2)**.5)
