import json,re,urllib.parse,collections
from get import genes,batch
url='https://clinicaltables.nlm.nih.gov/api/variants/v4/search?terms={}&count=500&offset={}&df=GeneSymbol,PhenotypeList,ClinicalSignificance,VariationID,Name,ReviewStatus'
batch({'cl_'+g+'_0':url.format(g,0) for g in genes})
def page(g,i):return json.load(open('cl_'+g+'_'+str(i)))
print(page('SERPING1',0)[3][:2]);print([(g,page(g,0)[0]) for g in genes])
panel='SERPING1 KLKB1 F12 KNG1 PLG F11 F10 F9 F7 PROC KLK1'.split()
batch({'cl_'+g+'_'+str(i):url.format(g,i) for g in panel for i in range(500,page(g,0)[0],500)})
f=open('hae.tsv','w')
for g in panel:
 a={r[3]:r for i in range(0,page(g,0)[0],500) for r in page(g,i)[3] if r[0]==g};b=[r for r in a.values() if re.search('angioedema|angioneurotic edema',r[1],re.I)];p=[r for r in b if r[2].lower() in ['pathogenic','likely pathogenic','pathogenic/likely pathogenic']];print(g,len(a),len(b),len(p),sum('criteria provided' in r[5] and 'no assertion' not in r[5] for r in p),sum('fs)' in r[4] for r in p));
 for r in b:print(*r,sep='\t',file=f)
 for r in p:
  if g!='SERPING1' or 'Arg466' in r[4]:print(r[3],r[4],r[1][:65],r[2])
 strict=[r for r in p if all(re.search('angioedema|angioneurotic edema',t,re.I) for t in re.split('[;|]',r[1]))];print('strict',g,len(strict),sum('fs)' in r[4] for r in strict),[r[3] for r in strict if g!='SERPING1']);
 if g=='KLKB1':print('KLKB1 positive control',[(r[3],r[1][:80]) for r in a.values() if 'pathogenic' in r[2].lower() and 'kallikrein' in r[1].lower()][:4])
