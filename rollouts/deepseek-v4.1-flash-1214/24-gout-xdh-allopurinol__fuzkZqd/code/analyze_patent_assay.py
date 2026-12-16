import re,html
h=open('/app/data/raw/patent_US10093631B2.html',encoding='utf8').read();t=html.unescape(re.sub('<[^>]+>',' ',h));t=re.sub(r'\s+',' ',t)
for needle in ['standard fluorescence-based assay','Allopurinol >300 3.5','allopurinol has an IC50 for XO']:
 i=t.find(needle);print('\n',needle, i);print(t[max(0,i-200):i+650])
