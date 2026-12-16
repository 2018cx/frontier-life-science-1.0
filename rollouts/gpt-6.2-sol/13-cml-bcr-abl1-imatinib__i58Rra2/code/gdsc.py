import pathlib,struct,zlib,re,html
import pandas as pd,numpy as np
from scipy.stats import mannwhitneyu
p=pathlib.Path('analysis/raw'); src=p/'GDSC1_fitted_dose_response_27Oct23.xlsx';
if not src.exists(): src=src.with_suffix('.xlsx.prefix')
with src.open('rb') as r:
 while (h:=r.read(30)).startswith(b'PK\x03\x04'):
  _,v,fl,cp,dt,tm,crc,cl,ol,n,e=struct.unpack('<IHHHHHIIIHH',h); name=r.read(n);r.seek(e,1)
  if b'worksheets/sheet1' in name:
   dd=zlib.decompressobj(-15); s=dd.decompress(r.read(cl));break
  r.seek(cl,1)
print('worksheet complete?',dd.eof,len(s),ol)
pat=rb'<c\s+[^>]*>(.*?)</c>'; vals=lambda row:[html.unescape(re.sub(rb'<[^>]+>',b'',v).decode()) for v in re.findall(pat,row,re.DOTALL)]; head=vals(s[s.index(b'<row '):s.index(b'</row>')]); print(head); ix=list(re.finditer(rb'>[Ii]matinib<',s)); assert ix; bounds=[(s.rfind(b'<row ',0,m.start()),s.index(b'</row>',m.end())+6) for m in ix]; select=[vals(s[a:b]) for a,b in bounds]; assert all(b==c for (_,b),(c,_) in zip(bounds,bounds[1:])); a=bounds[0][0]; b=bounds[-1][1]; prior=vals(s[s.rfind(b'<row ',0,a):a]); next_=vals(s[b:s.index(b'</row>',b)]); print('contiguous drug block rows and adjacent drug IDs',len(select),prior[6:8],next_[6:8]); assert prior[6]!='34' and next_[6]!='34'; print('rows',len(select),set(len(i) for i in select)); sel=pd.DataFrame(select,columns=head)[['CELL_LINE_NAME','CANCER_TYPE','DRUG_ID','DRUG_NAME','MIN_CONC','MAX_CONC','LN_IC50','AUC']]; print('drugs',sel.groupby(['DRUG_ID','DRUG_NAME']).size()); sel=sel.astype(dict(LN_IC50=float,AUC=float,MIN_CONC=float,MAX_CONC=float)); sel['normname']=sel.CELL_LINE_NAME.str.upper().str.replace(r'[^A-Z0-9]','',regex=True)
f=pd.read_csv(p/'OmicsFusionFiltered.csv'); m=pd.read_csv(p/'Model.csv'); m['normname']=m.CellLineName.str.upper().str.replace(r'[^A-Z0-9]','',regex=True);m=m[m.normname.notna()];m=m[~m.normname.duplicated(keep=False)]; m['fusion']=m.ModelID.isin(f.loc[f.FusionName=='BCR--ABL1','ModelID']);m['has_calls']=m.ModelID.isin(f.ModelID); j=sel.merge(m[['normname','ModelID','PatientID','fusion','has_calls','OncotreeLineage','OncotreeCode']],on='normname'); j=j[j.has_calls & (j.fusion|j.OncotreeCode.ne('CMLBCRABL1'))];j=j.sort_values('ModelID').drop_duplicates('PatientID'); j['group']=np.select([j.fusion&j.OncotreeCode.eq('CMLBCRABL1'),j.fusion,j.OncotreeLineage.eq('Myeloid'),j.OncotreeLineage.eq('Lymphoid')],['CML+','other fusion+','myeloid no call','lymphoid no call'],default='other no call'); print(j.loc[j.fusion].to_string(index=False));print(j.groupby('group')[['AUC','LN_IC50']].agg(['count','median']).to_string());
for col in ['AUC','LN_IC50']:
 a=j.loc[j.group.eq('CML+'),col];b=j.loc[j.group.eq('myeloid no call'),col];print(col,'compare',len(a),len(b),mannwhitneyu(a,b,alternative='less',method='exact'), 'median_IC50 ratio' if col=='LN_IC50' else '', np.exp(b.median()-a.median()) if col=='LN_IC50' else '')
print('max tested concentration distribution',j.groupby('group').MAX_CONC.value_counts().to_string());j.to_csv('analysis/tables/GDSC_imatinib_fusion_join.csv',index=False)
