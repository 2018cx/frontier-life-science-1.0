import requests, csv, io, json, os
os.makedirs('/app/analysis/output',exist_ok=True)
aids=[395056,481516,481517,481518,481519,481520,481521,606103,606104,1760528,1760529,1906919,1906920,1961697,1961698,1961699,1961724,395059,41488,1137783,1137784,1137786]
rows=[
(1961697,'SUMMARIZED_AC50','ADRB1','human ADRB1 binding/function assay (AID description)'),
(1961698,'SUMMARIZED_AC50','ADRB2','human ADRB2 cell-based agonist'),
(1961699,'SUMMARIZED_AC50','ADRB2','human ADRB2 binding'),
(1961724,'SUMMARIZED_AC50','CHRM3','human CHRM3 binding off-target control'),
(1760528,'EC50','ADRB1','CHO human ADRB1 cAMP AlphaScreen 1h'),
(1760529,'EC50','ADRB2','CHO human ADRB2 cAMP AlphaScreen 1h'),
(481517,'EC50','ADRB2','whole-cell human ADRB2 cAMP'),
(481518,'EC50','ADRB2','whole-cell human ADRB2 intrinsic activity relative to formoterol'),
(606103,'EC50','ADRB2','H292 human ADRB2 cAMP 1h'),
(606104,'EC50','ADRB2','H292 intrinsic activity relative to formoterol'),
(1906919,'EC50','ADRB2','HEK293 ADRB2 cAMP 60min'),
(1906920,'EC50','ADRB1','HEK293 ADRB1 cAMP 60min'),
(395056,'IC50','ADRB2','human recombinant ADRB2 radioligand displacement Sf9'),
(481516,'IC50','ADRB2','human recombinant ADRB2 CHO radioligand displacement'),
(395059,'EC50','ADRB2','guinea pig trachea relaxation carbachol'),
(1137784,'T90','ADRB2','human bronchial rings carbachol relaxation T90'),
]
# Download full assays where needed for cross-compound correlations
for aid in aids:
 p=f'/app/analysis/output/AID{aid}.csv'
 if not os.path.exists(p):
  r=requests.get(f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{aid}/CSV',timeout=90)
  print('download',aid,r.status_code,len(r.content))
  if r.status_code==200: open(p,'wb').write(r.content)
# Print salbutamol CID 2083 rows with parsed fields
out=[]
for aid,kind,target,desc in rows:
 p=f'/app/analysis/output/AID{aid}.csv'
 if not os.path.exists(p): continue
 with open(p,newline='') as f:
  rd=csv.reader(f); hdr=next(rd); units=next(rd); descr=next(rd); runit=next(rd)
  for row in rd:
   if len(row)>2 and row[2]=='2083':
    out.append({'aid':aid,'target':target,'assay':desc,'kind':kind,'header':hdr,'row':row,'unit_row':runit})
    print('\nAID',aid,target,desc)
    print('activity',row[4],'score',row[5])
    print('nonempty fields',[(h,v) for h,v in zip(hdr,row) if v][:25])
with open('/app/analysis/output/salbutamol_assay_rows.json','w') as f: json.dump(out,f,indent=2)
