import csv,json,os,math
os.makedirs('/app/analysis/output',exist_ok=True)
# Re-extract salbutamol CID 2083 endpoint rows from downloaded full PubChem assay CSVs.
sel={
 1760528:'ADRB1_EC50_cAMP_CHO_alphaScreen',1760529:'ADRB2_EC50_cAMP_CHO_alphaScreen',
 1906920:'ADRB1_EC50_cAMP_HEK293',1906919:'ADRB2_EC50_cAMP_HEK293',
 1961697:'ADRB1_summary_AC50_SPD_radioimmuno',1961698:'ADRB2_summary_AC50_SPD_TRF',
 1961699:'ADRB2_summary_AC50_SPD_radioligand',1961724:'CHRM3_summary_AC50_SPD_SPA',
 395056:'ADRB2_IC50_Ki_radioligand_Sf9',481516:'ADRB2_Ki_radioligand_CHO',
 481517:'ADRB2_EC50_cAMP_wholecell',606103:'ADRB2_EC50_cAMP_H292',
 395059:'guinea_pig_trachea_EC50_carbachol',426144:'guinea_pig_trachea_EC50_carbachol_2',426234:'guinea_pig_trachea_EC50_histamine',
 1137783:'guinea_pig_trachea_intrinsic_activity',1137784:'human_bronchial_ring_T90_carbachol'}
rows=[]
for aid,label in sel.items():
 p=f'/app/analysis/output/AID{aid}.csv'
 if not os.path.exists(p): continue
 with open(p,newline='') as f:
  rd=csv.reader(f); hdr=next(rd); next(rd); next(rd); next(rd); next(rd); next(rd)
  for row in rd:
   if len(row)<=2 or row[2]!='2083': continue
   # dynamic column indices
   def col(name):
    try: return row[hdr.index(name)]
    except: return ''
   st=col('Standard Type'); rel=col('Standard Relation'); val=col('Standard Value'); units=col('Standard Units')
   score=col('PUBCHEM_ACTIVITY_SCORE')
   if val or st:
    rows.append({'aid':aid,'label':label,'outcome':row[4],'standard_type':st,'relation':rel,'value':val,'units':units,'score':score})
with open('/app/analysis/output/pubchem_salbutamol_selectivity_table.csv','w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print('rows',len(rows))
for r in rows: print(r)
