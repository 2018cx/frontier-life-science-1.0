import hashlib,json,os
files=[
'/app/data/drug/pemrametostat_90241742_3d.sdf',
'/app/data/structure/9MGL.cif','/app/data/structure/9MGL-sf.cif','/app/data/structure/5FA5.cif','/app/data/structure/4GQB.cif',
'/app/data/depmap/CRISPRGeneEffect.csv','/app/data/depmap/AvanaRawReadcounts.csv','/app/data/depmap/OmicsExpressionProteinCodingGenesTPMLogp1.csv',
'/app/data/depmap/OmicsSomaticMutationsMatrixDamaging.csv','/app/data/depmap/OmicsAbsoluteCNSegmentsProfile.csv','/app/data/depmap/Model.csv',
'/app/data/prism/Extended_Primary_Data_Matrix.csv','/app/data/prism/Repurposing_Public_24Q2_LFC.csv',
'/app/data/geo/GSE236498/GSE236498_RAW.tar','/app/data/geo/GSE236499/GSE236499_RAW.tar',
'/app/data/geo/GSE236497/GSE236497_diff_ir_Pem500nM-Pem0nM.tsv.gz']
out={}
for p in files:
 h=hashlib.md5()
 with open(p,'rb') as f:
  for c in iter(lambda:f.read(1<<20),b''):h.update(c)
 out[p]={'bytes':os.path.getsize(p),'md5':h.hexdigest()}
json.dump(out,open('/app/analysis/results/data_manifest.json','w'),indent=2)
print(json.dumps(out,indent=2))
