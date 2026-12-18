import gemmi,json,numpy as np
from pathlib import Path
root=Path(__file__).resolve().parent
st=gemmi.read_structure(str(root/'7W80.pdb'));st.setup_entities()
#include ligand, waters, ions, selected pocket residues: annotation only, not independent measurement
points=[]
for chain in st[0]:
 for res in chain:
  reason=None
  if res.name=='72Q': reason='ligand'
  elif res.name=='HOH': reason='water'
  else:
   pos=np.array([239,240,241,242,243,244,245,246,247,248,249,250,251,252,253,254,255,256,257,258,259,260,261,262,263,264,265,266,267,268,269,270,271,272,273,274,275,276,277,278,279,280,281,282,283,284,285,286,287,288,289,290,291,292,293,294,295,296,297,298,299,300,301,302,303,304,305,306,307,308,309,310,311,312,313,314,315,316,317,318,319,320,321,322,323,324,325,326,327,328,329,330,331,332,333,334,335,336,337,338,339,340,341,342,343,344,345,346,347,348])
   if chain.name=='B' and res.seqid.num in pos:reason='PASB'
  if not reason:continue
  ligand_gem=next(r for c in st[0] for r in c if r.name=='72Q')
  close=any((a.pos-b.pos).length()<6 for a in res for b in ligand_gem) if reason!='ligand' else True
  if not close:continue
  for a in res:
   points.append({'sample':reason,'chain':chain.name,'residue':res.name,'position':str(res.seqid),'atom':a.name,'fractional':st.cell.fractionalize(a.pos)})
result={}
for label,filename in [('2Fo-Fc','7w80_map.ccp4'),('Fo-Fc','7w80_diff.ccp4')]:
 m=gemmi.read_ccp4_map(str(root/filename));m.setup(0.0)
 result[label]={'map_raw_mean':float(np.mean(m.grid)),'map_raw_sd':float(np.std(m.grid)),'samples':{}}
 for sample in ['ligand','PASB','water']:
  vals=np.array([m.grid.interpolate_value(p['fractional']) for p in points if p['sample']==sample])
  rec={'n':len(vals),'min':float(np.min(vals)),'median':float(np.median(vals)),'mean':float(np.mean(vals)),'max':float(np.max(vals)),'n_gt_mean_plus_sd':int((vals>np.mean(m.grid)+np.std(m.grid)).sum()),'values':vals.tolist()}
  result[label]['samples'][sample]=rec
  print(label,sample,{k:v for k,v in rec.items() if k!='values'})
(root/'map_density_by_sample.json').write_text(json.dumps(result,indent=2))
