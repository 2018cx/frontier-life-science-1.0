#!/usr/bin/env python3
import json,gzip,os,statistics,math,re,glob
from collections import Counter,defaultdict
from rdkit import Chem
from rdkit.Chem import Descriptors,rdMolDescriptors,rdFMCS
from scipy.stats import norm
os.makedirs('/app/analysis/tables',exist_ok=True)
out={}
# GTEx expression
med=json.load(open('/app/data/raw/gtex_acly_median.json'))
out['gtex']={'n_tissues':len(med),'median_all':statistics.median(r['median'] for r in med),
 'Artery_Aorta':next(r['median'] for r in med if r['tissueSiteDetailId']=='Artery_Aorta'),
 'Artery_Coronary':next(r['median'] for r in med if r['tissueSiteDetailId']=='Artery_Coronary'),
 'Artery_Tibial':next(r['median'] for r in med if r['tissueSiteDetailId']=='Artery_Tibial'),
 'Liver':next(r['median'] for r in med if r['tissueSiteDetailId']=='Liver'),
 'Muscle_Skeletal':next(r['median'] for r in med if r['tissueSiteDetailId']=='Muscle_Skeletal'),
 'Heart_Left_Ventricle':next(r['median'] for r in med if r['tissueSiteDetailId']=='Heart_Left_Ventricle'),
 'Whole_Blood':next(r['median'] for r in med if r['tissueSiteDetailId']=='Whole_Blood'),
 'Cells_Cultured_fibroblasts':next(r['median'] for r in med if r['tissueSiteDetailId']=='Cells_Cultured_fibroblasts')}
# raw Artery Coronary ACLY body eQTL
rows=[]
with open('/app/data/raw/gtex_artery_coronary_acly.tsv') as f:
 h=f.readline().rstrip().split('\t')
 for l in f: rows.append(dict(zip(h,l.rstrip().split('\t'))))
out['raw_acly_eqtl_artery_coronary']={'n_variants':len(rows),'min_p':min(float(x['pvalue']) for x in rows),'p_lt_0.05':sum(float(x['pvalue'])<0.05 for x in rows),'N':rows[0]['an'],'median_tpm':float(rows[0]['median_tpm'])}
# GTEx API eQTL
eq=json.load(open('/app/data/raw/gtex_acly_singleTissueEqtl.json')); by=defaultdict(list)
for x in eq:by[x['tissueSiteDetailId']].append(x)
out['gtex_api_eqtl']={'n_records':len(eq),'n_tissues':len(by),'min_p':min(x['pValue'] for x in eq)}
out['gtex_api_eqtl']['top_by_tissue']={}
for t in ['Thyroid','Artery_Tibial','Cells_Cultured_fibroblasts','Artery_Coronary','Heart_Left_Ventricle']:
 a=sorted(by.get(t,[]),key=lambda z:z['pValue']);
 if a: out['gtex_api_eqtl']['top_by_tissue'][t]={'n':len(a),'snp':a[0]['snpId'],'p':a[0]['pValue'],'nes':a[0]['nes']}
for t in ['Liver','Whole_Blood']:
 out['gtex_api_eqtl']['top_by_tissue'][t]={'n':len(by.get(t,[]))}
# LDL GWAS
g={}
with open('/app/data/raw/gwas/GCST90018961_acly_region.tsv') as f:
 h=f.readline().rstrip().split('\t')
 for l in f:
  d=dict(zip(h,l.rstrip().split('\t')));g[d['rsid']]=d
ov=set(g)&{x['snpId'] for x in eq}
out['ldl_gcst90018961_region']={'rows':len(g),'min_p':min(float(x['p_value']) for x in g.values()),'p_lt_5e-8':sum(float(x['p_value'])<5e-8 for x in g.values()),'eqtl_rsid_overlap':len(ov),'top_overlap':[]}
for rs in sorted(ov,key=lambda z:float(g[z]['p_value']))[:10]:
 x=g[rs]; b=min([z for z in eq if z['snpId']==rs],key=lambda z:z['pValue'])
 out['ldl_gcst90018961_region']['top_overlap'].append({'rsid':rs,'pos':x['base_pair_location'],'ldl_beta':float(x['beta']),'ldl_p':float(x['p_value']),'best_tissue':b['tissueSiteDetailId'],'eqtl_p':b['pValue'],'nes':b['nes']})
# exploratory cis-eQTL MR (4 independent artery tibial variants)
instr=[('rs12948100',-0.142725,0.02798847155638033,-0.0075,0.0029),('rs193120793',-0.32208,0.0765663432534125,0.0012,0.0087),('rs146790174',-0.32208,0.0765663432534125,0.0020,0.0087),('rs138158621',-0.32208,0.0765663432534125,-0.0002,0.0086)]
# IVW using approximate eQTL SE from API p-value (or values printed) and delta method
w=[]; num=den=0
for rs,bx,sex,by,sey in instr:
 wi=1/(sey**2/bx**2+(by**2*sex**2/bx**4)); w.append(wi); num+=wi*bx*by; den+=wi*bx*bx
est=num/den; se=math.sqrt(1/den)
out['exploratory_eqtl_mr']={'n_iv':len(instr),'beta_LDL_per_1_NES_sd':est,'se':se,'z':est/se,'p':2*norm.sf(abs(est/se)),'F':[b*b/s**2 for rs,b,s,y,sy in instr]}
# CAD GRCh37 region check; file metadata says GRCh38 but strong signals align with GRCh37 coordinates. Document direct observed counts being assembly-agnostic
cad=[]
with gzip.open('/app/data/raw/gwas/GCST90081466.tsv.gz','rt') as f:
 h=f.readline().rstrip().split('\t')
 for l in f:
  d=dict(zip(h,l.rstrip().split('\t')))
  try:
   if d.get('chromosome')=='17' and 40020000<=int(d['base_pair_location'])<=40090000: cad.append(d)
  except: pass
out['cad_gcst90081466_grch37_acly_window']={'rows':len(cad),'min_p':min(float(x['p_value']) for x in cad),'p_lt_0.05':sum(float(x['p_value'])<.05 for x in cad),'p_lt_5e-8':sum(float(x['p_value'])<5e-8 for x in cad),'note':'metadata labels file GRCh38, but regional anchor signals are at GRCh37 coordinates'}
# structural coverage
acly=[]; bem=[]
for p in glob.glob('/app/data/raw/pdb/*.json'):
 d=json.load(open(p)); xid=os.path.basename(p)[:-5]; title=d.get('struct',{}).get('title',''); e=d.get('rcsb_entry_info',{})
 if 'ATP CITRATE LYASE' in title.upper() or 'ACLY' in title.upper():
  acly.append({'id':xid,'method':e.get('experimental_method'),'resolution':e.get('resolution_combined')})
 if 'bempedoic' in title.lower(): bem.append({'id':xid,'method':e.get('experimental_method'),'resolution':e.get('resolution_combined'),'title':title})
res=[r for x in acly if x.get('resolution') for r in x['resolution']]
out['pdb']={'acly_n':len(acly),'acly_xray':sum(x['method']=='X-ray' for x in acly),'acly_em':sum(x['method']=='EM' and x['id'] in [y['id'] for y in acly] for x in acly),'resolution_range':[min(res),max(res)],'bempedoic_entries':bem,'bempedoic_in_acly_pdb':False}
# chemical descriptors and MCS
b=Chem.MolFromMolFile('/app/data/raw/bempedoic_acid_3d.sdf',removeHs=False); bh=Chem.RemoveHs(b)
props=json.load(open('/app/data/raw/etc1002_coa_props.json'))['PropertyTable']['Properties'][0]
s=Chem.MolFromSmiles(props.get('IsomericSMILES') or props['SMILES'])
cit=Chem.MolFromSmiles('C(C(=O)O)C(CC(=O)O)(C(=O)O)O')
coa=Chem.MolFromSmiles('SCCNC(=O)CCNC(=O)C(O)(C(C)(C)COP(=O)(O)OP(=O)(O)OCC1C(C(C(O1)N2C=NC3=C(N=CN=C32)N)O)OP(=O)(O)O)O')
def mcs(a,b):
 m=rdFMCS.FindMCS([a,b],timeout=60);return {'atoms':m.numAtoms,'bonds':m.numBonds,'smarts':m.smartsString}
out['chemistry']={'bempedoic_heavy_atoms':bh.GetNumAtoms(),'bempedoic_MW':Descriptors.MolWt(b),'bempedoic_rotbonds':rdMolDescriptors.CalcNumRotatableBonds(b),'bempedoic_TPSA':rdMolDescriptors.CalcTPSA(b),'bempedoic_HBD':rdMolDescriptors.CalcNumHBD(b),'bempedoic_HBA':rdMolDescriptors.CalcNumHBA(b),'ETC1002_CoA_heavy_atoms':s.GetNumAtoms(),'ETC1002_CoA_MW':Descriptors.MolWt(s),'mcs_bemp_etc_coa':mcs(bh,s),'mcs_bemp_citrate':mcs(bh,cit),'mcs_bemp_coa':mcs(bh,coa)}
# PubChem assay summary
ass=json.load(open('/app/data/raw/pubchem_assaysummary.txt'))['Table']; cols=ass['Columns']['Column']; ar=[dict(zip(cols,r['Cell'])) for r in ass['Row']]
out['pubchem_assay_summary']={'rows':len(ar),'acly_rows':sum(d.get('Target Accession') in ('P53396','P53396.1') or 'ACLY' in d.get('Assay Name','').upper() for d in ar),'outcomes':dict(Counter(d.get('Activity Outcome') for d in ar))}
# ClinVar all
cv=json.load(open('/app/data/raw/clinvar_acly_all_summary.json'))
out['clinvar']={'records':len(cv),'classification':dict(Counter((v.get('germline_classification') or {}).get('description','') or 'unclassified' for v in cv)),'traits':dict(Counter(t.get('trait_name','') for v in cv for t in ((v.get('germline_classification') or {}).get('trait_set') or [])))}
# gnomAD constraint
lines=gzip.decompress(open('/app/data/raw/gnomad_v2_constraint.bgz','rb').read()).decode().splitlines(); gh=lines[0].split('\t')
for l in lines[1:]:
 d=dict(zip(gh,l.split('\t')))
 if d.get('gene')=='ACLY' and d.get('transcript')=='ENST00000352035':
  keys=['pLI','pRec','oe_lof','oe_lof_lower','oe_lof_upper','obs_lof','exp_lof','lof_z','oe_mis','mis_z','oe_syn','syn_z','obs_hom_lof','exp_hom_lof','gene_length','num_coding_exons']
  out['gnomad_v2']={k:(float(d[k]) if d[k] not in ('','NA') else None) for k in keys};break
open('/app/analysis/tables/evidence_summary.json','w').write(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
