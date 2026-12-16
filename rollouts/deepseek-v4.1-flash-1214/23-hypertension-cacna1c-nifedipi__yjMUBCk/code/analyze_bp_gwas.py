import gzip,json,sys,os,math,glob,csv
import numpy as np
from scipy.stats import norm
# GRCh37 coordinates obtained from Ensembl lookup and GTEx independent eQTLs mapped via Ensembl variation.
GENE=(12,2079952,2802108); REGION=(12,GENE[1]-500000,GENE[2]+500000)
# rsid -> (GRCh37 position, GTEx ref, GTEx alt); fetched from Ensembl and the GTEx variantId.
instruments={
 'Artery_Aorta':[('rs1544502',2438810,'G','A')],
 'Artery_Tibial':[('rs2283275',2184560,'C','T'),('rs11062078',2135487,'C','G')],
 'Heart_Atrial_Appendage':[('rs45616033',2761087,'G','A')]
}
g=json.load(open('/app/analysis/data/gtex_indep_Artery_Aorta.json'))['data']
# enrich independent records from all files
meta={}
for f in glob.glob('/app/analysis/data/gtex_indep_*.json'):
 t=f.split('indep_')[1][:-5]
 for x in json.load(open(f)).get('data',[]):
  parts=x['variantId'].rsplit('_',4);ref,alt=parts[2],parts[3]
  meta[(x['snpId'],alt)]={'tissue':t,'p':x['pValue'],'nes':x['nes'],'rank':x['rank'],'variantId':x['variantId']}
path=sys.argv[1]
total=gw=region_n=region_sig=0;lead=None;rows=[]; targets=set()
for q in instruments.values():
 for z in q:targets.add(z[1])
with gzip.open(path,'rt') as f:
 hdr=f.readline().rstrip().split()
 for line in f:
  p=line.rstrip().split();m=p[0].split(':');total+=1
  try:
   pv=float(p[6])
   if pv<5e-8:gw+=1
   if m[0]!='12':continue
   pos=int(m[1]);effect=float(p[4]);se=float(p[5]);a1=p[1].upper();a2=p[2].upper()
   if REGION[1]<=pos<=REGION[2]:
    region_n+=1
    if pv<5e-8:region_sig+=1
    r={'pos':pos,'marker':p[0],'a1':a1,'a2':a2,'beta':effect,'se':se,'p':pv,'freq':p[3],'n':p[7]}
    rows.append(r)
    if lead is None or pv<lead['p']:lead=r
   if pos in targets:
    for tissue,ins in instruments.items():
     for rs,ip,ref,alt in ins:
      if pos==ip and (a1==alt or a2==alt):
       e=meta.get((rs,alt))
       if not e:continue
       sign=1 if a1==alt else -1
       bg=sign*effect;be=e['nes']
       # Wald ratio; first-order ratio SE treats the very strong cis-QTL estimate as exposure.
       mr=bg/be;se_mr=se/abs(be)
       rec={'tissue':tissue,'rs':rs,'pos37':ip,'gwas_a1':a1,'gwas_a2':a2,'gtex_alt':alt,'align':sign,'beta_bp_per_alt':bg,'se_bp':se,'p_bp':pv,'eqtl_nes_per_alt':be,'p_eqtl':e['p'],'rank':e['rank'],'wald_bp_per_nes':mr,'wald_se':se_mr,'ci95':[mr-1.96*se_mr,mr+1.96*se_mr],'wald_p':2*norm.sf(abs(mr/se_mr))}
       rows.append(rec)
  except (ValueError,IndexError):continue
out={'file':path,'total_variants':total,'genomewide_significant_variants':gw,'locus':REGION,'locus_tested':region_n,'locus_significant_variants':region_sig,'lead':lead,'mr':rows}
open('/app/analysis/results/'+os.path.basename(path).replace('_gwas.txt.gz','_analysis.json'),'w').write(json.dumps(out,indent=2))
print(json.dumps({k:v for k,v in out.items() if k!='mr'},indent=2))
print('MR')
for x in rows:
 if 'wald_bp_per_nes' in x:print(json.dumps(x))
