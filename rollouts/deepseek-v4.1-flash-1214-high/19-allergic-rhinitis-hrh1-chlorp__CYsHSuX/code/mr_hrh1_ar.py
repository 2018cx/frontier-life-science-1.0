import json,math,pandas as pd
D=json.load(open('/app/analysis/gtex_hrh1_independent_eqtl.json'))['data']
e=[x for x in D if x['snpId']=='rs4684757'][0]
d=pd.read_csv('/app/analysis/finngen_r12_ar_hrh1_region.tsv',sep='\t',names=['chrom','pos','ref','alt','rsid','nearest_gene','p','mlogp','beta','se','af','af_case','af_ctrl'])
y=d[d.rsid==e['snpId']].iloc[0]
# Both records encode the chr3:11080662 T-to-C allele as ref=T, alt=C.
assert e['variantId']=='chr3_11080662_T_C_b38' and y.ref=='T' and y.alt=='C'
theta=float(y.beta)/float(e['nes']); se=float(y.se)/abs(float(e['nes']))
z=theta/se
print('exposure',e)
print('outcome',y.to_dict())
print({'theta':theta,'OR':math.exp(theta),'SE_theta':se,'CI_low':math.exp(theta-1.96*se),'CI_high':math.exp(theta+1.96*se),'z':z,'p_wald':math.erfc(abs(z)/math.sqrt(2))})
