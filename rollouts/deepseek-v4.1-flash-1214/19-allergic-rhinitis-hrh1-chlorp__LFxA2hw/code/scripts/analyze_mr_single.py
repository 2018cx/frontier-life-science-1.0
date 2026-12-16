import json,math
from scipy.stats import norm
# GTEx v8 nerve-tibial HRH1 top cis-eQTL
e=[x for x in json.load(open('/app/analysis/raw/gtex_hrh1_eqtl_v8.json'))['data'] if x['snpId']=='rs4684757' and x['tissueSiteDetailId']=='Nerve_Tibial'][0]
# GCST90476021 harmonized locus row produced by remote tabix query
f=None
for l in open('/app/analysis/raw/gwas_GCST90476021_chr3_11075_11140.tsv'):
 r=l.rstrip().split('\t')
 if r[8]=='rs4684757':f=r
assert f
OR=float(f[4]);cihi=float(f[9]);cilo=float(f[10]);pout=float(f[7]);ea=f[2];oa=f[3]
alt=e['variantId'].split('_')[-2]
assert ea==alt # GTEx NES is for ALT allele
bout=math.log(OR); seout=(math.log(cihi)-math.log(cilo))/(2*1.959963984540054)
bexp=e['nes']; zexp=norm.isf(e['pValue']/2); seexp=abs(bexp)/zexp
ratio=bout/bexp; seratio=abs(ratio)*math.sqrt((seout/bout)**2+(seexp/bexp)**2)
z=ratio/seratio
res={'snp':'rs4684757','locus_hg38':'chr3:11080662','harmonized_effect_allele':alt,
 'exposure':{'source':'GTEx v8 Nerve_Tibial HRH1 cis-eQTL','NES_per_alt':bexp,'SE_from_p':seexp,'p':e['pValue'],'F':(bexp/seexp)**2},
 'outcome':{'source':'GCST90476021 harmonized PheCode 476 AR','OR':OR,'CI95':[cilo,cihi],'logOR':bout,'SE_from_CI95':seout,'p':pout},
 'wald':{'logOR_per_1SD_HRH1_expression':ratio,'SE_delta':seratio,'CI95':[ratio-1.959963984540054*seratio,ratio+1.959963984540054*seratio],'p':2*norm.sf(abs(z)),'OR_per_1SD':math.exp(ratio)}}
json.dump(res,open('/app/analysis/processed/mr_single_rs4684757_hrh1.json','w'),indent=2)
print(json.dumps(res,indent=2))
