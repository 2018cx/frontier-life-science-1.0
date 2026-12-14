import pandas as pd, numpy as np, json
out={}
# structural
c=json.load(open('outputs/contacts_9mgl.json'))
out['struct']={'contacts_4.5A':c['contacts_4.5'],'polar':c['polar']}
# genomic
gw=pd.read_csv('outputs/genomewide_pancancer.csv'); gb=pd.read_csv('outputs/genomewide_breast.csv')
p=gw[gw.gene.str.startswith('PRMT5 ')].iloc[0]; b=gb[gb.gene.str.startswith('PRMT5 ')].iloc[0]
out['prmt5_ranks']={'pan_cancer_beta':float(p.beta_rb1_pan),'pan_t':float(p.t_pan),'pan_padj':float(p.p_adj),'pan_rank':int(p.rank_pan),'pan_ngenes':len(gw),
                    'breast_mean_diff':float(b.mean_diff_breast),'breast_cohend':float(b.cohend_breast),'breast_mw_p':float(b.mw_p),'breast_rank':int(b.rank_breast)}
json.dump(out, open('outputs/key_numbers.json','w'), indent=1)
print(json.dumps(out['prmt5_ranks'], indent=1))
