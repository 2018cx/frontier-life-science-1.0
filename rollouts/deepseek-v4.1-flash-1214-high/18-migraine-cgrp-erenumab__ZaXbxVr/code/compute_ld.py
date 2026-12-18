import pysam,pandas as pd,numpy as np,json,re
panel=pd.read_csv('/app/analysis/1kg_panel.tsv',sep='\t')
eur=set(panel[(panel.super_pop=='EUR')&(panel['gender']=='male')]['sample']) if False else set(panel[panel.super_pop=='EUR']['sample'])
# Correct the panel parser explicitly because it has trailing tab columns.
panel=pd.read_csv('/app/analysis/1kg_panel.tsv',sep='\t')
panel=panel.loc[:,~panel.columns.str.contains('^Unnamed')]
eur=set(panel[panel.super_pop=='EUR']['sample'])
targets={'rs1496162':15003073,'rs10766197':14921880,'rs11023379':14929960,'rs11023380':14930058,'rs57113708':14930225,'rs7119706':14932145,'rs12271890':14934686,'rs1553006':14922950,'rs10741658':14924736,'rs10832314':14926414,'rs71867601':14927744,'rs3897907':14927931,'rs952301':14928267,'rs3829220':15097490,'rs3829221':15097592,'rs113392889':15100752,'rs79271658':15102882,'rs7121088':15102917,'rs113269081':15105078,'rs7952414':15105547,'rs112554280':15109709,'rs79706869':15111715,'rs113938850':15111823}
url='http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr11.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz'
v=pysam.VariantFile(url,index_filename='/app/analysis/1kg_chr11.tbi')
samples=list(v.header.samples);keep=[i for i,s in enumerate(samples) if s in eur]
found={}
for rec in v.fetch('11',14918000,15113000):
    hit=[rs for rs,pos in targets.items() if rec.pos==pos]
    if not hit or len(rec.alleles)!=2: continue
    gt=[]
    for sample in rec.samples.values():
        x=sample['GT'];gt.append(sum(a is not None and a > 0 for a in x))
    for rs in hit: found[rs]={'pos':rec.pos,'ref':rec.ref,'alt':rec.alts[0],'vcf_id':rec.id,'g':np.array(gt)[keep]}
# r2/D' from allele dosages
rows=[]
if 'rs1496162' in found:
    x=found['rs1496162']['g'];px=x.mean()/2
    for rs,z in found.items():
        if rs=='rs1496162':continue
        y=z['g'];py=y.mean()/2
        pxy=(x*y).mean()/4;D=pxy-px*py
        den=np.sqrt(px*(1-px)*py*(1-py));r2=D*D/(den*den) if den>0 else np.nan
        Dmax=min(px*(1-py),(1-px)*py) if D>=0 else min(px*py,(1-px)*(1-py))
        dp=D/Dmax if Dmax>0 else np.nan
        rows.append({'rsid':rs,'pos_hg19':z['pos'],'ref':z['ref'],'alt':z['alt'],'n_eur':len(x),'maf':py,'r2_with_rs1496162':r2,'abs_Dprime':abs(dp)})
pd.DataFrame(rows).to_csv('/app/analysis/ld_calca_calcb.tsv',sep='\t',index=False)
print(pd.DataFrame(rows).sort_values('r2_with_rs1496162',ascending=False).to_string(index=False))
print('found',sorted(found),'EUR',len(eur))
