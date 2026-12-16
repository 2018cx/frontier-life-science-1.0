import csv,gzip,json,math
# GTEx median TPM
p='/app/data/raw/gtex_v8_gene_median_tpm.gct.gz'
with gzip.open(p,'rt') as f:
    f.readline(); dims=f.readline(); r=csv.reader(f,delimiter='\t'); header=next(r); tissues=header[2:]
    rows=list(r)
my=[row for row in rows if row[0].split('.')[0]=='ENSG00000092054']
assert len(my)==1
vals={t:float(x) for t,x in zip(tissues,my[0][2:])}
nonmuscle=[v for t,v in vals.items() if t not in ('Heart - Left Ventricle','Heart - Atrial Appendage','Muscle - Skeletal')]
lvv=[float(row[2+tissues.index('Heart - Left Ventricle')]) for row in rows]
rank_lv=1+sum(x>vals['Heart - Left Ventricle'] for x in lvv)
print('GTEx MYH7 LV',vals['Heart - Left Ventricle'],'Atrial',vals['Heart - Atrial Appendage'],'Skeletal',vals['Muscle - Skeletal'],'max_nonmuscle',max(nonmuscle))
print('GTEx LV/nonmuscle',vals['Heart - Left Ventricle']/max(nonmuscle),'LV/skeletal',vals['Heart - Left Ventricle']/vals['Muscle - Skeletal'])
print('GTEx LV rank',rank_lv,'of',len(rows),f'percentile_from_top={rank_lv/len(rows)*100:.2f}%')
print('GTEx top5 tissues',sorted(vals.items(),key=lambda x:-x[1])[:5])

# gnomAD v4.1 constraint
with open('/app/data/raw/gnomad_v4.1_constraint.tsv') as f:
    rr=list(csv.DictReader(f,delimiter='\t'))
canon_all=[x for x in rr if x.get('canonical')=='true' and x.get('mane_select')=='true']
# v4.1 contains equivalent RefSeq and Ensembl MANE rows; keep one per gene.
canon=[]
seen=set()
for x in canon_all:
    if x['gene'] not in seen:
        canon.append(x); seen.add(x['gene'])
def num(x):
    try:return float(x)
    except:return None
my=[x for x in canon if x['gene']=='MYH7'];assert len(my)==1; my=my[0]
for field in ['lof.oe','lof.z_score','mis.oe','mis.z_score','syn.oe','syn.z_score']:
    print('MYH7',field,my[field])
elig=[]
for x in canon:
    oe=num(x.get('mis.oe')); exp=num(x.get('mis.exp')); z=num(x.get('mis.z_score'))
    if oe is not None and exp is not None and exp>=100: elig.append((x,oe,exp,z))
myoe=float(my['mis.oe'])
print('Constraint canonical MANE rows',len(canon),'eligible mis.exp>=100',len(elig))
print('MYH7 mis.oe lower fraction',sum(oe<=myoe for _,oe,_,_ in elig)/len(elig),'percentile (more constrained)')
print('MYH7 mis.z higher fraction',sum((z or -1e9)>=float(my['mis.z_score']) for _,_,_,z in elig)/len(elig))
print('\nSarcomeric/muscle comparison')
for g in ['MYH7','MYBPC3','MYH6','TTN','TNNI3','TNNT2','TPM1','ACTC1','MYL2','MYL3','PLN','DES']:
    x=next((x for x in canon if x['gene']==g),None)
    if x:print(g,x['mis.obs'],x['mis.exp'],x['mis.oe'],x['mis.z_score'],x['lof.oe'],x['lof.z_score'])
