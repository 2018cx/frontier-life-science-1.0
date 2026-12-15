import gzip, csv, json
RES='/app/proof/results'
with gzip.open('/app/data/gtex_median.gct.gz','rt') as fh:
    ver=fh.readline(); dims=fh.readline()
    reader=csv.reader(fh,delimiter='\t'); header=next(reader)
    tissues=header[2:]
    genes={}
    for row in reader:
        genes[row[0]]=(row[1],[float(x) for x in row[2:]])
targets={'ENSG00000143627.6':'PKLR','ENSG00000067225.17':'PKM','ENSG00000244734.7':'HBB','ENSG00000111640.15':'GAPDH'}
# ids may have different version suffix; match stripped
def find(stem):
    for gid in genes:
        if gid.split('.')[0]==stem.split('.')[0]: return gid
    return None
out={}
for stem,nm in targets.items():
    gid=find(stem)
    if not gid: print('missing',nm); continue
    name,vals=genes[gid]
    pairs=sorted(zip(tissues,vals),key=lambda x:-x[1])
    out[nm]={'gid':gid,'top10':[(t,round(v,3)) for t,v in pairs[:10]],
             'whole_blood':round(dict(zip(tissues,vals)).get('Whole_Blood',float('nan')),3),
             'liver':round(dict(zip(tissues,vals)).get('Liver',float('nan')),3),
             'spleen':round(dict(zip(tissues,vals)).get('Spleen',float('nan')),3),
             'median_all_tissues':round(sorted(vals)[len(vals)//2],3)}
# PKLR rank across all genes in liver & spleen
gid=find('ENSG00000143627'); _,pklr_vals=genes[gid]; tv=dict(zip(tissues,pklr_vals))
for t in ['Liver','Spleen','Whole_Blood']:
    vals=sorted([v for _,vv in genes.values() for tt,v in zip(tissues,vv) if tt==t],reverse=True)
    rank=1+sum(v>tv[t] for v in vals)
    out.setdefault('PKLR_rank',{})[t]=rank
json.dump(out,open(f'{RES}/gtex.json','w'),indent=1)
print(json.dumps(out,indent=1))
