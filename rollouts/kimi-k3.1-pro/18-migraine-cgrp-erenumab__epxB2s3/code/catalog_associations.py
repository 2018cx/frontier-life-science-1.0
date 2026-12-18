import requests,json,time
RISKS={14966622,14972357}
TARGETS=[('11:14966622','CALCA'),('2:187341946','CALCRL'),('2:187448506','CALCRL')]
allout={}
for acc in ['GCST90102553','GCST003720','GCST002081','GCST90129450','GCST90475837']:
 u=f'https://www.ebi.ac.uk/gwas/rest/api/v2/associations?accession_id={acc}&size=500'
 out=[]
 for page in range(10):
  try:
   r=requests.get(u+f'&page={page}',timeout=75);r.raise_for_status();d=r.json();print(acc,page,d['page'],flush=True)
   arr=d.get('_embedded',{}).get('associations',[]);out.extend(arr)
   if page+1>=d['page']['totalPages']:break
  except Exception as e:
   print(acc,page,e,flush=True);break
 with open('/app/data/raw/'+acc+'_significant_associations.json','w') as f:json.dump(out,f,indent=2)
 allout[acc]=out
 print('count',len(out),'positions_matching_1kb_target',[(a.get('locations'),a.get('mapped_genes'),a.get('snp_allele'),a.get('p_value'),a.get('or_per_copy_num')) for a in out if any(__import__('re').match(r'^(11:14966|11:14967[0-6]|2:187341)',x) for x in a.get('locations',[]))],flush=True)
json.dump(allout,open('/app/data/raw/catalog_significant_rows_migration.json','w'),indent=2)
