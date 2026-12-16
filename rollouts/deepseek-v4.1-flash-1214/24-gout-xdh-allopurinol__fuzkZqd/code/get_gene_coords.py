import sys,requests,json;sys.path.insert(0,'/app/analysis');import net_tools;net_tools.arm()
genes=['SLC2A9','SLC22A12','ABCG2','SLC22A11','SLC17A1','PDZK1','IL1RN']
out=[]
for g in genes:
 r=requests.get('https://rest.ensembl.org/lookup/symbol/homo_sapiens/'+g,params={'content-type':'application/json'},timeout=30);r.raise_for_status();j=r.json();x={'symbol':j['display_name'],'gene_id':j['id'],'chr':j['seq_region_name'],'start':j['start'],'end':j['end']};out.append(x);print(x)
open('/app/data/raw/ensembl_gene_coords.json','w').write(json.dumps(out,indent=2))
