import sys,requests,json,pathlib;sys.path.insert(0,'/app/analysis');import net_tools;net_tools.arm()
s=requests.Session();out=pathlib.Path('/app/data/raw')
gid='ENSG00000158125.9'
for tissue in ['Liver','Whole_Blood','Kidney_Cortex','Small_Intestine_Terminal_Ileum']:
 arr=[];page=0
 while True:
  params={'gencodeId':gid,'datasetId':'gtex_v8','tissueSiteDetailId':tissue,'itemsPerPage':1000,'page':page}
  r=s.get('https://gtexportal.org/api/v2/association/singleTissueEqtl',params=params,timeout=120);r.raise_for_status();j=r.json();arr+=j['data']
  info=j['paging_info'];print(tissue,page,len(arr),info,flush=True)
  if page+1>=info['numberOfPages']:break
  page+=1
 (out/f'gtex_v8_XDH_eqtl_{tissue}.json').write_text(json.dumps(arr))
