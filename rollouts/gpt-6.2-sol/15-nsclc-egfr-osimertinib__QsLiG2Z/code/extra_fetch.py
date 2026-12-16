import requests,concurrent.futures,pathlib
urls={'YY3_ccd.cif':'https://files.rcsb.org/ligands/download/YY3.cif','YY3_ideal.sdf':'https://files.rcsb.org/ligands/download/YY3_ideal.sdf','YY3_pdbe.json':'https://www.ebi.ac.uk/pdbe/api/pdb/compound/in_pdb/YY3','dep_alt_head.txt':'https://api.figshare.com/v2/file/download/51064667','hms_index.html':'https://lincs.hms.harvard.edu/db/datasets/','proteome_PXD005336.json':'https://www.ebi.ac.uk/pride/ws/archive/v2/projects/PXD005336/files','prot_bioplex':'https://proteomicsdb.org/proteomicsdb/logic/api_v2/api.xsodata','lincs_sig':'https://lincs.hms.harvard.edu/db/sm/10124-101/'}
for x in ['4ZAU','6JX0','6JX4','6LUD']:
 urls[x+'_validation.xml.gz']=f'https://files.rcsb.org/pub/pdb/validation_reports/{x[1:3].lower()}/{x.lower()}/{x.lower()}_validation.xml.gz'
def f(q):
 k,u=q
 try:
  a=requests.get(u,timeout=18,stream=k=='dep_alt_head.txt',headers={'Range':'bytes=0-65535'} if k=='dep_alt_head.txt' else {}); print(k,a.status_code,a.headers.get('Content-Length'),flush=True)
  if a.ok:pathlib.Path('data/raw',k).write_bytes(next(a.iter_content(65536)) if k=='dep_alt_head.txt' else a.content)
 except Exception as e:print(k,repr(e),flush=True)
with concurrent.futures.ThreadPoolExecutor() as ex:list(ex.map(f,urls.items()))
