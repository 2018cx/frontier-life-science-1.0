import requests,time
base='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
for term in ['rs1805010 OR rs144651842 OR rs1801275','(Q576R OR R576 OR V75 OR I50V OR A82T) AND (IL4R OR asthma)','(IL4RA OR IL4R) AND (STAT6 OR phospho-STAT6) AND (knockout OR dupilumab)']:
 try:
  j=requests.get(base+'esearch.fcgi',params={'db':'gds','term':term,'retmode':'json'},timeout=12).json()['esearchresult']; ids=[x for x in j['idlist'] if x.startswith('200')];print(term,j['count'],ids,flush=True)
  if ids:
   time.sleep(.5); js=requests.get(base+'esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=12).json()['result'];print([(js[i]['accession'],js[i]['title']) for i in js['uids']],flush=True)
 except Exception as e:print(e,flush=True)
