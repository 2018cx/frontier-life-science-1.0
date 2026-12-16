import requests,json,concurrent.futures,pathlib,re
D=pathlib.Path('/app/data')
seq=requests.get('https://rest.uniprot.org/uniprotkb/Q9UKE5.fasta').text.splitlines(); seq=''.join(seq[1:])[:320]
smiles='CC(C)N1C=NC(=C1C2=NC=C(N2)C(=O)NC3=CC=C(C=C3)N4CCN(CC4)C)C5=CC=C(C=C5)F'
def rcsb(service,p,typ):
 return ('https://search.rcsb.org/rcsbsearch/v2/query',{'json':json.dumps({'query':{'type':'terminal','service':service,'parameters':p},'return_type':typ,'request_options':{'paginate':{'start':0,'rows':200}}})})
urls={'pdb_exact':rcsb('chemical',{'value':smiles,'type':'descriptor','descriptor_type':'SMILES','match_type':'graph-exact'},'mol_definition'), 'pdb_similar':rcsb('chemical',{'value':smiles,'type':'descriptor','descriptor_type':'SMILES','match_type':'fingerprint-similarity','similarity_cutoff':0.7},'mol_definition'),'pdb_tnik':rcsb('sequence',{'value':seq,'sequence_type':'protein','evalue_cutoff':1e-10,'identity_cutoff':0.95},'polymer_entity'),'pubchem_assays':('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/164938183/assaysummary/CSV',{}), 'pubchem_aliases':('https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/164938183/synonyms/JSON',{})}
for n,q in {'fibro_tgf':'("pulmonary fibroblasts" OR "lung fibroblasts") AND (TGFB1 OR TGF-beta) AND "Homo sapiens"[Organism] AND gse[ETYP]','tnik':'TNIK AND (fibroblasts OR lung) AND "Homo sapiens"[Organism] AND gse[ETYP]','rentosertib':'(rentosertib OR ISM001-055 OR INS018-055) AND gse[ETYP]'}.items():
 urls[n]=('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi',{'db':'gds','term':q,'retmode':'json','retmax':50})
def f(kv):
 k,(url,p)=kv
 try:
  r=requests.get(url,params=p,timeout=23);(D/(k+'.txt')).write_text(r.text)
  if k.startswith('pdb') and r.ok and r.text:
   j=r.json(); print(k,r.status_code,j.get('total_count'),[(e['identifier'],e['score']) for e in j.get('result_set',[])],flush=True)
  elif k in ['fibro_tgf','tnik','rentosertib'] and r.ok:
   ids=r.json()['esearchresult']['idlist']; print(k,ids,flush=True)
   if ids:
    a=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'gds','id':','.join(ids),'retmode':'json'},timeout=25).json()['result']; (D/(k+'_summary.json')).write_text(json.dumps(a)); print(k,[(a[i].get('accession'),a[i].get('title')) for i in ids],flush=True)
  else: print(k,r.status_code,r.text[:1800],flush=True)
 except Exception as e: print(k,e,flush=True)
list(concurrent.futures.ThreadPoolExecutor().map(f,urls.items()))
