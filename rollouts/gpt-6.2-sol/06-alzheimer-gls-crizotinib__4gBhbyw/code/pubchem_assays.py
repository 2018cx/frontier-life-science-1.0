import concurrent.futures, pathlib, requests,json
P=pathlib.Path('data/raw'); B='https://pubchem.ncbi.nlm.nih.gov/rest/pug/'
def get(k,tail):
 r=requests.get(B+tail,timeout=45); r.raise_for_status();(P/(k+'.json')).write_bytes(r.content);return r.json()
def compound(k,path):return set(get(k,path)['InformationList']['Information'][0]['AID'])
def target(k,path):return set(get(k,path)['IdentifierList']['AID'])
with concurrent.futures.ThreadPoolExecutor() as e:
 c=e.submit(compound,'criz_aids','compound/cid/11626560/aids/JSON'); a=e.submit(target,'gls_aids','assay/target/accession/O94925/aids/JSON'); g=e.submit(target,'gls_gene_aids','assay/target/geneid/2744/aids/JSON'); s=e.submit(get,'telag_identity','compound/name/telaglenastat/property/InChIKey/JSON')
 C,A,G=c.result(),a.result(),g.result();print('crizotinib',len(C),'GLS accession',len(A),'GLS GeneID',len(G),'intersections',sorted(C&A),sorted(C&G)); d=s.result()['PropertyTable']['Properties'][0];print('GLS structural benchmark identity',d);
 T=compound('telag_aids','compound/cid/'+str(d['CID'])+'/aids/JSON');print('benchmark',len(T),'GLS accession intersection',sorted(T&A),'GLS GeneID intersection',sorted(T&G));
