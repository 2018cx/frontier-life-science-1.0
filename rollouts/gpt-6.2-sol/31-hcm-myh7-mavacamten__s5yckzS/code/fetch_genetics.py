from pathlib import Path
import requests,gzip, concurrent.futures
D=Path('/app/data/raw'); U='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
urls={'ensembl_transcript.json':'https://rest.ensembl.org/lookup/id/ENST00000355349?expand=1&content-type=application/json', 'ensembl_cds.fasta':'https://rest.ensembl.org/sequence/id/ENST00000355349?type=cds&content-type=text/x-fasta','ensembl_region.fasta':'https://rest.ensembl.org/sequence/region/human/14:23412732..23436137:1?content-type=text/x-fasta','example_vcvs.xml.gz':U+'efetch.fcgi?db=clinvar&id=14087,14089,14104,14098,43088&is_variationid=true&rettype=vcv&retmode=xml'}
def get(a):
 f,u=a; r=requests.get(u,timeout=60);r.raise_for_status();(D/f).write_bytes(gzip.compress(r.content) if f.endswith('.gz') else r.content);print(f,len(r.content),r.content[:100],flush=True)
with concurrent.futures.ThreadPoolExecutor() as e:list(e.map(get,urls.items()))
