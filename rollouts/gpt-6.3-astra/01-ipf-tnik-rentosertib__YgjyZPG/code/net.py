import subprocess,concurrent.futures as c
def test(kv):
 h,ip,path=kv
 a=subprocess.run(['curl','--connect-timeout','6','-sS','--resolve',h+':443:'+ip,'https://'+h+'/'+path,'-w','%{http_code}'],capture_output=True);print(h,ip,a.stdout[:150],a.stderr[:100])
with c.ThreadPoolExecutor(9) as p:list(p.map(test,[('dns.google','8.8.8.8','resolve?name=files.rcsb.org'),('pubchem.ncbi.nlm.nih.gov','130.14.29.110','rest/pug/compound/name/rentosertib/SDF'),('files.rcsb.org','128.6.159.193','download/5D7A.pdb'),('rest.uniprot.org','193.62.193.81','uniprotkb/Q9UKE5.fasta'),('www.ebi.ac.uk','193.62.193.80','pdbe/api/mappings/best_structures/Q9UKE5'),('www.ncbi.nlm.nih.gov','130.14.29.110','geo/query/acc.cgi?acc=GPL570'),('pubchem.ncbi.nlm.nih.gov','130.14.29.101','rest/pug/compound/name/rentosertib/SDF')]))
