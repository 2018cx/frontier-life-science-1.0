import subprocess,json,urllib.parse
terms=['omeprazole[All Fields]','ATP4A[All Fields]','"gastric proton pump"[All Fields]','H+,K+-ATPase[All Fields]']
out={}
for term in terms:
 u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=structure&term='+urllib.parse.quote(term)+'&retmax=100&retmode=json'
 j=json.loads(subprocess.check_output(['curl','-sS','--max-time','30','--resolve','eutils.ncbi.nlm.nih.gov:443:130.14.29.110',u]))
 out[term]={'count':int(j['esearchresult']['count']),'ids':j['esearchresult']['idlist']}
# Resolve omeprazole hits for audit
ids=out['omeprazole[All Fields]']['ids']
u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=structure&id='+','.join(ids)+'&retmode=json'
j=json.loads(subprocess.check_output(['curl','-sS','--max-time','30','--resolve','eutils.ncbi.nlm.nih.gov:443:130.14.29.110',u]))['result']
out['omeprazole_titles']=[{'pdb':j[k]['pdbacc'],'title':j[k]['pdbdescr']} for k in j['uids']]
json.dump(out,open('/app/analysis/structure_search_results.json','w'),indent=2)
print(json.dumps(out,indent=2))
