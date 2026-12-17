import requests,json
ids=['13417','13421','13423','13426','13438']
for id in ids:
 x=requests.get('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi',params={'db':'clinvar','id':id,'retmode':'json'},timeout=30).json()['result'][id]
 v=x['variation_set'][0]
 print(id,x['title'],'aliases',v.get('aliases'),'protein_change',x.get('protein_change'),'freqs',[(z.get('source'),z.get('value')) for z in v.get('allele_freq_set',[])])
