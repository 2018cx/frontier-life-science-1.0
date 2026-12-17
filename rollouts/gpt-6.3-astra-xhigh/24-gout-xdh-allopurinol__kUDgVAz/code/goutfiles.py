import requests
s=requests.get('https://www.ebi.ac.uk/gwas/api/v2/studies',params={'reportedTrait':'Gout','size':250}).json()['_embedded']['studies'];
for i in s:
 if i['summaryStatistics'] and i['reportedTrait'].lower()=='gout':print(i['accessionId'],i['initialSampleDescription'][:100],str(i['summaryStatistics'])[:145],flush=True)
