from find import *
ids=['211726','147333','261706','207085','207084','197289','207083','58663']
def path(i):return 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE'+i[:-3]+'nnn/GSE'+i+'/'
if __name__=='__main__':
 d={i:path(i)+'suppl/' for i in ids};d.update({x['pdb_id']+'.pdb':'https://files.rcsb.org/download/'+x['pdb_id'].upper()+'.pdb' for x in json.load(open('pdb'))['P35367']});d['pk']='https://clinicaltrials.gov/api/v2/studies?query.term=chlorphenamine&filter.advanced=AREA%5BHasResults%5DYES&pageSize=100'
 for k,v in batch(d).items():
  if k in ids:print(k,B(v,'html.parser').text.strip()[:1200]);
  if '.pdb' in k:print(k,[x[:74] for x in v.decode().splitlines() if x.startswith('HETNAM')][:10])
