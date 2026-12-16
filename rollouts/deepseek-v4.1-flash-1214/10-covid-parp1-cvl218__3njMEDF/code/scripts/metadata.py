import sys,requests,re;sys.path.insert(0,'/app/analysis/scripts');import net
for acc in ['GSE147507','GSE152418','GSE157103','GSE152075','GSE145926']:
 r=net.get('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi',params={'acc':acc,'targ':'self','form':'text','view':'brief'})
 open(f'/app/analysis/disease/{acc}_brief.txt','w').write(r.text)
 print('\n'+acc)
 for line in r.text.splitlines():
  if line.startswith(('!Series_title','!Series_overall_design','!Series_summary','!Series_supplementary_file','!Series_relation')):
   print(line[:500])
