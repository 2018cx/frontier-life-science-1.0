from fetch import *
extra={'airway.rda':'https://raw.githubusercontent.com/Bioconductor/airway/master/data/airway.RData','airway2.rda':'https://raw.githubusercontent.com/Bioconductor/airway/devel/data/airway.RData','airway3.rda':'https://raw.githubusercontent.com/mikelove/airway/master/data/airway.RData','airway4.rda':'https://raw.githubusercontent.com/Bioconductor/airway/RELEASE_3_20/data/airway.RData','counts':'https://raw.githubusercontent.com/bioboot/bggn213_W19/master/class14/airway_scaledcounts.csv','design':'https://raw.githubusercontent.com/bioboot/bggn213_W19/master/class14/airway_metadata.csv','mcqdoc':'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/2009/DataFiles/MCQ_F.htm','68H.sdf':'https://files.rcsb.org/ligands/download/68H_ideal.sdf','sal.sdf':'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/2083/SDF','airway.tar.gz':'https://bioconductor.org/packages/3.20/data/experiment/src/contrib/airway_1.26.0.tar.gz'}
for year,code in [(2007,'E'),(2011,'G')]:
 for prefix,key in [('SPX','spirometry'),('MCQ','asthma')]:
  for ext in ('htm','xpt'):extra[key+code+'.'+ext]=f'https://wwwn.cdc.gov/Nchs/Data/Nhanes/Public/{year}/DataFiles/{prefix}_{code}.{ext}'
if __name__=='__main__':
 with cf.ThreadPoolExecutor(14) as e:
  for r in e.map(fetch,extra.items()):print(r,flush=True)
