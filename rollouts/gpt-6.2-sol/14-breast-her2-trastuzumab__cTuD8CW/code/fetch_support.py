"""Fetch ancillary inputs used by the report, preserving the analysis filenames."""
from fetch import A, fetch
from concurrent.futures import ThreadPoolExecutor
geo='https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?'
ftp='https://ftp.ncbi.nlm.nih.gov/geo/series/'
rcsb='https://files.rcsb.org/'
urls={
 'GSE50948_samples.soft':geo+'acc=GSE50948&targ=gsm&form=text&view=brief',
 'GSE114082.extra':geo+'acc=GSE114082&targ=gsm&form=text&view=brief',
 'window.gz':ftp+'GSE114nnn/GSE114082/matrix/GSE114082_series_matrix.txt.gz',
 'GPL14951.txt':geo+'acc=GPL14951&targ=self&form=text&view=full',
 'GPL570_family.soft.gz':'https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/soft/GPL570_family.soft.gz',
 'rppa.download':'https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/brca_tcga_pan_can_atlas_2018/data_rppa.txt',
 'ensembl.download':'https://rest.ensembl.org/lookup/symbol/homo_sapiens/ERBB2?content-type=application/json',
 'BT474_counts.csv.gz':ftp+'GSE121nnn/GSE121105/suppl/GSE121105_geneCount.csv.gz',
 'GSE121105_samples.soft':geo+'acc=GSE121105&targ=gsm&form=text&view=brief',
 'val.extra':rcsb+'pub/pdb/validation_reports/n8/1n8z/1n8z_validation.xml.gz',
 'emd_18188.map.gz':rcsb+'pub/emdb/structures/EMD-18188/map/emd_18188.map.gz',
 **{f'{k}.cif':rcsb+f'download/{k}.cif' for k in ('1N8Z','6OGE','8Q6J')},
 'rna1.extra':'https://api.figshare.com/v2/articles/6025238',
}
if __name__=='__main__':
 with ThreadPoolExecutor(max_workers=10) as e:list(e.map(fetch,urls.items()))
 with (A/"GPL14951.txt").open() as f, (A/"GPL14951_probes.tsv").open("w") as o:
  for line in f:
   r=line.split("\t");
   if len(r)>11 and (r[0]=="ID" or r[11] in ("ERBB2","ERBB3","MKI67")):o.write(line)
