from fetch import *
names=['XDH','SLC2A9','ABCG2','SLC22A12','GCKR','SLC17A1','SLC16A9','PDZK1']
u={'urate':'https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/biomarkers-30880-both_sexes-irnt.tsv.bgz','gout':'https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/finngen_R12_M13_GOUT.gz'}
if __name__=='__main__':
 d={k+'.tbi':url+'.tbi' for k,url in u.items()}
 d.update({'hg19ToHg38.over.chain.gz':'https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz','pep.xlsx':'https://zenodo.org/api/records/19378973/files/Dataset_S1.xlsx/content','flav.json':'https://zenodo.org/api/records/19515840','141.cif':'https://files.rcsb.org/ligands/download/141.cif','ukb_field.html':'https://biobank.ndph.ox.ac.uk/showcase/field.cgi?id=30880'})
 fetch(d)
 for k,url in u.items():
  with requests.get(url,headers={'Range':'bytes=0-65535'},stream=True,timeout=30) as r:print(k,r.status_code,r.headers.get('Content-Range'),next(r.iter_content(30)))
