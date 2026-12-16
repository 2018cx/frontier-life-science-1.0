import sys;sys.path.insert(0,'/app/analysis');import net
import requests,json
sources={
'GWAS_catalog':'https://www.ebi.ac.uk/gwas/rest/api/associations/search?q=asthma',
'GWAS_variant':'https://www.ebi.ac.uk/gwas/rest/api/singleNucleotidePolymorphisms/search/findByGene?geneName=NOX2',
'Ensembl_xref':'https://rest.ensembl.org/xrefs/symbol/homo_sapiens/NOS2?content-type=application/json',
'DrugBank_open':'https://go.drugbank.com/drugs/DB00394.json',
'DGIdb_graphql':'https://dgidb.org/api/graphql',
'OpenTargets':'https://api.platform.opentargets.org/api/v4/graphql',
'Reactome':'https://reactome.org/ContentService/data/query/P35228',
'Enrichr':'https://maayanlab.cloud/Enrichr/statistics',
}
for k,u in sources.items():
 try:
  r=requests.get(u,timeout=20);print(k,r.status_code,len(r.content),r.text[:200].replace('\n',' '))
 except Exception as e:print(k,type(e).__name__,str(e)[:150])
