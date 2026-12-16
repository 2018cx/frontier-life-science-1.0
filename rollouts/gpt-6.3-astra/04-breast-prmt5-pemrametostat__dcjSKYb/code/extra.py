exec(open('start.py').read().split('urls=')[0]);urls={'valid.gz':'https://files.rcsb.org/pub/pdb/validation_reports/mg/9mgl/9mgl_validation.xml.gz','sf.cif':'https://files.rcsb.org/download/9MGL-sf.cif','density.ccp4':'https://www.ebi.ac.uk/pdbe/coordinates/files/9mgl.ccp4','ccd':'https://files.rcsb.org/ligands/download/A1BLM.cif'}
urls.update({str(k)+'_api':'https://api.figshare.com/v2/file/download/'+str(k) for k in [46489771,46486231,46488025,46500445,46489624]})
with cf.ThreadPoolExecutor(10) as ex:list(ex.map(get,urls.items()))
