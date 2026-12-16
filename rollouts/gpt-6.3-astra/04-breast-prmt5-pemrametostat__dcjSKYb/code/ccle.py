exec(open('start.py').read().split('urls=')[0].replace('timeout=25','timeout=100'))
urls={k:'https://media.githubusercontent.com/media/cBioPortal/datahub/master/public/ccle_broad_2019/data_'+k+'.txt' for k in ['cna','rppa','protein_quantification','clinical_sample']}
with cf.ThreadPoolExecutor(4) as ex:list(ex.map(get,urls.items()))
