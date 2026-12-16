exec(open('analysis/acquire.py').read().split('get=')[0])
get={'mend1':'https://data.mendeley.com/public-api/datasets/p2zycrb6dr/files?version=1','mend2':'https://data.mendeley.com/public-api/datasets/p2zycrb6dr/files?version=2','mend3':'https://api.mendeley.com/datasets/p2zycrb6dr/versions/2/files','mend4':'https://data.mendeley.com/datasets/p2zycrb6dr/2','fig1':'https://api.figshare.com/v2/articles/26142850','fig2':'https://api.figshare.com/v2/articles/35089912'}
for a,ss in {'1963593':'170464679,170465011','1963592':'144207998,170465034,170464679,170465011','485366':'26747122,17405646'}.items(): get[f'controls{a}']=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/assay/aid/{a}/CSV?sid={ss}'
exec('def f(x):'+open('analysis/acquire.py').read().split('def f(x):')[1])
