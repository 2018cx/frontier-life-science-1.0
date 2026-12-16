import json, urllib.request
d=json.load(urllib.request.urlopen("https://api.figshare.com/v2/articles/27993248"))
keep=['AchillesCommonEssentialControls','AchillesNonessentialControls','AvanaGuideMap','AvanaRawReadcounts','HumagneRawReadcounts','HumagneGuideMap','KYRawReadcounts','KYGuideMap','CRISPRGeneEffect.csv','OmicsFusionFiltered','OmicsExpressionProteinCodingGenesTPMLogp1.csv','AchillesScreenQCReport','Model.csv']
with open('/app/analysis/code/fetch_depmap.sh','w') as f:
    f.write('#!/bin/sh\ncd /app/data/raw/depmap\n')
    for x in d['files']:
        if any(x['name'].startswith(k) for k in keep):
            f.write(f"curl -sL --retry 3 -C - -o {x['name']} '{x['download_url']}' && echo done {x['name']} $(stat -c %s {x['name']}) || echo FAIL {x['name']}\n")
    f.write('echo ALLDONE\n')
print(sum(1 for l in open('/app/analysis/code/fetch_depmap.sh') if l.startswith('curl')), 'files')
