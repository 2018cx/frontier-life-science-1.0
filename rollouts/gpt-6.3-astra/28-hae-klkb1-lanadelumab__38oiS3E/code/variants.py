from get import genes
import json,re
for g in genes:
 j=json.load(open(g));s=j['sequence']['value'];v=[x for x in j['features'] if x['type']=='Natural variant'];ha=[x for x in v if re.search('HAE[0-9]|angioedema',x['description'],re.I)];print(g,len(v),len(ha),[(x['location']['start']['value'],x.get('alternativeSequence',{}).get('alternativeSequences')) for x in ha if g!='SERPING1' or x['location']['start']['value']==466]);
 for i in dict(KNG1=[379,380,389],F12=[328,372],SERPING1=[466],KLKB1=[390],PLG=[330]).get(g,[]):print(i,s[i-6:i]+'|'+s[i:i+6]);
 if g=='KNG1':print('381-389',s[380:389]);
 if g=='F12':print([x['description'][:45] for x in ha])
