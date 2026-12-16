import net,requests,json,re
cid=2083
u=f'https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/assaysummary/JSON'
r=requests.get(u,timeout=120); r.raise_for_status(); j=r.json()
open('/app/data/pubchem_cid2083_assaysummary.json','w').write(json.dumps(j))
# structure: Table Columns Column and Row Cell
cols=j['Table']['Columns']['Column']; names=[c if isinstance(c,str) else c.get('Name') or c.get('name') for c in cols]
print('cols',names,'rows',len(j['Table']['Row']))
rows=[]
for row in j['Table']['Row']:
 cells=row['Cell']; d={names[i]:v for i,v in enumerate(cells)}; rows.append(d)
pat=re.compile(r'adren|beta.?2|beta.?1|camp|cyclic amp|airway|trachea|bronch|relax|smooth muscle',re.I)
sel=[x for x in rows if pat.search(' '.join(str(v) for v in x.values()))]
print('selected',len(sel))
for x in sel[:200]: print(json.dumps(x,ensure_ascii=False)[:1200])
open('/app/data/pubchem_selected_assays.json','w').write(json.dumps(sel,indent=2))
