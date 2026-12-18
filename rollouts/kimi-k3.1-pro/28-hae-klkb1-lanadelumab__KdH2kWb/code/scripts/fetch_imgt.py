import requests,pathlib,re
s=requests.Session();r=s.get('https://www.imgt.org/mAb-DB/',timeout=45)
f=re.search(r'<form[\s\S]*?</form>',r.text,re.I).group();pathlib.Path('/app/data/imgt_search_form.html').write_text(f)
r=s.get('https://www.imgt.org/mAb-DB/search.action?unknownquery=lanadelumab',timeout=120)
print('IMGT search',r.status_code,len(r.content),r.url,'lanadelumab occurrences',r.text.lower().count('lanadelumab'))
pathlib.Path('/app/data/imgt_lanadelumab.html').write_text(r.text)
t=re.sub(r'<[^>]+>',' ',r.text);t=re.sub(r'\s+',' ',t)
print(t[-15000:])
