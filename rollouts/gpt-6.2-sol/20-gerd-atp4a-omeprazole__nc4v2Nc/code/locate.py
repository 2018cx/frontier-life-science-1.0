import concurrent.futures,requests
qs={'sp':'Stomachs of mice lacking the gastric H,K-ATPase alpha-subunit have achlorhydria','scar':'Gastric H+,K+-adenosine triphosphatase beta subunit is required for normal function','bes':'Sites of Reaction of the Gastric H,K-ATPase with Extracytoplasmic Thiol Reagents','g':'Omeprazole Inhibits Acetylsalicylic Acid-Modified Histamine Stimulation of Acid Secretion in Rabbit Gastric Glands','wall':'Evidence for acid-induced transformation of omeprazole into an active inhibitor','fel':'Substituted benzimidazoles inhibit gastric acid secretion by blocking H+ K+ ATPase','g3':'isolated gastric glands omeprazole stimulation histamine gastrin carbachol acid secretion','rat':'acid secretion histamine carbachol gastrin omeprazole gastric fistula rats','ap':'ATP4A mutation achlorhydria R703C gastric pH homozygous'}
def f(x):
 k,q=x
 try:
  r=requests.get('https://api.openalex.org/works',params={'search':q,'per-page':3,'select':'title,open_access,locations,ids'},timeout=15); print(k,r.status_code,[(v['title'],[(l.get('landing_page_url'),l.get('pdf_url')) for l in v['locations'] if l.get('is_oa') or 'pmid' not in str(l.get('landing_page_url'))]) for v in r.json()['results']],flush=True)
 except Exception as e: print(k,e,r.text[:120] if 'r' in locals() else '',flush=True)
with concurrent.futures.ThreadPoolExecutor() as e: list(e.map(f,qs.items()))
