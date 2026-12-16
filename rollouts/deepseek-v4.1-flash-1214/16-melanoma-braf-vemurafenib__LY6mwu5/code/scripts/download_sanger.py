import sys,os,requests,hashlib
sys.path.insert(0,'/app/analysis');import net;net.install()
files={
'model_list_latest.csv.gz':'https://cog.sanger.ac.uk/cmp/download/model_list_latest.csv.gz',
'mutations_summary_latest.csv.gz':'https://cog.sanger.ac.uk/cmp/download/mutations_summary_latest.csv.gz',
'Project_Score_fitness.zip':'https://cog.sanger.ac.uk/cmp/download/Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip',
}
for name,url in files.items():
 out='/app/analysis/data/'+name
 if os.path.exists(out) and os.path.getsize(out)>0:print('exists',out,os.path.getsize(out));continue
 with requests.get(url,stream=True,timeout=(30,180)) as r:
  r.raise_for_status()
  with open(out+'.part','wb') as f:
   for i,ch in enumerate(r.iter_content(1024*1024),1):
    f.write(ch)
    if i%50==0:print(name,i,'MiB',flush=True)
 os.rename(out+'.part',out);print('done',name,os.path.getsize(out))
