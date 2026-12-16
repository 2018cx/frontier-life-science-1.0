import sys,os,json,zipfile,re
sys.path.insert(0,os.path.dirname(__file__));import httpzip
u='https://cog.sanger.ac.uk/cmp/download/Project_score_raw_counts.zip'
with zipfile.ZipFile(httpzip.HTTPRange(u)) as z:
 names=z.namelist();json.dump({i.filename:[i.file_size,i.compress_size] for i in z.infolist()},open('analysis/tables/sanger_raw_zip_members.json','w'),indent=2)
 print('total',len(names));from collections import Counter
 print(Counter('/'.join(x.split('/')[:4]) for x in names).most_common(20))
 pat=re.compile(r'(?:^|/)(H226|NCI-H226|H2052|NCI-H2052|H2452|NCI-H2452|H28|NCI-H28|MSTO|Ju77|JL-1|Mero|MPP89|IST.MES|ISTMES|H2373|H2461|H2591|H2595|H2722|H2731|H2795|H2804|H2810|H2869|H290|H3H4|MESO)',re.I)
 sel=[x for x in names if pat.search(x)]
 for x in sel:print(x)
