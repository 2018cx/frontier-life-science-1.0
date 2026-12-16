import ftplib, sys, io
path='/pub/databases/gwas/summary_statistics/GCST90090001-GCST90091000/GCST90090911'
f=ftplib.FTP('193.62.193.165',timeout=20); f.login()
lines=[]; f.retrlines('LIST '+path, lines.append); print('\n'.join(lines))
meta=[x for x in lines if 'meta.yaml' in x.lower()]
print(meta)
f.quit()
