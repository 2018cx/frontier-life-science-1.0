import sys,ftplib,os;sys.path.insert(0,'/app/analysis');import net_tools;net_tools.arm()
host='ftp.ebi.ac.uk'; remote=sys.argv[1]; local=sys.argv[2]
os.makedirs(os.path.dirname(local),exist_ok=True)
with ftplib.FTP(host,timeout=30) as ftp:
 ftp.login(); ftp.voidcmd('TYPE I')
 with open(local+'.part','wb') as f:
  ftp.retrbinary('RETR '+remote,f.write,blocksize=262144)
os.replace(local+'.part',local);print(os.path.getsize(local))
