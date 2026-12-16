import sys,os,threading;sys.path.insert(0,'/app/analysis')
import net_tools;net_tools.arm()
import requests,pysam
from http.server import ThreadingHTTPServer,BaseHTTPRequestHandler
forwarder=requests.Session();forwarder.trust_env=False
class Proxy(BaseHTTPRequestHandler):
    protocol_version='HTTP/1.1'
    def log_message(self,*a):pass
    def do_GET(self):
        h={k:v for k,v in self.headers.items() if k.lower() in ('range','if-range')}
        r=forwarder.get(self.path,headers=h,stream=True,timeout=60)
        self.send_response(r.status_code)
        for k,v in r.headers.items():
            if k.lower() in ('content-length','content-range','accept-ranges','content-type','etag','last-modified'):self.send_header(k,v)
        self.end_headers()
        for c in r.iter_content(65536):
            if c:
                try:self.wfile.write(c);self.wfile.flush()
                except Exception:break
    def do_HEAD(self):
        h={k:v for k,v in self.headers.items() if k.lower() in ('range','if-range')}
        r=forwarder.head(self.path,headers=h,timeout=60)
        self.send_response(r.status_code)
        for k,v in r.headers.items():
            if k.lower() in ('content-length','content-range','accept-ranges','content-type','etag','last-modified'):self.send_header(k,v)
        self.end_headers()

def open_proxy():
    s=ThreadingHTTPServer(('127.0.0.1',0),Proxy);threading.Thread(target=s.serve_forever,daemon=True).start();return s
def fetch(url,index,region):
    s=open_proxy(); os.environ['http_proxy']=f'http://127.0.0.1:{s.server_port}';os.environ['HTTP_PROXY']=os.environ['http_proxy']
    try:
        t=pysam.TabixFile(url,index=index);return list(t.fetch(region=region))
    finally:s.shutdown();t.close()
