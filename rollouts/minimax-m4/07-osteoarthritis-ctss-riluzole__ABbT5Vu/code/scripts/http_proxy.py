"""Minimal HTTP CONNECT proxy using dns_patch for upstream resolution."""
import dns_patch, socket, select, sys
HOST='127.0.0.1'; PORT=8888
def pipe(a,b):
    try:
        while True:
            r,_,_=select.select([a,b],[],[],60)
            if not r: continue
            for s in r:
                data=s.recv(65536)
                if not data: return
                (b if s is a else a).sendall(data)
    except Exception: pass
def handle(c):
    try:
        c.settimeout(30); f=c.makefile('rb'); line=f.readline().decode('latin1').strip()
        while True:
            h=f.readline()
            if h in (b'\r\n',b'\n',b''): break
        method,target,version=line.split(' ',2)
        if method=='CONNECT':
            host,port=target.rsplit(':',1); port=int(port)
            u=socket.create_connection((host,port),timeout=30)
            c.sendall(b'HTTP/1.1 200 Connection established\r\n\r\n'); c.settimeout(None)
            pipe(c,u)
        else:
            c.sendall(b'HTTP/1.1 501 Not Implemented\r\nContent-Length: 0\r\n\r\n')
    except Exception as e:
        try: c.sendall(b'HTTP/1.1 502 Bad Gateway\r\nContent-Length: 0\r\n\r\n')
        except Exception: pass
    finally: c.close()
s=socket.socket(); s.setsockopt(socket.SOL_SOCKET,socket.SO_REUSEADDR,1); s.bind((HOST,PORT)); s.listen(100)
print('proxy listening',HOST,PORT,flush=True)
while True:
    c,_=s.accept(); threading=__import__('threading'); threading.Thread(target=handle,args=(c,),daemon=True).start()
