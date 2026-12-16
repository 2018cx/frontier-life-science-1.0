import time, socket, ssl, sys, datetime
LOG="/app/analysis/logs/net_probe.log"
def ok(host):
    try:
        s=socket.create_connection(("192.168.64.1",17897),timeout=8)
        s.sendall(f"CONNECT {host}:443 HTTP/1.1\r\nHost: {host}:443\r\n\r\n".encode())
        r=s.recv(200)
        ss=ssl.create_default_context().wrap_socket(s,server_hostname=host)
        ss.sendall(f"GET / HTTP/1.0\r\nHost: {host}\r\n\r\n".encode())
        d=ss.recv(50)
        return d[:15]
    except Exception as e:
        return f"{type(e).__name__}"
while True:
    line=f"{datetime.datetime.utcnow().isoformat()} " + " | ".join(f"{h}:{ok(h)!r}" for h in ["rest.uniprot.org","eutils.ncbi.nlm.nih.gov"])
    open(LOG,"a").write(line+"\n")
    if "b'HTTP" in line and "HTTP" in line.split("|")[0]:
        open("/app/analysis/logs/NET_UP","w").write(line)
    time.sleep(20)
