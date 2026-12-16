"""Streaming, resumable HTTPS download (Range requests) to /app/data/raw/."""
import net, os, sys, time, urllib.parse
def _try(u, path, hdr, ip_index):
    """One request; returns (status, headers, body). NCBI's FTP-over-HTTPS front end answers some
    requests with 404 depending on node / Range use, so callers retry across variants."""
    st, hd, d = net._Conn(u.netloc, ip_index).get(path, hdr)
    return st, hd, d
def stream(url, dest, piece=16 << 20):
    dest = os.path.join(net.RAW, dest); os.makedirs(os.path.dirname(dest), exist_ok=True)
    u = urllib.parse.urlsplit(url); path = u.path
    have = os.path.getsize(dest) if os.path.exists(dest) else 0
    nvar = 4
    total = None; k = 0
    while total is None:
        ip_index, ranged = k % 2, (k // 2) % 2 == 1
        try:
            if ranged:
                st, hd, d = _try(u, path, {'Range': f'bytes={have}-{have}'}, ip_index)
                if st == 206: total = int(hd['Content-Range'].split('/')[-1])
            else:
                st, hd, d = _try(u, path, None, ip_index)
                if st == 200:
                    open(dest, 'wb').write(d); print('saved', dest, len(d), flush=True); return dest
            if st in (200, 206): print('unexpected', st, flush=True)
        except Exception as e:
            pass
        k += 1
        if k > 40: raise RuntimeError(f'could not fetch {url}')
        time.sleep(2)
    if have >= total: return dest
    k = 0
    while have < total:
        ip_index, ranged = k % 2, True
        end = min(have + piece, total) - 1
        try:
            st, hd, d = _try(u, path, {'Range': f'bytes={have}-{end}'}, ip_index)
            if st == 206:
                with open(dest, 'ab') as f: f.write(d)
                have += len(d); print('progress', have, total, flush=True)
                if not d: raise RuntimeError('empty')
                continue
            if st == 200:  # server ignored Range: whole body
                open(dest, 'wb').write(d); have = len(d); print('saved(full)', dest, have, flush=True); break
        except Exception as e:
            print('chunk retry', have, repr(e)[:80], flush=True)
        k += 1; time.sleep(2)
    return dest
if __name__ == '__main__':
    stream(sys.argv[1], sys.argv[2])
