import sys, os, time, requests

def dl(url, out, chunk=1 << 18, tries=12):
    if os.path.exists(out) and os.path.getsize(out) > 0:
        print("skip (exists)", out, os.path.getsize(out), flush=True); return
    part = out + ".part"
    for attempt in range(tries):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        hdr = {"Range": f"bytes={have}-"} if have else {}
        t0 = time.time(); n = have
        try:
            with requests.get(url, headers=hdr, stream=True, timeout=(30, 45)) as r:
                if r.status_code not in (200, 206):
                    raise RuntimeError(f"status {r.status_code}")
                if have and r.status_code == 200:
                    n = 0; have = 0
                mode = "ab" if have else "wb"
                with open(part, mode) as f:
                    for c in r.iter_content(chunk):
                        f.write(c); n += len(c)
                        if (n - have) and (n // chunk) % 200 == 0:
                            print(f"   {os.path.basename(out)} {n/1e6:.1f} MB @ {n/1e6/(time.time()-t0):.2f} MB/s", flush=True)
            os.replace(part, out)
            print(f"done {out} {n} bytes in {time.time()-t0:.1f}s", flush=True)
            return
        except Exception as e:
            print(f"retry {attempt+1} {os.path.basename(out)} at {n/1e6:.1f} MB: {e!r}", flush=True)
            time.sleep(3)
    print("FAILED", url, flush=True)

if __name__ == "__main__":
    for a in sys.argv[1:]:
        u, o = a.split("=", 1); dl(u, o)
