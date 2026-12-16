"""Minimal tabix-over-HTTP reader (BGZF + .tbi), no htslib needed.

Virtual offsets: (compressed block offset << 16) | uncompressed offset in block.
"""
import struct, zlib, sys
sys.path.insert(0, '/app/analysis')
import net  # noqa: F401  (installs DNS shim)
import requests

_cache = {}

def _get(url, headers=None, timeout=120):
    r = requests.get(url, headers=headers or {}, timeout=timeout)
    r.raise_for_status()
    return r.content

def _inflate_bgzf_all(buf):
    """BGZF files are multi-member gzip; inflate every block and concatenate."""
    out = []
    pos = 0
    while pos + 18 <= len(buf):
        if buf[pos:pos + 2] != b'\x1f\x8b':
            break
        try:
            bsize, inflated, pos = _bgzf_block(buf, pos)
        except Exception:
            break
        out.append(inflated)
    return b''.join(out)


def _get_cached(url, cache_path):
    import os
    if os.path.exists(cache_path) and os.path.getsize(cache_path) > 0:
        return open(cache_path, 'rb').read()
    data = _get(url)
    os.makedirs(os.path.dirname(cache_path), exist_ok=True)
    open(cache_path, 'wb').write(data)
    return data


def read_tbi(url):
    """Return list of (name, bins{bin:[(cbeg,cend)]}, linear[list of ioff])."""
    if url in _cache:
        return _cache[url]
    safe = url.replace('https://', '').replace('/', '_').replace(':', '_')
    raw = _inflate_bgzf_all(_get_cached(url, '/app/data/raw/tbi/' + safe))
    if raw[:4] != b'TBI\x01':
        raise ValueError('not a tabix index')
    (n_ref, fmt, col_seq, col_beg, col_end, meta, skip, l_nm) = struct.unpack('<8i', raw[4:36])
    off = 36
    names = raw[off:off + l_nm].split(b'\x00')[:-1]
    off += l_nm
    refs = []
    for i in range(n_ref):
        n_bin = struct.unpack('<i', raw[off:off + 4])[0]; off += 4
        bins = {}
        for _ in range(n_bin):
            b, n_chunk = struct.unpack('<Ii', raw[off:off + 8]); off += 8
            chunks = []
            for _ in range(n_chunk):
                cb, ce = struct.unpack('<QQ', raw[off:off + 16]); off += 16
                chunks.append((cb, ce))
            bins[b] = chunks
        n_intv = struct.unpack('<i', raw[off:off + 4])[0]; off += 4
        linear = list(struct.unpack('<%dQ' % n_intv, raw[off:off + 8 * n_intv]))
        off += 8 * n_intv
        refs.append((names[i].decode(), bins, linear))
    _cache[url] = (refs, dict(format=fmt, col_seq=col_seq, col_beg=col_beg,
                              col_end=col_end, meta=meta, skip=skip))
    return _cache[url]

def reg2bins(beg, end):
    """UCSC binning scheme used by tabix."""
    end -= 1
    bins = {0}
    for shift, base in ((26, 1), (23, 9), (20, 73), (17, 585), (14, 4681),
                        (11, 37449), (8, 299593), (5, 2396745), (2, 19174061)):
        for k in range(beg >> shift, (end >> shift) + 1):
            bins.add(base + k)
    return bins

def _bgzf_block(buf, pos):
    """Parse one BGZF block at buf[pos:]. Return (comp_size, inflated, consumed)."""
    if buf[pos:pos + 2] != b'\x1f\x8b':
        raise ValueError('bad bgzf magic at %d' % pos)
    flg = buf[pos + 3]
    p = pos + 10
    if flg & 4:  # FEXTRA
        xlen = struct.unpack('<H', buf[p:p + 2])[0]; p += 2
        extra = buf[p:p + xlen]; p += xlen
        bsize = None
        i = 0
        while i < len(extra):
            si1, si2, slen = extra[i], extra[i + 1], struct.unpack('<H', extra[i + 2:i + 4])[0]
            if si1 == 66 and si2 == 67:  # 'B','C'
                bsize = struct.unpack('<H', extra[i + 4:i + 6])[0] + 1
            i += 4 + slen
        if bsize is None:
            raise ValueError('no BC subfield')
    else:
        raise ValueError('no FEXTRA -> not BGZF')
    cdata = buf[p:pos + bsize - 8]
    d = zlib.decompressobj(-zlib.MAX_WBITS)
    out = d.decompress(cdata) + d.flush()
    return bsize, out, pos + bsize

class TabixHTTP:
    def __init__(self, url, tbi_url=None, header_lines=0):
        self.url = url
        self.tbi_url = tbi_url or url + '.tbi'
        self.refs, self.meta = read_tbi(self.tbi_url)
        self.header_lines = header_lines

    def chrom_names(self):
        return [r[0] for r in self.refs]

    def fetch(self, chrom, beg, end, parse=True):
        """Yield lines (decoded str) whose [col_beg, col_end) overlaps [beg,end) (0-based)."""
        names = self.chrom_names()
        idx = None
        for cand in (chrom, chrom.replace('chr', ''), 'chr' + chrom):
            if cand in names:
                idx = names.index(cand); break
        if idx is None:
            raise KeyError('chrom %s not in %s' % (chrom, names[:5]))
        _, bins, linear = self.refs[idx]
        wanted = reg2bins(beg, end)
        chunks = []
        for b in wanted:
            for cb, ce in bins.get(b, []):
                chunks.append((cb, ce))
        # linear index filter
        if linear:
            min_off = linear[min(beg >> 14, len(linear) - 1)]
            chunks = [c for c in chunks if c[1] > min_off]
        if not chunks:
            return []
        chunks.sort()
        merged = [list(chunks[0])]
        for cb, ce in chunks[1:]:
            if cb >> 16 <= merged[-1][1] >> 16:
                merged[-1][1] = max(merged[-1][1], ce)
            else:
                merged.append([cb, ce])
        col_beg, col_end = self.meta['col_beg'], self.meta['col_end']
        out = []
        for cb, ce in merged:
            start_block = cb >> 16
            end_block = ce >> 16
            rng_end = end_block + 70000  # enough to include the block containing `ce`
            data = _get(self.url, {'Range': 'bytes=%d-%d' % (start_block, rng_end)})
            pos = 0
            cstart = start_block
            buf = data
            while cstart <= end_block and pos < len(buf):
                try:
                    bsize, inflated, nextpos = _bgzf_block(buf, pos)
                except Exception:
                    break
                vbeg = (cstart << 16)
                uoff = cb & 0xFFFF if cstart == (cb >> 16) else 0
                # figure out how much of this block to use
                if cstart == (ce >> 16):
                    ulimit = ce & 0xFFFF
                    if ulimit == 0:
                        ulimit = len(inflated)
                else:
                    ulimit = len(inflated)
                text = inflated[uoff:ulimit].decode('utf-8', 'replace')
                for line in text.split('\n'):
                    if not line or line.startswith('#'):
                        continue
                    f = line.split('\t')
                    try:
                        s = int(f[col_beg - 1]); e = int(f[col_end - 1]) if col_end > 0 and col_end != col_beg else s + 1
                    except (ValueError, IndexError):
                        continue
                    if e > beg and s < end:
                        out.append(line)
                cstart += bsize
                pos = nextpos
        return out

def fetch_plain(url, headers=None):
    return _get(url, headers)
