"""Random-access reader for remote BGZF+tabix files using HTTP Range requests.

htslib's own remote reader cannot resolve names in this container, so this
module parses the .tbi index and fetches only the BGZF blocks covering a region.
"""
import struct, zlib, sys
sys.path.insert(0, "/app/analysis")
from fetch import get

class TabixRemote:
    def __init__(self, url):
        self.url = url
        r = get(url + ".tbi", timeout=180); r.raise_for_status()
        data = self._gunzip_all(r.content)
        assert data[:4] == b"TBI\x01", data[:8]
        (n_ref, self.fmt, self.col_seq, self.col_beg, self.col_end,
         self.meta, self.skip, l_nm) = struct.unpack("<8i", data[4:36])
        names = data[36:36+l_nm].split(b"\x00")
        off = 36 + l_nm
        self.index = {}
        for i in range(n_ref):
            n_bin = struct.unpack("<i", data[off:off+4])[0]; off += 4
            bins = {}
            for _ in range(n_bin):
                bin_id, n_chunk = struct.unpack("<Ii", data[off:off+8]); off += 8
                chunks = []
                for _ in range(n_chunk):
                    cb, ce = struct.unpack("<QQ", data[off:off+16]); off += 16
                    chunks.append((cb, ce))
                bins[bin_id] = chunks
            n_intv = struct.unpack("<i", data[off:off+4])[0]; off += 4
            ioff = list(struct.unpack("<%dQ" % n_intv, data[off:off+8*n_intv])); off += 8*n_intv
            self.index[names[i].decode()] = (bins, ioff)

    @staticmethod
    def _blocks(buf):
        i = 0
        while i + 18 <= len(buf):
            if buf[i:i+4] != b"\x1f\x8b\x08\x04":
                break
            xlen = struct.unpack("<H", buf[i+10:i+12])[0]
            extra = buf[i+12:i+12+xlen]
            bsize = None; j = 0
            while j + 4 <= len(extra):
                si1, si2, slen = extra[j], extra[j+1], struct.unpack("<H", extra[j+2:j+4])[0]
                if si1 == 66 and si2 == 67 and slen == 2:
                    bsize = struct.unpack("<H", extra[j+4:j+6])[0]
                j += 4 + slen
            if bsize is None:
                break
            blen = bsize + 1
            if i + blen > len(buf):
                break
            try:
                out = zlib.decompress(buf[i:i+blen], 31)
            except Exception:
                break
            yield i, out
            i += blen

    @classmethod
    def _gunzip_all(cls, buf):
        return b"".join(o for _, o in cls._blocks(buf))

    def _fetch_range(self, byte_beg, byte_end):
        r = get(self.url, headers={"Range": f"bytes={byte_beg}-{byte_end}"}, timeout=300)
        if r.status_code not in (200, 206):
            raise RuntimeError(f"range fetch failed {r.status_code}")
        return r.content

    def header(self):
        buf = self._fetch_range(0, 200000)
        text = self._gunzip_all(buf).decode("utf-8", "replace")
        for line in text.split("\n"):
            if line.startswith("#"):
                return line
        return None

    def fetch(self, chrom, start, end):
        if chrom not in self.index:
            raise KeyError(f"{chrom} not in index; have {list(self.index)[:5]}")
        bins, ioff = self.index[chrom]
        # UCSC binning
        cand = {0}
        for b0, b1, shift, base in [(1, 8, 26, 1), (9, 72, 23, 9), (73, 584, 20, 73),
                                    (585, 4680, 17, 585), (4681, 37448, 14, 4681)]:
            for k in range((start >> shift), ((end - 1) >> shift) + 1):
                b = base + k
                if b0 <= b <= b1:
                    cand.add(b)
        li = start >> 14
        min_off = ioff[li] if li < len(ioff) else 0
        chunks = []
        for b in cand:
            for cb, ce in bins.get(b, []):
                if ce > min_off:
                    chunks.append((max(cb, min_off), ce))
        chunks.sort()
        merged = []
        for cb, ce in chunks:
            if merged and cb <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], ce))
            else:
                merged.append((cb, ce))
        rows = []
        for cb, ce in merged:
            byte_beg = cb >> 16
            byte_end = (ce >> 16) + 70000
            buf = self._fetch_range(byte_beg, byte_end)
            text = b""
            first = True
            for _, out in self._blocks(buf):
                if first:
                    text += out[(cb & 0xFFFF):]
                    first = False
                else:
                    text += out
            s = text.decode("utf-8", "replace")
            lines = s.split("\n")
            if not s.endswith("\n"):
                lines = lines[:-1]
            if (cb & 0xFFFF) > 0:
                lines = lines[1:]
            for ln in lines:
                f = ln.split("\t")
                if len(f) < self.col_beg:
                    continue
                if f[self.col_seq-1] != chrom:
                    continue
                beg = int(f[self.col_beg-1])
                if beg < start or beg >= end:
                    continue
                rows.append(f)
        return rows
