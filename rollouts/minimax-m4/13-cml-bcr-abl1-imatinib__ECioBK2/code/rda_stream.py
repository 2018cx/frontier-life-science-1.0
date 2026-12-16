"""Minimal, memory-efficient reader for R .rda (RData, XDR) files.

Handles the subset needed for DepMap tibbles: pairlists, vectors
(LGL/INT/REAL/STR/VEC), CHARSXP, SYMSXP, factors and attributes.
Large character vectors are stored as an int32 array of string ids plus a
table of unique strings, so an 18M-row tibble stays well under 1 GB.
"""
import gzip, bz2, lzma, struct, numpy as np

NILSXP, SYMSXP, LISTSXP, CLOSXP, ENVSXP, PROMSXP, LANGSXP = 0,1,2,3,4,5,6
CHARSXP, LGLSXP, INTSXP, REALSXP, CPLXSXP, STRSXP = 9,10,13,14,15,16
VECSXP, EXPRSXP, BCODESXP, EXTPTRSXP, RAWSXP, S4SXP = 19,20,21,22,24,25
REFSXP, NILVALUE_SXP, GLOBALENV_SXP, UNBOUNDVALUE_SXP = 255,254,253,252
MISSINGARG_SXP, BASENAMESPACE_SXP, NAMESPACESXP, PACKAGESXP = 251,250,249,248
PERSISTSXP, CLASSREFSXP, GENERICREFSXP, BCREPDEF, BCREPREF = 247,246,245,244,243
EMPTYENV_SXP, BASEENV_SXP = 242,241

class Sym(str):
    pass

class RObject:
    __slots__ = ("value", "attrs")
    def __init__(self, value, attrs=None):
        self.value = value
        self.attrs = attrs or {}

class CharTable:
    """string id array + unique strings"""
    def __init__(self):
        self.ids = None
        self.strings = []
        self._map = {}
    def add(self, b):
        i = self._map.get(b)
        if i is None:
            i = len(self.strings)
            self._map[b] = i
            self.strings.append(b.decode("utf-8", "replace"))
        return i
    def __getitem__(self, i):
        return self.strings[self.ids[i]]
    def __len__(self):
        return len(self.ids)
    def to_numpy(self):
        return np.array(self.strings, dtype=object)[self.ids]

class Reader:
    def __init__(self, buf, offset=0):
        self.buf = buf
        self.pos = offset
        self.refs = []

    # ---- primitives -------------------------------------------------
    def i32(self):
        v = struct.unpack_from(">i", self.buf, self.pos)[0]
        self.pos += 4
        return v
    def i64(self):
        v = struct.unpack_from(">q", self.buf, self.pos)[0]
        self.pos += 8
        return v
    def f64(self):
        v = struct.unpack_from(">d", self.buf, self.pos)[0]
        self.pos += 8
        return v
    def raw(self, n):
        v = self.buf[self.pos:self.pos+n]
        self.pos += n
        return v

    # ---- header -----------------------------------------------------
    def read_header(self):
        magic = self.raw(5)
        assert magic in (b"RDX2\n", b"RDX3\n"), magic
        fmt = self.raw(2)
        assert fmt == b"X\n", fmt
        ver = self.i32(); wver = self.i32(); rver = self.i32()
        if ver == 3:
            n = self.i32(); self.raw(n)
        self.version = ver
        return ver

    # ---- objects ----------------------------------------------------
    def read_item(self):
        flags = self.i32()
        t = flags & 255
        if t == NILVALUE_SXP or t == NILSXP:
            return None
        if t == REFSXP:
            idx = flags >> 8
            if idx == 0:
                idx = self.i32()
            return self.refs[idx-1]
        if t == SYMSXP:
            name = self.read_item()          # CHARSXP -> python str
            self.refs.append(Sym(name))
            return Sym(name)
        if t == CHARSXP:
            length = self.i32()
            if length == -1:
                return None
            data = self.raw(length)
            return data.decode("utf-8", "replace")
        if t in (LGLSXP, INTSXP):
            n = self.i32()
            arr = np.frombuffer(self.buf, dtype=">i4", count=n, offset=self.pos).astype(np.int32)
            self.pos += 4*n
            obj = RObject(arr)
            self._attrs(obj, flags)
            return obj
        if t == REALSXP:
            n = self.i32()
            arr = np.frombuffer(self.buf, dtype=">f8", count=n, offset=self.pos).astype(np.float64)
            self.pos += 8*n
            obj = RObject(arr)
            self._attrs(obj, flags)
            return obj
        if t == STRSXP:
            n = self.i32()
            ct = CharTable()
            ids = np.empty(n, dtype=np.int32)
            buf, pos = self.buf, self.pos
            i32 = struct.unpack_from
            for i in range(n):
                fl = i32(">i", buf, pos)[0]; pos += 4
                if (fl & 255) == CHARSXP:
                    ln = i32(">i", buf, pos)[0]; pos += 4
                    if ln == -1:
                        ids[i] = -1
                    else:
                        ids[i] = ct.add(buf[pos:pos+ln]); pos += ln
                else:                      # NA_STRING / other
                    raise ValueError("unexpected type in STRSXP: %d" % (fl & 255))
            self.pos = pos
            ct.ids = ids
            obj = RObject(ct)
            self._attrs(obj, flags)
            return obj
        if t in (VECSXP, EXPRSXP):
            n = self.i32()
            vals = [self.read_item() for _ in range(n)]
            obj = RObject(vals)
            self._attrs(obj, flags)
            return obj
        if t == LISTSXP:
            # pairlist: attr, tag, car, cdr
            attr = self.read_item() if (flags & (1<<9)) else None
            tag = self.read_item() if (flags & (1<<10)) else None
            car = self.read_item()
            cdr = self.read_item()
            return ("PAIRLIST", tag, car, cdr, attr)
        if t == EXTPTRSXP:
            prot = self.read_item(); tag = self.read_item()
            ptr = RObject(("EXTPTR", prot, tag))
            self.refs.append(ptr)
            return ptr
        if t == RAWSXP:
            n = self.i32()
            obj = RObject(self.raw(n))
            self._attrs(obj, flags)
            return obj
        if t == CPLXSXP:
            n = self.i32()
            arr = np.frombuffer(self.buf, dtype=">c16", count=n, offset=self.pos).copy()
            self.pos += 16*n
            obj = RObject(arr)
            self._attrs(obj, flags)
            return obj
        if t == S4SXP:
            obj = RObject(None)
            self._attrs(obj, flags)
            return obj
        if t in (GLOBALENV_SXP, BASEENV_SXP, EMPTYENV_SXP, UNBOUNDVALUE_SXP,
                 MISSINGARG_SXP, BASENAMESPACE_SXP):
            return None
        if t == ENVSXP:
            locked = self.i32()
            env = RObject({})
            self.refs.append(env)
            env.value = {"enclos": self.read_item(), "frame": self.read_item(),
                         "hashtab": self.read_item(), "attr": self.read_item()}
            return env
        if t == CLOSXP:
            return ("CLOSXP", self.read_item(), self.read_item(), self.read_item())
        if t == LANGSXP:
            attr = self.read_item() if (flags & (1<<9)) else None
            tag = self.read_item() if (flags & (1<<10)) else None
            car = self.read_item(); cdr = self.read_item()
            return ("LANGSXP", tag, car, cdr, attr)
        raise NotImplementedError("type %d (flags %d)" % (t, flags))

    def _attrs(self, obj, flags):
        if flags & (1 << 9):
            a = self.read_item()
            obj.attrs = pairlist_to_dict(a)

def pairlist_to_dict(pl):
    out = {}
    if pl is None: return out
    if isinstance(pl, tuple) and pl and pl[0] == "PAIRLIST":
        _, tag, car, cdr, _ = pl
        key = str(tag) if tag is not None else ""
        out[key] = car
        out.update(pairlist_to_dict(cdr))
    elif isinstance(pl, list):
        for i, v in enumerate(pl):
            out[str(i)] = v
    return out

def _read_all(path):
    with open(path, "rb") as fh:
        head = fh.read(6)
    if head[:2] == b"\x1f\x8b":
        with gzip.open(path, "rb") as f: return f.read()
    if head[:3] == b"BZh":
        with bz2.open(path, "rb") as f: return f.read()
    if head[:6] == b"\xfd7zXZ\x00":
        with lzma.open(path, "rb") as f: return f.read()
    with open(path, "rb") as f: return f.read()

def load(path, want=None):
    """Load the (single) top-level object of an .rda file.
    want: optional list of top-level names to keep."""
    buf = _read_all(path)
    r = Reader(buf)
    r.read_header()
    root = r.read_item()
    # root is usually a pairlist of name -> value
    d = pairlist_to_dict(root) if isinstance(root, tuple) and root and root[0] == "PAIRLIST" else {"": root}
    return d

def df_columns(obj):
    """obj: RObject holding a VECSXP data.frame -> {colname: value}"""
    names = obj.attrs.get("names")
    cols = obj.value
    if names is not None:
        nms = [names.value.strings[names.value.ids[i]] for i in range(len(names.value.ids))]
    else:
        nms = ["V%d" % i for i in range(len(cols))]
    return dict(zip(nms, cols))
