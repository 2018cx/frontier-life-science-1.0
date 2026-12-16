"""Minimal mmCIF loop reader (category-level) used for PDB structural analysis."""
import gzip, shlex


def read_cif(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt").read()
    return open(path).read()


def loops(text):
    """Return {category: [rowdict, ...]} for every loop_ in the file."""
    lines = [l.rstrip("\n") for l in text.splitlines()]
    out = {}
    i = 0
    while i < len(lines):
        if lines[i].startswith("loop_"):
            i += 1
            cols = []
            while i < len(lines) and lines[i].startswith("_"):
                cols.append(lines[i].split()[0])
                i += 1
            cat = cols[0].split(".")[0]
            rows = []
            while i < len(lines) and not lines[i].startswith(("#", "loop_", "data_")):
                if lines[i].startswith("_"):
                    break
                if lines[i].strip() == "":
                    i += 1
                    continue
                if lines[i].startswith(";"):
                    val = [lines[i][1:]]
                    i += 1
                    while i < len(lines) and not lines[i].startswith(";"):
                        val.append(lines[i])
                        i += 1
                    i += 1
                    vals = ["\n".join(val).strip()]
                    vals += shlex.split(lines[i]) if i < len(lines) else []
                    i += 1
                else:
                    vals = shlex.split(lines[i])
                    i += 1
                if len(vals) == len(cols):
                    rows.append(dict(zip(cols, vals)))
                else:
                    break
            out.setdefault(cat, []).extend(rows)
        else:
            i += 1
    return out
