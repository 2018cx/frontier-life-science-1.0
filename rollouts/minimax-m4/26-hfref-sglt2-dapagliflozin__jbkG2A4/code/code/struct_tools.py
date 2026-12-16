import gzip, warnings, numpy as np
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
warnings.filterwarnings("ignore")

def load(pdb_id, path=None):
    path = path or f"/app/analysis/data/pdb/{pdb_id}.cif.gz"
    p = MMCIFParser(QUIET=True)
    return p.get_structure(pdb_id, gzip.open(path, "rt"))

def dict_of(pdb_id, path=None):
    path = path or f"/app/analysis/data/pdb/{pdb_id}.cif.gz"
    return MMCIF2Dict(gzip.open(path, "rt"))

def std_residues(chain):
    return [r for r in chain.get_residues() if r.id[0] == " "]

def het_residues(chain):
    return [r for r in chain.get_residues() if r.id[0] not in (" ", "W")]

def atoms(res):
    return [a for a in res.get_atoms() if a.element != "H"]

def min_dist(resA, resB):
    A = atoms(resA); B = atoms(resB)
    ca = np.array([a.coord for a in A]); cb = np.array([b.coord for b in B])
    d = np.linalg.norm(ca[:, None, :] - cb[None, :, :], axis=-1)
    return float(d.min()), A[np.unravel_index(d.argmin(), d.shape)[0]], B[np.unravel_index(d.argmin(), d.shape)[1]]

def contacts(structure, lig_chain, lig_resname, prot_chains, cutoff=4.0):
    """return list of (chain, resseq, resname, min_dist, lig_atom, prot_atom) for residues within cutoff"""
    lig = None
    for ch in structure[0]:
        for r in ch.get_residues():
            if r.resname == lig_resname and (lig_chain is None or ch.id == lig_chain):
                lig = r
    if lig is None:
        raise KeyError(f"no {lig_resname} in {lig_chain}")
    la = atoms(lig)
    lc = np.array([a.coord for a in la])
    out = []
    for ch in prot_chains:
        for res in structure[0][ch].get_residues():
            if res.id[0] == "W":
                continue
            ra = atoms(res)
            if not ra:
                continue
            rc = np.array([a.coord for a in ra])
            d = np.linalg.norm(rc[:, None, :] - lc[None, :, :], axis=-1)
            m = d.min()
            if m <= cutoff:
                i, j = np.unravel_index(d.argmin(), d.shape)
                # count atom pairs within cutoff
                npair = int((d <= cutoff).sum())
                out.append(dict(chain=ch, resseq=res.id[1], resname=res.resname, min_dist=float(m),
                                prot_atom=ra[i].get_name(), lig_atom=la[j].get_name(),
                                lig_elem=la[j].element, prot_elem=ra[i].element, npairs=npair,
                                is_het=(res.id[0] != " ")))
    out.sort(key=lambda x: x["min_dist"])
    return out
