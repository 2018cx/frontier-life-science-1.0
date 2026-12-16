"""Minimal PDB parser + Kabsch superposition (no biopython)."""
import numpy as np

def parse_pdb(path):
    atoms = []
    with open(path) as f:
        for line in f:
            rec = line[:6]
            if rec not in ('ATOM  ', 'HETATM'):
                continue
            try:
                atoms.append(dict(
                    rec=rec.strip(),
                    serial=int(line[6:11]),
                    name=line[12:16].strip(),
                    alt=line[16],
                    resn=line[17:20].strip(),
                    chain=line[21],
                    resi=int(line[22:26]),
                    icode=line[26],
                    x=float(line[30:38]), y=float(line[38:46]), z=float(line[46:54]),
                    occ=float(line[54:60]) if line[54:60].strip() else 1.0,
                    b=float(line[60:66]) if line[60:66].strip() else 0.0,
                    elem=(line[76:78].strip() or line[12:16].strip()[0])))
            except ValueError:
                continue
    return atoms

def hetatms(atoms, resn=None):
    return [a for a in atoms if a['rec'] == 'HETATM' and (resn is None or a['resn'] == resn)]

def residues(atoms, chain=None, het=False):
    """dict resi -> list of atoms (protein ATOM records only by default)."""
    out = {}
    for a in atoms:
        if het and a['rec'] != 'HETATM':
            continue
        if not het and a['rec'] != 'ATOM':
            continue
        if chain and a['chain'] != chain:
            continue
        out.setdefault((a['chain'], a['resi'], a['resn']), []).append(a)
    return out

def coords(atoms):
    return np.array([[a['x'], a['y'], a['z']] for a in atoms], dtype=float)

def kabsch(P, Q):
    """Rigid transform (R,t) mapping P onto Q (least squares)."""
    Pc = P - P.mean(0); Qc = Q - Q.mean(0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    t = Q.mean(0) - R @ P.mean(0)
    return R, t

def apply(R, t, X):
    return X @ R.T + t

def min_dist(A, B):
    A = np.asarray(A); B = np.asarray(B)
    d = np.linalg.norm(A[:, None, :] - B[None, :, :], axis=-1)
    return d.min(), d.argmin()
