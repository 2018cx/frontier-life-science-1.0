"""Structural analysis of osimertinib co-crystal structures of EGFR kinase (RCSB PDB mmCIF files).
1) chemical identity of the PDB ligand vs the PubChem record (RDKit Tanimoto on canonical SMILES)
2) for each structure: residue identity at EGFR 790/797/858, covalent C797-SG..ligand distance,
   ligand-protein heavy-atom contacts (<4.0 A), hydrogen bonds (N/O..N/O < 3.5 A), buried surface area
3) ligand pose RMSD between wild-type and mutant structures after superposition of EGFR backbone
Outputs: /app/analysis/tables/pdb_*.csv, /app/analysis/logs/pdb_interactions.log"""
import glob, os, csv, io
import numpy as np
from Bio.PDB import MMCIFParser, ShrakeRupley, Superimposer
from Bio.PDB.Structure import Structure
from Bio.PDB.Model import Model
from Bio.PDB.Chain import Chain
from rdkit import Chem
from rdkit.Chem import rdFingerprintGenerator
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")

RAW = "/app/data/raw"
TAB = "/app/analysis/tables"
os.makedirs(TAB, exist_ok=True)
log = io.StringIO()
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); log.write(s + "\n")

# ---------- 1. ligand identity ----------
pub = Chem.MolFromMolFile(f"{RAW}/osimertinib_pubchem.sdf", removeHs=False)
pubsmi = Chem.MolToSmiles(Chem.RemoveHs(pub))
mfpgen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
fp_pub = mfpgen.GetFingerprint(Chem.MolFromSmiles(pubsmi))
P("PubChem CID 71496458 canonical SMILES:", pubsmi)
ident_rows = []
for comp in ("YY3", "Q6K"):
    smi = None
    for line in open(f"{RAW}/pdb/lig_{comp}.cif"):
        if line.startswith(comp + " SMILES_CANONICAL CACTVS"):
            smi = line.split('"')[1]
    m = Chem.MolFromSmiles(smi)
    t = __import__("rdkit").DataStructs.TanimotoSimilarity(fp_pub, mfpgen.GetFingerprint(m))
    ident_rows.append(dict(pdb_component=comp, pdb_canonical_smiles=smi, tanimoto_to_pubchem_osimertinib=round(t, 4),
                           formula_from_ccd=[l.split()[1] for l in open(f"{RAW}/pdb/lig_{comp}.cif") if l.startswith("_chem_comp.formula ")][0]))
    P(comp, "SMILES", smi, "Tanimoto vs PubChem osimertinib = %.4f" % t)
with open(f"{TAB}/pdb_ligand_identity.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(ident_rows[0])); w.writeheader(); w.writerows(ident_rows)

# ---------- 2. per-structure interactions ----------
def is_pol(r):
    return r.id[0] == " "

def contacts(lig, chain):
    out = {}
    la = np.array([a.coord for a in lig if a.element != "H"])
    for r in chain:
        if not is_pol(r):
            continue
        for a in r:
            if a.element == "H":
                continue
            d = np.linalg.norm(la - a.coord, axis=1).min()
            if d < 4.0:
                out.setdefault((r.resname, r.id[1]), []).append((a.get_name(), a.element, round(float(d), 2)))
    return out

rows, hb_rows = [], []
structures = {}
for f in sorted(glob.glob(f"{RAW}/pdb/*.cif")):
    if "lig_" in f:
        continue
    pid = os.path.basename(f)[:4].upper()
    st = MMCIFParser(QUIET=True).get_structure(pid, f)
    structures[pid] = st
    model = st[0]
    lig = [r for r in model.get_residues() if r.resname in ("YY3", "Q6K")]
    def pocket(l):
        ch = [c for c in model if l in list(c)][0]
        if not (ch[793].resname == "MET" and ch[797].resname in ("CYS", "SER")):
            return False  # different author numbering scheme (e.g. 7LGS): excluded
        m793 = np.array([a.coord for a in ch[793]])
        return min(np.linalg.norm(a.coord - m793, axis=1).min() for a in l) < 5.0
    lig = [l for l in lig if pocket(l)]
    if not lig:
        P(pid, "skipped (no pocket-bound copy / non-standard numbering)"); continue
    for L in lig:
        ch = [c for c in model if L in list(c)][0]
        # residue identity at key positions (author numbering, EGFR precursor numbering)
        ids = {}
        for pos in (790, 797, 858, 793, 855, 861, 969):
            try:
                ids[pos] = ch[pos].resname
            except KeyError:
                ids[pos] = "NA"
        # covalent bond to C797 SG
        sg = ch[797]["SG"].coord if ids[797] == "CYS" else None
        la = np.array([a.coord for a in L])
        cov = None
        if sg is not None:
            d = np.linalg.norm(la - sg, axis=1)
            cov = (round(float(d.min()), 2), [a.get_name() for a in L][int(d.argmin())])
        ct = contacts(L, ch)
        # hydrogen bonds: ligand N/O to protein N/O within 3.5 A
        hbs = []
        for a in L:
            if a.element not in ("N", "O"):
                continue
            for r in ch:
                if not is_pol(r):
                    continue
                for b in r:
                    if b.element in ("N", "O"):
                        d = np.linalg.norm(a.coord - b.coord)
                        if d < 3.5:
                            hbs.append(f"{a.get_name()}-{r.resname}{r.id[1]}:{b.get_name()}({d:.2f})")
        # buried surface: SASA of ligand alone vs in complex
        sr = ShrakeRupley()
        alone = Structure("x"); m = Model(0); c = Chain("A")
        c.add(L.copy()); m.add(c); alone.add(m)
        sr.compute(alone, level="R"); s_alone = alone[0]["A"][L.id].sasa
        sr.compute(model, level="R"); s_cplx = L.sasa
        bsa = s_alone - s_cplx
        rows.append(dict(pdb=pid, ligand=L.resname, chain=ch.id, res790=ids[790], res797=ids[797], res858=ids[858],
                         n_lig_atoms=len(list(L)), min_dist_to_C797_SG=(cov[0] if cov else ""), ligand_atom_closest_to_SG=(cov[1] if cov else ""),
                         ligand_sasa_alone=round(s_alone, 1), ligand_sasa_complex=round(s_cplx, 1), buried_surface_A2=round(bsa, 1),
                         fraction_ligand_buried=round(bsa / s_alone, 3), n_contact_residues_lt4A=len(ct),
                         contact_residues=";".join(f"{k[0]}{k[1]}" for k in sorted(ct, key=lambda k: k[1]))))
        for h in hbs:
            hb_rows.append(dict(pdb=pid, ligand=L.resname, hbond=h))
        P(pid, L.resname, "chain", ch.id, ids, "C797-SG min dist", cov, "buried %.0f A2 (%.0f%%)" % (bsa, 100 * bsa / s_alone))
        P("   contacts:", ";".join(f"{k[0]}{k[1]}" for k in sorted(ct, key=lambda k: k[1])))
        P("   H-bonds:", ";".join(sorted(set(hbs))))

with open(f"{TAB}/pdb_osimertinib_egfr_interactions.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
with open(f"{TAB}/pdb_osimertinib_egfr_hbonds.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(hb_rows[0])); w.writeheader(); w.writerows(hb_rows)

# ---------- 3. pose comparison WT vs mutant ----------
def chain_of(pid):
    st = structures[pid]; m = st[0]
    lig = [r for r in m.get_residues() if r.resname in ("YY3", "Q6K")][0]
    ch = [c for c in m if lig in list(c)][0]
    return ch, lig

ref = "6JXT"  # WT
chR, ligR = chain_of(ref)
pose_rows = []
for pid in structures:
    if pid == ref or pid == "7LGS":
        continue
    ch, lig = chain_of(pid)
    # align on CA atoms of residues within 8 A of the reference ligand (binding site), excluding the ligand itself
    ref_site = sorted(set(r.id[1] for r in chR if is_pol(r) and "CA" in r and min(np.linalg.norm(r["CA"].coord - a.coord) for a in ligR) < 8.0))
    common = [p for p in ref_site if p in [r.id[1] for r in ch if is_pol(r) and "CA" in r]]
    a1 = [chR[p]["CA"] for p in common]; a2 = [ch[p]["CA"] for p in common]
    sup = Superimposer(); sup.set_atoms(a1, a2)
    # apply rotation+translation to ligand atoms by transforming a copy of the whole structure
    ch.transform(*sup.rotran)
    la = {a.get_name(): a.coord for a in lig if a.element != "H"}
    lb = {a.get_name(): a.coord for a in ligR if a.element != "H"}
    names = sorted(set(la) & set(lb))
    rmsd = float(np.sqrt(np.mean([np.sum((la[n] - lb[n]) ** 2) for n in names])))
    pose_rows.append(dict(reference=ref, structure=pid, res858=ch[858].resname, res790=ch[790].resname, res797=ch[797].resname,
                          n_aligned_binding_site_CA=len(common), binding_site_CA_rmsd_A=round(sup.rms, 2), n_ligand_atoms_matched=len(names),
                          ligand_heavy_atom_rmsd_after_alignment_A=round(rmsd, 2)))
    P("pose", pid, "vs", ref, "binding-site CA rmsd %.2f over %d; ligand heavy-atom rmsd %.2f over %d atoms" % (sup.rms, len(common), rmsd, len(names)))
with open(f"{TAB}/pdb_pose_rmsd_vs_wt.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(pose_rows[0])); w.writeheader(); w.writerows(pose_rows)
open("/app/analysis/logs/pdb_interactions.log", "w").write(log.getvalue())
