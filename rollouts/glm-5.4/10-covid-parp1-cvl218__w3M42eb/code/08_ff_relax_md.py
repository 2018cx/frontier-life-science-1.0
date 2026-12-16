"""Force-field check of docked poses, independent of the Vina scoring function.
Protein: amber14, water TIP3P (explicit, PME). Ligand: OpenFF 2.1.1 (SMIRNOFF), MMFF94 charges.
(1) restrained -> free minimisation; ligand heavy-atom drift from the docked pose
(2) direct MM ligand-protein interaction energy (LJ + Coulomb) and per-residue decomposition
(3) optional short Langevin MD at 300 K: ligand RMSD after backbone superposition, polar contacts
usage: python3 08_ff_relax_md.py <receptor> <ligand> <pose_tag> <ns> <threads>"""
import json, os, sys, time
import numpy as np
from rdkit import Chem
from meeko import PDBQTMolecule, RDKitMolCreate
from openmm import app, openmm, unit, XmlSerializer
import openmm.app.modeller as _mod; _mod.deepcopy = lambda x, memo=None: x  # numpy>=2 deepcopy unit bug workaround
from openff.toolkit import Molecule, ForceField as OFFForceField

rec, lig, tag, ns, nth = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5])
PREP, POSE, OUT = "/app/data/prepared", "/app/data/docking/poses", "/app/data/md"
os.makedirs(OUT, exist_ok=True)
t0 = time.time()

pm = PDBQTMolecule.from_file(f"{POSE}/{tag}.pdbqt", skip_typing=True)
mols = RDKitMolCreate.from_pdbqt_mol(pm, only_cluster_leads=False)
rd = Chem.Mol(mols[0]); rd.RemoveAllConformers()
rd.AddConformer(Chem.Conformer(mols[0].GetConformer(0)), assignId=True)  # top-ranked pose
rd = Chem.AddHs(rd, addCoords=True)
rd = Chem.AddHs(rd, addCoords=True)
offmol = Molecule.from_rdkit(rd)
offmol.assign_partial_charges("mmff94")  # AM1-BCC needs AmberTools, unavailable here
lig_sys = OFFForceField("openff-2.1.1.offxml").create_interchange(
    offmol.to_topology(), charge_from_molecules=[offmol]).to_openmm_system()

prot = app.PDBFile(f"{PREP}/receptors/{rec}.pdb")
newtop = prot.topology; pos = unit.Quantity(np.asarray(prot.positions.value_in_unit(unit.nanometer), dtype=float), unit.nanometer)
# ligand atoms are appended AFTER solvation so the amber templates only see protein + water
lig_xyz = np.array([[rd.GetConformer().GetAtomPosition(i).x, rd.GetConformer().GetAtomPosition(i).y,
                     rd.GetConformer().GetAtomPosition(i).z] for i in range(rd.GetNumAtoms())]) * 0.1
modeller = app.Modeller(newtop, pos)
ff = app.ForceField("amber14-all.xml", "amber14/tip3p.xml")
P_ = np.asarray(prot.positions.value_in_unit(unit.nanometer), dtype=float)
box = tuple(float(x + 2.0) for x in (P_.max(0) - P_.min(0)))  # 1.0 nm padding each side
modeller.addSolvent(ff, boxSize=box, ionicStrength=0.15 * unit.molar)
nProt = modeller.topology.getNumAtoms()
sys_p = ff.createSystem(modeller.topology, nonbondedMethod=app.PME, nonbondedCutoff=1.0 * unit.nanometer,
                        constraints=app.HBonds, rigidWater=True)
lnb = [f for f in lig_sys.getForces() if isinstance(f, openmm.NonbondedForce)][0]
nb = [f for f in sys_p.getForces() if isinstance(f, openmm.NonbondedForce)][0]
# amber14 (NonbondedForce default) and SMIRNOFF 2.1.1 (vdW combining_rules="lorentz-berthelot")
# share Lorentz-Berthelot combining and 1-4 scaling 0.5, so cross terms are consistent
nL = lig_sys.getNumParticles(); nP = nProt + nL
for i in range(nL):
    sys_p.addParticle(lig_sys.getParticleMass(i))
    q, s, e = lnb.getParticleParameters(i)
    nb.addParticle(q, s, e)
for i in range(lnb.getNumExceptions()):
    a, b, q, s, e = lnb.getExceptionParameters(i)
    nb.addException(nProt + a, nProt + b, q, s, e, replace=True)
for f in lig_sys.getForces():
    if isinstance(f, openmm.NonbondedForce):
        continue
    sys_p.addForce(XmlSerializer.deserialize(XmlSerializer.serialize(f)))
# full topology (for residue labels only)
fulltop = app.Topology()
for chain in modeller.topology.chains():
    c = fulltop.addChain()
    for res in chain.residues():
        r = fulltop.addResidue(res.name, c, res.id)
        for a in res.atoms():
            fulltop.addAtom(a.name, a.element, r)
lc = fulltop.addChain(); lr = fulltop.addResidue("LIG", lc)
for a in rd.GetAtoms():
    fulltop.addAtom(a.GetSymbol(), app.element.Element.getByAtomicNumber(a.GetAtomicNum()), lr)
assert fulltop.getNumAtoms() == nP
atoms = list(fulltop.atoms())

plat = openmm.Platform.getPlatformByName("CPU")
integ = openmm.LangevinIntegrator(300 * unit.kelvin, 1 / unit.picosecond, 0.002 * unit.picoseconds)
sim = app.Simulation(fulltop, sys_p, integ, plat, {"Threads": str(nth)})
_pp = modeller.positions.value_in_unit(unit.nanometer)
_pp = np.asarray(_pp, dtype=float)
sim.context.setPositions(np.concatenate([_pp, lig_xyz]) * unit.nanometer)
pos0 = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
nProt = nP - nL
heavy = np.array([atoms[i].element.symbol != "H" for i in range(nProt, nP)])
resid = np.array([f"{a.residue.name}{a.residue.id}" for a in fulltop.atoms()])
ca = np.array([a.index for a in fulltop.atoms() if a.index < nProt and a.residue.name != "HOH" and a.name == "CA" and a.name == "CA"])
isLigPolar = np.array([atoms[i].element.symbol in ("N", "O") for i in range(nProt, nP)])
isProtPolar = np.array([atoms[i].element.symbol in ("N", "O", "S") for i in range(nProt)])
q = np.array([nb.getParticleParameters(i)[0].value_in_unit(unit.elementary_charge) for i in range(nP)])
sig = np.array([nb.getParticleParameters(i)[1].value_in_unit(unit.nanometer) for i in range(nP)]) * 10
eps = np.array([nb.getParticleParameters(i)[2].value_in_unit(unit.kilocalorie_per_mole) for i in range(nP)])

def aligned():
    x = sim.context.getState(getPositions=True).getPositions(asNumpy=True).value_in_unit(unit.angstrom)
    P, Q = x[ca], pos0[ca]
    Hm = (P - P.mean(0)).T @ (Q - Q.mean(0)); U, S, Vt = np.linalg.svd(Hm)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); Rm = Vt.T @ np.diag([1, 1, d]) @ U.T
    return (x - P.mean(0)) @ Rm.T + Q.mean(0)

def lig_rmsd(x):
    return float(np.sqrt(((x[nProt:nP][heavy] - pos0[nProt:nP][heavy]) ** 2).sum(1).mean()))

def cross_energy():
    """in-vacuum LJ + Coulomb energy between ligand and protein atoms (no solvation), per-residue sums"""
    x = aligned()
    LJ = np.zeros(nProt); CO = np.zeros(nProt)
    for i in range(nProt, nP):
        d = np.linalg.norm(x[:nProt] - x[i], axis=1)
        s = 0.5 * (sig[i] + sig[:nProt]); e = np.sqrt(eps[i] * eps[:nProt])
        LJ += 4 * e * ((s / d) ** 12 - (s / d) ** 6); CO += 332.0637 * q[i] * q[:nProt] / d
    decomp = {r: float((LJ + CO)[resid == r].sum()) for r in np.unique(resid) if (LJ + CO)[resid == r].sum() < -0.5}
    return float(LJ.sum() + CO.sum()), float(LJ.sum()), float(CO.sum()), decomp

def polar_contacts(x):
    out = set()
    for i in np.where(isLigPolar)[0]:
        d = np.linalg.norm(x[:nProt][isProtPolar] - x[nProt + i], axis=1)
        for j in np.where(d < 3.5)[0]:
            out.add(f"{rd.GetAtomWithIdx(int(i)).GetSymbol()}{int(i)}-{resid[:nProt][isProtPolar][j]}")
    return out

# (1) minimisation: ligand heavy atoms restrained to the docked pose, then free
res = openmm.CustomExternalForce("k*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
res.addGlobalParameter("k", 10.0 * unit.kilocalorie_per_mole / unit.angstrom**2)
for n in ("x0", "y0", "z0"):
    res.addPerParticleParameter(n)
for i in np.where(heavy)[0]:
    res.addParticle(nProt + int(i), pos0[nProt + i])
sys_p.addForce(res); sim.context.reinitialize(preserveState=True)
sim.minimizeEnergy(maxIterations=600)
sys_p.removeForce(sys_p.getNumForces() - 1); sim.context.reinitialize(preserveState=True)
sim.minimizeEnergy(maxIterations=600)
xm = aligned(); drift_min = lig_rmsd(xm); E_min = cross_energy()
print(f"minimised in {time.time()-t0:.0f}s: drift={drift_min:.2f} A, E_int={E_min[0]:.1f} kcal/mol "
      f"(LJ {E_min[1]:.1f}, Coul {E_min[2]:.1f})", flush=True)
print("top residues:", [(k, round(v, 1)) for k, v in sorted(E_min[3].items(), key=lambda kv: kv[1])[:12]], flush=True)

frames, contacts = [], []
if ns > 0:
    sim.context.setVelocitiesToTemperature(300 * unit.kelvin, 1234)
    every = 2500  # 5 ps
    for k in range(int(ns * 1000 / 5)):
        sim.step(every)
        x = aligned()
        frames.append(dict(t_ps=5 * (k + 1), lig_rmsd=lig_rmsd(x)))
        contacts.append(polar_contacts(x))
        print(f"t={5*(k+1)} ps lig_rmsd={frames[-1]['lig_rmsd']:.2f} A  E_int={cross_energy()[0]:.1f}  "
              f"({time.time()-t0:.0f}s)", flush=True)
occ = {}
for s in contacts:
    for x in s:
        occ[x] = occ.get(x, 0) + 1 / max(1, len(contacts))
json.dump(dict(receptor=rec, ligand=lig, pose=tag, charge_model="mmff94", solvent="TIP3P PME",
               drift_after_min_A=drift_min, E_int_min=E_min[0], E_LJ_min=E_min[1], E_coul_min=E_min[2],
               top_residues=sorted(E_min[3].items(), key=lambda kv: kv[1])[:15],
               lig_rmsd_mean_A=float(np.mean([f["lig_rmsd"] for f in frames])) if frames else None,
               lig_rmsd_max_A=float(np.max([f["lig_rmsd"] for f in frames])) if frames else None,
               frames=frames, polar_contact_occupancy=dict(sorted(occ.items(), key=lambda kv: -kv[1]))),
          open(f"{OUT}/{tag}_ff.json", "w"), indent=1)
print("done", flush=True)
