from dock import *

# use chain A observed atoms; allow omission of incomplete residues and check distances
p = "4W9X"
lines = Path("raw/4W9X.pdb").read_text().splitlines()
ctr = np.mean(
    [
        list(map(float, s[30:54].split()))
        for s in lines
        if s.startswith("HETATM") and s[17:20] == "3JW"
    ],
    axis=0,
)
built = Path("dock/4W9X_built.pdb")
if not built.exists():
    try:
        protein(p, "3JW")
    except sp.CalledProcessError:
        pass
res = sp.run(
    [
        str(Path.home() / ".local/bin/mk_prepare_receptor.py"),
        "--read_pdb",
        "dock/4W9X.pdb",
        "-o",
        "dock/4W9X",
        "-p",
        "-a",
    ],
    capture_output=True,
    text=True,
)
Path("logs/4W9X_control.prep").write_text(res.stdout + res.stderr)
res.check_returncode()
print(ctr, flush=True)
for seed in [221, 547, 819]:
    run((p, "baricitinib", seed, ctr))
# Sensitivity: rebuild side chains except badly placed PDBFixer atoms in distant residues 147 and 342.
s = built.read_text().splitlines()
Path("dock/BMPbuilt.pdb").write_text(
    "\n".join(
        line
        for line in s
        if " OXT " not in line
        and (
            "GLN A 147" not in line
            or line[12:16].strip() in ["N", "C", "O", "CA", "CB"]
        )
    )
    + "\n"
)
res = sp.run(
    [
        str(Path.home() / ".local/bin/mk_prepare_receptor.py"),
        "--read_pdb",
        "dock/BMPbuilt.pdb",
        "-o",
        "dock/BMPbuilt",
        "-p",
        "-a",
    ],
    capture_output=True,
    text=True,
)
Path("logs/BMPbuilt.prep").write_text(res.stdout + res.stderr)
res.check_returncode()
for seed in [221, 547, 819]:
    run(("BMPbuilt", "baricitinib", seed, ctr))
