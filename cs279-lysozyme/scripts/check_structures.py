from pathlib import Path
import subprocess

raw = Path("data/raw")
raw.mkdir(parents=True, exist_ok=True)

# Mutant, mutant PDB, reference PDB, site, original amino acid
pairs = [
    ("L46A",  "1L67", "1L63",  46, "LEU"),
    ("L99A",  "1L90", "1L63",  99, "LEU"),
    ("L118A", "1CVK", "1L63", 118, "LEU"),
    ("L121A", "200L", "1L63", 121, "LEU"),
    ("L133A", "1L69", "2LZM", 133, "LEU"),
    ("F153A", "1L85", "1L63", 153, "PHE"),
]

def chain_a_residues(pdb_id):
    path = raw / f"{pdb_id}.pdb"
    if not path.exists():
        temp = path.with_suffix(".part")
        subprocess.run([
            "curl", "--fail", "--silent", "--show-error", "--location",
            "--retry", "2", f"https://files.rcsb.org/download/{pdb_id}.pdb",
            "--output", str(temp),
        ], check=True)
        temp.replace(path)

    residues = {}
    for line in path.read_text().splitlines():
        if line.startswith("ENDMDL"):
            break
        if (line.startswith("ATOM  ") and line[21] == "A"
                and line[12:16].strip() == "CA" and line[26] == " "):
            residues[int(line[22:26])] = line[17:20].strip()
    return residues

print("Mutant  PDB pair     Site check  Background 54/97 (ref -> mutant)  Result")
for name, pdb, ref, site, original in pairs:
    r = chain_a_residues(ref)
    m = chain_a_residues(pdb)
    before, after = r.get(site, "?"), m.get(site, "?")
    ref_bg = (r.get(54, "?"), r.get(97, "?"))
    mut_bg = (m.get(54, "?"), m.get(97, "?"))
    expected_bg = ("CYS", "CYS") if name == "L133A" else ("THR", "ALA")
    passed = (before, after) == (original, "ALA") and ref_bg == mut_bg == expected_bg
    print(f"{name:<7} {ref}/{pdb}    {before}->{after}    "
          f"{'/'.join(ref_bg)} -> {'/'.join(mut_bg)}               "
          f"{'OK' if passed else 'CHECK'}")
