import sys
import csv
from pathlib import Path

for pdb_id in (sys.argv[1:] or ["1L63", "1L90"]):
    source = Path(f"data/raw/{pdb_id}.pdb")
    output = Path(f"data/processed/{pdb_id}_atoms.csv")
    atoms = []

    for line in source.read_text().splitlines():
        if line.startswith("ENDMDL"):
            break
        if not line.startswith("ATOM  ") or line[21] != "A":
            continue
        if line[16] not in (" ", "A"):
            continue
        element = line[76:78].strip()
        if element in ("H", "D"):
            continue

        atoms.append({
            "residue": line[17:20].strip(),
            "number": int(line[22:26]),
            "insertion_code": line[26].strip(),
            "atom": line[12:16].strip(),
            "element": element,
            "x": float(line[30:38]),
            "y": float(line[38:46]),
            "z": float(line[46:54]),
        })

    if not atoms:
        raise ValueError(f"No chain A protein atoms found in {source}")

    with output.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=atoms[0].keys())
        writer.writeheader()
        writer.writerows(atoms)

    site = [a["atom"] for a in atoms if a["number"] == 99 and not a["insertion_code"]]
    print(f"{pdb_id}: saved {len(atoms)} atoms to {output}")
    print(f"  Residue 99 ({len(site)} atoms): {', '.join(site)}")
