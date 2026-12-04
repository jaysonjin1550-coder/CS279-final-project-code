import csv
from pathlib import Path

import numpy as np
from local_persistence import pairs, structure_voids

PEAK_RADIUS = 8.0
ALIGN_RADIUS = 12.0

def backbone(pdb):
    path = Path(f"data/processed/{pdb}_atoms.csv")
    with path.open(newline="") as file:
        return {
            (int(row["number"]), row["insertion_code"]):
                np.array([float(row[k]) for k in ("x", "y", "z")])
            for row in csv.DictReader(file) if row["atom"] == "CA"
        }

def selected_peak(pdb, site):
    cb, voids = structure_voids(pdb)
    nearby = [(p, center) for p, center in voids
              if np.linalg.norm(center - cb[site]) <= PEAK_RADIUS]
    if not nearby:
        raise ValueError(f"No eligible void for {pdb} at residue {site}")
    return max(nearby, key=lambda item: item[0])

def fit_reference_to_mutant(ref, mut, site):
    a, b = backbone(ref), backbone(mut)
    site_key = (site, "")
    keys = sorted(k for k in a.keys() & b.keys()
                  if k != site_key
                  and np.linalg.norm(a[k] - a[site_key]) <= ALIGN_RADIUS)
    x = np.array([a[k] for k in keys])
    y = np.array([b[k] for k in keys])
    if len(keys) < 3 or np.linalg.matrix_rank(x - x.mean(axis=0)) < 2:
        raise ValueError(f"Insufficient backbone landmarks for {ref}/{mut}")

    x0, y0 = x.mean(axis=0), y.mean(axis=0)
    u, _, vt = np.linalg.svd((x - x0).T @ (y - y0))
    u[:, -1] *= np.sign(np.linalg.det(u @ vt))
    rotation = u @ vt
    aligned = (x - x0) @ rotation + y0
    rmsd = np.sqrt(np.mean(np.sum((aligned - y)**2, axis=1)))
    return x0, y0, rotation, len(keys), rmsd

path = Path("results/peak_location_check.csv")
with path.open("w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["mutant", "alignment_CA_count", "alignment_RMSD_A",
                     "ref_P_A", "mut_P_A", "center_separation_A"])
    print("Mutant   CA count   Fit RMSD   Ref P   Mut P   Center separation (Å)")
    for mutant, ref, mut, site in pairs:
        ref_p, ref_center = selected_peak(ref, site)
        mut_p, mut_center = selected_peak(mut, site)
        x0, y0, rotation, count, rmsd = fit_reference_to_mutant(ref, mut, site)
        ref_center_aligned = (ref_center - x0) @ rotation + y0
        separation = np.linalg.norm(ref_center_aligned - mut_center)
        writer.writerow([mutant, count, rmsd, ref_p, mut_p, separation])
        print(f"{mutant:<7} {count:>8}   {rmsd:>8.3f}  {ref_p:>6.3f}"
              f"  {mut_p:>6.3f}   {separation:>10.3f}")
