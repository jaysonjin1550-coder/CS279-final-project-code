import csv
from pathlib import Path

import numpy as np

from check_peak_locations import fit_reference_to_mutant
from local_persistence import pairs, structure_voids

def read_atoms(pdb):
    with Path(f"data/processed/{pdb}_atoms.csv").open() as file:
        return {
            (int(row["number"]), row["insertion_code"], row["atom"]):
                np.array([float(row[k]) for k in ("x", "y", "z")])
            for row in csv.DictReader(file)
        }

output = Path("results/vacated_voids.csv")
with output.open("w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["mutant", "removed_atoms", "atoms_inside", "tied_candidates",
                     "persistence_A", "death_radius_A", "inside_atom_names",
                     "center_x_A", "center_y_A", "center_z_A"])

    print("\nMutant   Inside/removed   Tied candidates   Persistence (Å)   Inside atoms")
    for mutant, ref, mut, site in pairs:
        ref_atoms = read_atoms(ref)
        mut_atoms = read_atoms(mut)
        removed = sorted(k for k in ref_atoms.keys() - mut_atoms.keys()
                         if k[:2] == (site, ""))
        if not removed:
            raise ValueError(f"No removed atom centers found for {mutant}")

        x0, y0, rotation, _, _ = fit_reference_to_mutant(ref, mut, site)
        aligned = (np.array([ref_atoms[k] for k in removed]) - x0) @ rotation + y0
        points = np.array(list(mut_atoms.values()))
        _, voids = structure_voids(mut)

        candidates = []
        for persistence, center in voids:
            # The empty sphere extends to the nearest mutant protein atom center.
            radius = np.linalg.norm(points - center, axis=1).min()
            distances = np.linalg.norm(aligned - center, axis=1)
            inside = [k[2] for k, d in zip(removed, distances) if d < radius - 1e-6]
            if inside:
                candidates.append((len(inside), persistence, radius, inside, center))

        if not candidates:
            writer.writerow([mutant, len(removed), 0, 0, "", "", "", "", "", ""])
            print(f"{mutant:<7}  0/{len(removed)}              0               —       no overlap")
            continue

        count, persistence, radius, names, center = max(
            candidates, key=lambda item: (item[0], item[1])
        )
        tied = sum(item[0] == count for item in candidates)
        labels = ",".join(names)
        writer.writerow([mutant, len(removed), count, tied, persistence,
                         radius, labels, *center])
        print(f"{mutant:<7}  {count}/{len(removed):<12} {tied:>5} "
              f"{persistence:>19.3f}   {labels}")
