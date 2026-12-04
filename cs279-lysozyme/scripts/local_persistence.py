import csv
from functools import cache
from math import sqrt
from pathlib import Path

import gudhi
import numpy as np

CUTOFF = 8.0  # Å from the mutation site's CB atom

pairs = [
    ("L46A",  "1L63", "1L67",  46),
    ("L99A",  "1L63", "1L90",  99),
    ("L118A", "1L63", "1CVK", 118),
    ("L121A", "1L63", "200L", 121),
    ("L133A", "2LZM", "1L69", 133),
    ("F153A", "1L63", "1L85", 153),
]

@cache
def structure_voids(pdb):
    with open(f"data/processed/{pdb}_atoms.csv", newline="") as file:
        atoms = list(csv.DictReader(file))
    points = np.array([[float(a[k]) for k in ("x", "y", "z")] for a in atoms])
    cb = {
        int(a["number"]): point for a, point in zip(atoms, points)
        if a["atom"] == "CB" and a["insertion_code"] == ""
    }

    alpha = gudhi.AlphaComplex(points=points)
    tree = alpha.create_simplex_tree()
    tree.compute_persistence()

    voids = []
    for birth, death in tree.persistence_pairs():
        if len(birth) != 3 or len(death) != 4:
            continue
        persistence = sqrt(tree.filtration(death)) - sqrt(tree.filtration(birth))
        vertices = np.array([alpha.get_point(v) for v in death])
        offsets = vertices[1:] - vertices[0]
        center = vertices[0] + np.linalg.solve(2 * offsets, (offsets**2).sum(axis=1))
        voids.append((persistence, center))
    return cb, voids

def local_peak(pdb, site):
    cb, voids = structure_voids(pdb)
    candidates = []
    for persistence, center in voids:
        distance = float(np.linalg.norm(center - cb[site]))
        if distance <= CUTOFF:
            candidates.append((persistence, distance))
    if not candidates:
        return 0.0, None  # No observed local interval under this rule
    return max(candidates, key=lambda item: item[0])

if __name__ == "__main__":
    results = []
    for mutant, reference, structure, site in pairs:
        ref_p, ref_dist = local_peak(reference, site)
        mut_p, mut_dist = local_peak(structure, site)
        results.append([mutant, ref_p, mut_p, mut_p - ref_p, ref_dist, mut_dist])
    
    output = Path("results/local_persistence_8A.csv")
    output.parent.mkdir(exist_ok=True)
    with output.open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["mutant", "ref_P_A", "mut_P_A", "delta_P_A",
                         "ref_distance_to_CB_A", "mut_distance_to_CB_A"])
        writer.writerows(results)
    
    print("Mutant   Ref P   Mut P   Delta P   Ref dist   Mut dist  (Å)")
    for mutant, ref_p, mut_p, delta, ref_dist, mut_dist in results:
        rd = "none" if ref_dist is None else f"{ref_dist:.3f}"
        md = "none" if mut_dist is None else f"{mut_dist:.3f}"
        print(f"{mutant:<7} {ref_p:6.3f}  {mut_p:6.3f}  {delta:+8.3f}  {rd:>9}  {md:>9}")
