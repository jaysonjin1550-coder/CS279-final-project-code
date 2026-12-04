import csv
from math import sqrt
from pathlib import Path

import gudhi
import numpy as np

def load_atoms(pdb_id):
    with Path(f"data/processed/{pdb_id}_atoms.csv").open() as file:
        return {
            (row["number"], row["insertion_code"], row["atom"]):
                np.array([float(row[k]) for k in ("x", "y", "z")])
            for row in csv.DictReader(file)
        }

ref = load_atoms("1L63")
mut = load_atoms("1L90")

# Fit the reference backbone onto the mutant backbone.
shared = sorted(k for k in ref.keys() & mut.keys() if k[2] == "CA")
x = np.array([ref[k] for k in shared])
y = np.array([mut[k] for k in shared])
x_mean, y_mean = x.mean(axis=0), y.mean(axis=0)
u, _, vt = np.linalg.svd((x - x_mean).T @ (y - y_mean))
u[:, -1] *= np.sign(np.linalg.det(u @ vt))
rotation = u @ vt

def align(point):
    return (point - x_mean) @ rotation + y_mean

rmsd = np.sqrt(np.mean(np.sum((align(x) - y)**2, axis=1)))
print(f"Backbone alignment: {len(shared)} CA atoms, RMSD = {rmsd:.3f} Å")

# Recover the longest-lived H2 feature in the mutant.
alpha = gudhi.AlphaComplex(points=np.array(list(mut.values())))
tree = alpha.create_simplex_tree()
tree.compute_persistence()
voids = [
    (sqrt(tree.filtration(death)) - sqrt(tree.filtration(birth)), death)
    for birth, death in tree.persistence_pairs()
    if len(birth) == 3 and len(death) == 4
]
persistence, death = max(voids, key=lambda item: item[0])
radius = sqrt(tree.filtration(death))
vertices = np.array([alpha.get_point(v) for v in death])
offsets = vertices[1:] - vertices[0]
center = vertices[0] + np.linalg.solve(2 * offsets, np.sum(offsets**2, axis=1))

print(f"Mutant void: persistence = {persistence:.3f} Å, death radius = {radius:.3f} Å")
for name in ("CG", "CD1", "CD2"):
    distance = np.linalg.norm(align(ref["99", "", name]) - center)
    position = "inside" if distance < radius else "outside"
    print(f"Reference LEU 99 {name}: {distance:.3f} Å from center ({position})")
