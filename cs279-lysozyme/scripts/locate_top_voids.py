import csv
from math import sqrt
from pathlib import Path

import gudhi
import numpy as np

for pdb_id in ("1L63", "1L90"):
    with Path(f"data/processed/{pdb_id}_atoms.csv").open() as file:
        atoms = list(csv.DictReader(file))

    points = np.array([
        [float(atom[k]) for k in ("x", "y", "z")] for atom in atoms
    ])
    cb_index, = (
        i for i, atom in enumerate(atoms)
        if atom["number"] == "99" and atom["insertion_code"] == ""
        and atom["atom"] == "CB"
    )

    alpha = gudhi.AlphaComplex(points=points)
    tree = alpha.create_simplex_tree()
    tree.compute_persistence()

    voids = []
    for birth, death in tree.persistence_pairs():
        if len(birth) == 3 and len(death) == 4:
            death_radius = sqrt(tree.filtration(death))
            persistence = death_radius - sqrt(tree.filtration(birth))
            voids.append((persistence, death_radius, death))

    voids.sort(key=lambda v: v[0], reverse=True)
    print(f"\n{pdb_id}")
    print("Rank  Persistence (Å)  Distance to residue 99 CB (Å)")
    for rank, (persistence, death_radius, death) in enumerate(voids[:3], 1):
        vertices = np.array([alpha.get_point(v) for v in death])
        offsets = vertices[1:] - vertices[0]
        offset_to_center = np.linalg.solve(
            2 * offsets, np.sum(offsets**2, axis=1)
        )
        center = vertices[0] + offset_to_center

        # The distance to each vertex should reproduce GUDHI's death radius.
        assert np.allclose(np.linalg.norm(vertices - center, axis=1), death_radius)
        distance = np.linalg.norm(center - points[cb_index])
        print(f"{rank:>4}  {persistence:>15.3f}  {distance:>29.3f}")
