import csv
from math import sqrt
from pathlib import Path

import gudhi

for pdb_id in ("1L63", "1L90"):
    source = Path(f"data/processed/{pdb_id}_atoms.csv")
    with source.open() as file:
        points = [
            [float(row["x"]), float(row["y"]), float(row["z"])]
            for row in csv.DictReader(file)
        ]

    tree = gudhi.AlphaComplex(points=points).create_simplex_tree()
    tree.compute_persistence()

    voids = []
    for birth_sq, death_sq in tree.persistence_intervals_in_dimension(2):
        birth = sqrt(birth_sq)
        death = sqrt(death_sq)
        voids.append((birth, death, death - birth))

    voids.sort(key=lambda v: v[2], reverse=True)

    output = Path(f"results/{pdb_id}_voids.csv")
    with output.open("w", newline="") as file:
        writer = csv.writer(file)
        writer.writerow(["birth_A", "death_A", "persistence_A"])
        writer.writerows(voids)

    print(f"\n{pdb_id}: {len(voids)} H2 intervals")
    print("Rank  Birth (Å)  Death (Å)  Persistence (Å)")
    for rank, (birth, death, persistence) in enumerate(voids[:3], start=1):
        print(f"{rank:>4}  {birth:>9.3f}  {death:>9.3f}  {persistence:>15.3f}")
