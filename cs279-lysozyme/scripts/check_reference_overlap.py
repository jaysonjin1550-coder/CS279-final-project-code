import csv
from math import pi
from pathlib import Path

import numpy as np

from check_peak_locations import fit_reference_to_mutant
from local_persistence import pairs, structure_voids


def sphere_iou(r, s, d):
    """Intersection over union for spheres of radii r and s, distance d apart."""
    if d >= r + s:
        return 0.0
    if d <= abs(r - s):
        return (min(r, s) / max(r, s)) ** 3
    intersection = pi * (r + s - d)**2 * (
        d*d + 2*d*(r + s) - 3*(r - s)**2
    ) / (12*d)
    total = (4*pi/3) * (r**3 + s**3)
    return intersection / (total - intersection)


with Path("results/vacated_voids.csv").open() as file:
    selected = {row["mutant"]: row for row in csv.DictReader(file)}

with Path("results/reference_overlap.csv").open("w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["mutant", "overlapping_reference_spheres", "best_IoU",
                     "second_IoU", "best_center_distance_A", "best_ref_P_A",
                     "selected_mut_P_A", "best_ref_radius_A", "mut_radius_A"])
    print("\nMutant   Overlaps   Best IoU   Second IoU   Center dist (Å)   Ref P   Mut P")

    for mutant, ref, mut, site in pairs:
        row = selected[mutant]
        if int(row["atoms_inside"]) == 0:
            writer.writerow([mutant] + [""] * 8)
            print(f"{mutant:<7}  no selected mutant sphere")
            continue

        center = np.array([float(row[f"center_{axis}_A"]) for axis in "xyz"])
        mut_radius = float(row["death_radius_A"])
        mut_p = float(row["persistence_A"])
        x0, y0, rotation, _, _ = fit_reference_to_mutant(ref, mut, site)

        # Bring the mutant center into the reference coordinate system.
        target = (center - y0) @ rotation.T + x0
        with Path(f"data/processed/{ref}_atoms.csv").open() as atom_file:
            points = np.array([[float(a[k]) for k in ("x", "y", "z")]
                               for a in csv.DictReader(atom_file)])

        _, ref_voids = structure_voids(ref)
        matches = []
        for ref_p, ref_center in ref_voids:
            distance = np.linalg.norm(ref_center - target)
            ref_radius = np.linalg.norm(points - ref_center, axis=1).min()
            score = sphere_iou(ref_radius, mut_radius, distance)
            if score > 0:
                matches.append((score, distance, ref_p, ref_radius))

        matches.sort(key=lambda item: item[0], reverse=True)
        if not matches:
            writer.writerow([mutant, 0, 0, "", "", "", mut_p, "", mut_radius])
            print(f"{mutant:<7}  0          no overlapping reference sphere")
            continue

        best, distance, ref_p, ref_radius = matches[0]
        second = matches[1][0] if len(matches) > 1 else None
        writer.writerow([mutant, len(matches), best, second, distance,
                         ref_p, mut_p, ref_radius, mut_radius])
        runner = f"{second:.3f}" if second is not None else "—"
        print(f"{mutant:<7} {len(matches):>8}   {best:>8.3f}   {runner:>10} "
              f"  {distance:>15.3f}   {ref_p:>5.3f}   {mut_p:>5.3f}")
