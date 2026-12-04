import csv
from statistics import correlation
import local_persistence as lp

with open("data/literature/eriksson_1992.csv", newline="") as file:
    literature = {row["mutant"]: row for row in csv.DictReader(file)}

with open("results/local_persistence_8A.csv", newline="") as file:
    original = {row["mutant"]: float(row["delta_P_A"]) for row in csv.DictReader(file)}

with open("results/cutoff_sensitivity.csv", "w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["cutoff_A", "mutant", "ref_P_A", "mut_P_A", "delta_P_A",
                     "ref_distance_A", "mut_distance_A"])

    print("Cutoff   Persistence rho   Volume rho   Sites with a void in both structures")
    for cutoff in (6.0, 8.0, 10.0):
        lp.CUTOFF = cutoff
        deltas, losses, volumes = [], [], []
        both = 0

        for mutant, ref, structure, site in lp.pairs:
            ref_p, rd = lp.local_peak(ref, site)
            mut_p, md = lp.local_peak(structure, site)
            delta = mut_p - ref_p
            if cutoff == 8.0 and abs(delta - original[mutant]) > 1e-8:
                raise ValueError(f"8 Å result differs from Step 13 for {mutant}")

            writer.writerow([cutoff, mutant, ref_p, mut_p, delta, rd, md])
            both += int(rd is not None and md is not None)
            deltas.append(delta)
            losses.append(float(literature[mutant]["stability_loss_kcal_mol"]))
            volumes.append(float(literature[mutant]["cavity_volume_increase_A3"]))

        rho_p = correlation(deltas, losses, method="ranked")
        rho_v = correlation(volumes, losses, method="ranked")
        print(f"{cutoff:>4.0f} Å   {rho_p:>15.3f}   {rho_v:>10.3f}   {both}/6")
