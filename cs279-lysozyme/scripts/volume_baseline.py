import csv
from statistics import correlation

with open("data/literature/eriksson_1992.csv", newline="") as file:
    rows = list(csv.DictReader(file))

rows.sort(key=lambda row: float(row["cavity_volume_increase_A3"]))
volumes = [float(row["cavity_volume_increase_A3"]) for row in rows]
losses = [float(row["stability_loss_kcal_mol"]) for row in rows]

print("Mutant   Volume increase (Å³)   Stability loss (kcal/mol)")
for row, volume, loss in zip(rows, volumes, losses):
    print(f"{row['mutant']:<7}  {volume:>19.1f}   {loss:>25.1f}")

rho = correlation(volumes, losses, method="ranked")
print(f"\nSpearman rho = {rho:.3f} (n = {len(rows)})")
