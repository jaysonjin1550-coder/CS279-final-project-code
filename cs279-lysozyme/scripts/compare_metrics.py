import csv
from statistics import correlation

def read_by_mutant(path):
    with open(path, newline="") as file:
        rows = list(csv.DictReader(file))
    records = {row["mutant"]: row for row in rows}
    if len(records) != len(rows):
        raise ValueError(f"Duplicate mutant in {path}")
    return records

lit = read_by_mutant("data/literature/eriksson_1992.csv")
tda = read_by_mutant("results/local_persistence_8A.csv")

if lit.keys() != tda.keys() or len(lit) != 6:
    raise ValueError(f"Check mutant names: literature={sorted(lit)}, TDA={sorted(tda)}")

mutants = sorted(lit)
loss = [float(lit[m]["stability_loss_kcal_mol"]) for m in mutants]
volume = [float(lit[m]["cavity_volume_increase_A3"]) for m in mutants]
persistence = [float(tda[m]["delta_P_A"]) for m in mutants]

print(f"Matched mutants: {len(mutants)}")
for label, values in [("Volume increase", volume), ("Local persistence change", persistence)]:
    rho = correlation(values, loss, method="ranked")
    print(f"{label} vs stability loss: Spearman rho = {rho:+.3f}")
