import csv
from itertools import permutations
from pathlib import Path
from statistics import correlation

def read_by_mutant(path):
    with Path(path).open(newline="") as file:
        return {row["mutant"]: row for row in csv.DictReader(file)}

lit = read_by_mutant("data/literature/eriksson_1992.csv")
tda = read_by_mutant("results/local_persistence_8A.csv")
if lit.keys() != tda.keys() or len(lit) != 6:
    raise ValueError("Expected the same six mutants in both files.")

mutants = sorted(lit)
loss = [float(lit[m]["stability_loss_kcal_mol"]) for m in mutants]
metrics = [
    ("Volume increase", [float(lit[m]["cavity_volume_increase_A3"]) for m in mutants], 0.883),
    ("Local persistence change", [float(tda[m]["delta_P_A"]) for m in mutants], 0.029),
]

with Path("results/exact_rank_tests.csv").open("w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["metric", "spearman_rho", "as_or_more_extreme",
                     "total_permutations", "two_sided_p"])
    for label, values, expected in metrics:
        observed = correlation(values, loss, method="ranked")
        if round(observed, 3) != expected:
            raise ValueError(f"{label}: unexpected correlation {observed}")

        extreme = 0
        total = 0
        for permuted_loss in permutations(loss):
            rho = correlation(values, permuted_loss, method="ranked")
            extreme += abs(rho) >= abs(observed) - 1e-12
            total += 1

        p = extreme / total
        writer.writerow([label, observed, extreme, total, p])
        print(f"{label}: rho = {observed:+.3f}, "
              f"{extreme}/{total} permutations, two-sided p = {p:.4f}")
