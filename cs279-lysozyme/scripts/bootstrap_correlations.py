import csv
from itertools import product
from pathlib import Path
from statistics import correlation

import numpy as np

def read_by_mutant(path):
    with Path(path).open(newline="") as file:
        return {row["mutant"]: row for row in csv.DictReader(file)}

lit = read_by_mutant("data/literature/eriksson_1992.csv")
tda = read_by_mutant("results/local_persistence_8A.csv")
if lit.keys() != tda.keys() or len(lit) != 6:
    raise ValueError("Expected the same six mutants in both files.")

mutants = sorted(lit)
loss = [float(lit[m]["stability_loss_kcal_mol"]) for m in mutants]
metrics = {
    "Volume increase": [float(lit[m]["cavity_volume_increase_A3"]) for m in mutants],
    "Local persistence change": [float(tda[m]["delta_P_A"]) for m in mutants],
}
samples = {name: [] for name in metrics}
n = len(mutants)

for indices in product(range(n), repeat=n):
    y = [loss[i] for i in indices]
    if len(set(y)) < 2:
        continue  # Correlation is undefined when every stability loss is equal.
    for name, values in metrics.items():
        x = [values[i] for i in indices]
        if len(set(x)) >= 2:
            samples[name].append(correlation(x, y, method="ranked"))

with Path("results/bootstrap_correlations.csv").open("w", newline="") as file:
    writer = csv.writer(file)
    writer.writerow(["metric", "observed_rho", "lower_95", "upper_95",
                     "valid_resamples", "total_resamples"])
    for name, values in metrics.items():
        observed = correlation(values, loss, method="ranked")
        low, high = np.quantile(samples[name], [0.025, 0.975])
        valid = len(samples[name])
        writer.writerow([name, observed, low, high, valid, n**n])
        print(f"{name}: rho = {observed:+.3f}, "
              f"95% percentile interval [{low:+.3f}, {high:+.3f}], "
              f"{valid}/{n**n} valid resamples")
