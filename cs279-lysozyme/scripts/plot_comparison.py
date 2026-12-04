import csv
from pathlib import Path
from statistics import correlation

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def read_by_mutant(path):
    with open(path, newline="") as file:
        return {row["mutant"]: row for row in csv.DictReader(file)}

lit = read_by_mutant("data/literature/eriksson_1992.csv")
tda = read_by_mutant("results/local_persistence_8A.csv")
assert lit.keys() == tda.keys() and len(lit) == 6

mutants = sorted(lit)
loss = [float(lit[m]["stability_loss_kcal_mol"]) for m in mutants]
volume = [float(lit[m]["cavity_volume_increase_A3"]) for m in mutants]
delta_p = [float(tda[m]["delta_P_A"]) for m in mutants]

fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), sharey=True, layout="constrained")
panels = [
    (axes[0], volume, "Cavity-volume increase (Å³)", "Published cavity volume"),
    (axes[1], delta_p, "Change in local persistence (Å)", "Local persistence at 8 Å"),
]

for ax, values, xlabel, title in panels:
    rho = correlation(values, loss, method="ranked")
    ax.scatter(values, loss, s=48, color="#24557a", zorder=3)
    for mutant, x, y in zip(mutants, values, loss):
        # Place the two nearly overlapping volume labels on opposite sides.
        offset = (0, -14) if mutant == "F153A" else (0, 8)
        ax.annotate(mutant, (x, y), xytext=offset, textcoords="offset points",
                    ha="center", fontsize=9)
    ax.set_title(f"{title}\nSpearman ρ = {rho:.3f}", fontsize=12)
    ax.set_xlabel(xlabel)
    ax.margins(x=0.16)
    ax.grid(axis="y", alpha=0.22)
    ax.spines[["top", "right"]].set_visible(False)

axes[0].set_ylabel("Stability loss (kcal/mol)")
axes[0].set_ylim(2.35, 5.42)
axes[1].axvline(0, color="gray", linewidth=0.8, linestyle="--", zorder=0)

out = Path("results")
fig.savefig(out / "stability_comparison.png", dpi=300)
fig.savefig(out / "stability_comparison.pdf")
print("Saved results/stability_comparison.png and results/stability_comparison.pdf")
