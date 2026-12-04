# Cavity persistence and stability loss in T4 lysozyme

This CS279 project tests how closely a mutation's change in local cavity persistence tracks its measured stability loss across six T4 lysozyme mutants. Published cavity-volume increases provide a baseline. The primary comparison uses an 8 Å neighborhood. A separate exploratory analysis checks whether the selected voids occupy similar locations.

## Contents and inputs

Keep this README and requirements.txt beside scripts/, data/, and results/. All commands use paths relative to that project folder.

| Mutant | Mutant PDB | Reference PDB |
|---|---|---|
| L46A | 1L67 | 1L63 |
| L99A | 1L90 | 1L63 |
| L118A | 1CVK | 1L63 |
| L121A | 200L | 1L63 |
| L133A | 1L69 | 2LZM |
| F153A | 1L85 | 1L63 |

The eight Protein Data Bank coordinate files belong in data/raw/. The L133A pair uses wild type. The other five use the cysteine-free reference WT*. The L118A coordinates come from a later determination, 1CVK.

Include data/literature/eriksson_1992.csv with the project. Table 2 of Eriksson et al. supplies the unfolding stability differences at pH 3.01, expressed in the CSV as positive stability losses (kcal/mol). Table 3 supplies the overall cavity-volume increases (Å³), including changes to neighboring cavities where reported. For L99A the overall increase is 122.5 Å³. [Original paper](https://doi.org/10.1126/science.1553543)

## Run from a fresh copy

Open a terminal in the project folder. The original run used macOS and CPython 3.13.12. The following commands use a macOS or Linux shell. Package installation requires internet access. The analysis uses the bundled PDB files; check_structures.py also uses curl to retrieve any missing PDB.

~~~bash
python3.13 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
mkdir -p data/processed results
~~~

Run the blocks below in order from that same terminal. Rerunning the analysis regenerates the named results files. The six-mutant comparison requires all eight structure IDs in the extraction command.

### 1. Validate and prepare the coordinates

~~~bash
python scripts/check_tetrahedron.py
python scripts/check_structures.py
python scripts/extract_atoms.py 1L63 1L67 1L90 1CVK 200L 2LZM 1L69 1L85
~~~

The tetrahedron should have one H₂ interval with squared-radius endpoints 8/3 and 3. All six structure pairs should print OK. Extraction retains chain A protein heavy atoms from the first model, using blank and A alternate-location identifiers. Waters, other HETATM records, hydrogen and deuterium are excluded. Extraction writes eight atom-coordinate CSVs under data/processed/.

### 2. Locate the L99A void

~~~bash
python scripts/measure_voids.py
python scripts/locate_top_voids.py
python scripts/check_vacated_space.py
~~~

The first script writes results/1L63_voids.csv and results/1L90_voids.csv. The other two print the peak locations and alignment check. The longest-lived mutant void should persist for 1.169 Å. After alignment on 162 shared CA atoms (RMSD 0.101 Å), the three removed leucine atom centers should all lie inside its 3.802 Å death sphere.

### 3. Reproduce the primary comparison and figure

~~~bash
python scripts/volume_baseline.py
python scripts/local_persistence.py
python scripts/compare_metrics.py
python scripts/cutoff_sensitivity.py
python scripts/plot_comparison.py
~~~

GUDHI builds an unweighted alpha complex from the heavy-atom centers. Persistence is the difference between death and birth radii after taking square roots of the filtration values. Each structure contributes its longest-lived H₂ feature whose last point to fill lies within 8 Å of the mutation site's CB atom. The predictor is mutant persistence minus reference persistence. The two selected centers can belong to different parts of the neighborhood.

The scripts write results/local_persistence_8A.csv, results/cutoff_sensitivity.csv, and results/stability_comparison.png and .pdf. Across six mutants the Spearman correlation with stability loss should be 0.883 for volume increase and 0.029 for persistence change. At 6 Å and 10 Å the persistence correlations should be 0.235 and 0.147.

### 4. Reproduce the exploratory spatial comparisons

~~~bash
python scripts/check_peak_locations.py
python scripts/find_vacated_void.py
python scripts/check_reference_overlap.py
~~~

These commands write results/peak_location_check.csv, results/vacated_voids.csv, and results/reference_overlap.csv, respectively. Keep the order because the overlap analysis reads the vacated-void results. Importing the alignment script also reprints its table.

The local alignment fits shared CA atoms within 12 Å of the reference site's CA, excluding the site itself. L99A and F153A both give a center separation of 6.155 Å for the original 8 Å peaks. Selection by vacated space counts how many removed reference side-chain atom centers lie in each mutant death sphere and breaks ties by persistence. The overlap analysis ranks reference death spheres by intersection-over-union with the selected mutant sphere. The best and runner-up scores indicate how ambiguous the spatial correspondence is. L121A gives 0.724 and 0.275; L118A gives 0.460 and 0.459.

### 5. Reproduce statistical uncertainty

~~~bash
python scripts/exact_rank_test.py
python scripts/bootstrap_correlations.py
~~~

| Predictor | Spearman rho | Exact two-sided permutation p | 95% percentile bootstrap interval |
|---|---:|---:|---:|
| Published volume increase | 0.883 | 0.0333 | [0.318, 1.000] |
| Local persistence change at 8 Å | 0.029 | 0.9778 | [−0.800, 1.000] |

The tests enumerate all 720 permutations of the stability labels and preserve ties. The paired bootstrap enumerates all 46,656 ordered samples of six mutant rows with replacement; 46,526 yield defined correlations. The two p-values test each association separately. The scripts write results/exact_rank_tests.csv and results/bootstrap_correlations.csv. The bootstrap describes variation across resampled mutants.
