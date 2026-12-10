# Atomic Surface Coalition Analysis — NOMAD 2018 (Pilot version)

## Overview

This release contains the pilot Python batch implementation for analysing Al–Ga–In–O oxide structures from the NOMAD 2018 transparent-conductor dataset. For each input structure, the script reads atomic coordinates, constructs a weighted atomic interaction matrix, calculates atomic capability descriptors, applies graph-based feature propagation, selects a K-means partition using the silhouette score, and identifies the highest-scoring non-singleton coalition. It then writes per-material results, summary statistics, correlation tables, and plots.

**Release scope:** this is the pilot implementation. It is not the later periodic-boundary-condition (PBC), chemically adaptive-neighbourhood implementation described separately in the extended-study parts of the associated manuscript. Do not cite this release as implementing PBC or adaptive atomic neighbourhoods.

## Implemented pilot settings

The defaults below are taken from this source-code release:

- Supported elements: Al, Ga, In, and O.
- Coordinate distances: ordinary Euclidean distances calculated from the parsed x, y, z values; no periodic images or minimum-image convention are applied.
- Coordination-number threshold: 2.8 Å (`NEIGHBOR_DISTANCE`).
- Weighted graph-edge threshold: 3.2 Å (`EDGE_DISTANCE`).
- Fuzzy cooperation kernel parameters: `D0 = 2.8` and `TAU_CHI = 0.5`.
- Candidate K-means cluster counts: K = 2–8 by default; command-line options can change this range.
- Random seed: 42.
- If neither `--limit` nor `--all` is supplied, the first 50 rows of the input CSV are processed.

**Coordinate input requirement:** the parser reads coordinates on `atom` and `atom_frac` records as numeric x, y, z values. It does not convert fractional coordinates to Cartesian coordinates. Supply Cartesian coordinates in ångströms. The calculations are nonperiodic.

## Requirements

- Python 3.12 is recommended (the script uses standard Python 3 syntax and libraries listed below).
- NumPy
- Pandas
- Matplotlib
- scikit-learn (which installs SciPy as a dependency)

Install the dependencies in a virtual environment.

### Windows PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe .\atomic_surface_coalition_NOMAD2018_BATCH.py --help
```

### Linux and macOS

```bash
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python atomic_surface_coalition_NOMAD2018_BATCH.py --help
```

For headless Linux/macOS environments, set `MPLBACKEND=Agg` before running the script.

## Dataset preparation

Obtain the NOMAD 2018 dataset separately. A public mirror is available at:

- Dataset repository: https://github.com/csutton7/nomad_2018_kaggle_dataset
- Kaggle competition: https://www.kaggle.com/competitions/nomad2018-predict-transparent-conductors

The expected layout is:

```text
project/
├── atomic_surface_coalition_NOMAD2018_BATCH.py
├── requirements.txt
└── data/
    ├── train.csv
    └── train/
        ├── 1/geometry.xyz
        ├── 2/geometry.xyz
        └── ...
```

For each row with an integer `id`, the script looks for `<geometry-root>/<id>/geometry.xyz`. The `--geometry-root` argument should point to the directory immediately containing the material-ID directories (for the example above, `data/train`). Material IDs in the CSV should be unique.

The input CSV is expected to contain the `id` column. The script also reads the following columns when available:

- `number_of_total_atoms`
- `formation_energy_ev_natom`
- `bandgap_energy_ev`
- `percent_atom_al`, `percent_atom_ga`, `percent_atom_in`
- `spacegroup`

Formation-energy and band-gap values are carried into the results and used for subsequent correlations; they are not used to construct the atomic graph or K-means features.

## Running the pilot analysis

First, process 10 rows as a smoke test.

### Windows PowerShell

```powershell
.\.venv\Scripts\python.exe .\atomic_surface_coalition_NOMAD2018_BATCH.py --train "data/train.csv" --geometry-root "data/train" --limit 10 --output "results_smoke"
```

To process the first 50 rows (the script's default when neither `--limit` nor `--all` is supplied):

```powershell
.\.venv\Scripts\python.exe .\atomic_surface_coalition_NOMAD2018_BATCH.py --train "data/train.csv" --geometry-root "data/train" --output "results_pilot"
```

To process every row in the supplied CSV, use `--all` explicitly:

```powershell
.\.venv\Scripts\python.exe .\atomic_surface_coalition_NOMAD2018_BATCH.py --train "data/train.csv" --geometry-root "data/train" --all --checkpoint-every 25 --output "results_all"
```

On Linux/macOS, replace the start of the commands with `.venv/bin/python atomic_surface_coalition_NOMAD2018_BATCH.py`.

## Command-line options

| Option | Description |
|---|---|
| `--train PATH` | Input CSV. Defaults to `train.csv` in the current directory. |
| `--geometry-root PATH` | Required path to the directory containing the individual material directories. |
| `--limit N` | Process the first N rows. Mutually exclusive with `--all`. |
| `--all` | Process every row in the CSV. Mutually exclusive with `--limit`. |
| `--output PATH` | Output directory. Defaults to `nomad_batch_results`. |
| `--k-min N`, `--k-max N` | Candidate cluster-count range. Defaults to 2–8. |
| `--checkpoint-every N` | Save intermediate result and error CSV files every N processing attempts. Defaults to 25. |
| `--resume` | Load saved results and skip material IDs already processed successfully. |

## Output files

The output directory contains:

- `all_material_results.csv` — one row per successfully processed material, including atom-count checks, selected K, clustering metrics, selected-coalition descriptors, and available input properties.
- `errors.csv` — material IDs and error details for failed records (may be empty).
- `summary_statistics.csv` — descriptive statistics and selected percentiles for numeric variables.
- `k_distribution.csv` and `coalition_size_distribution.csv` — counts and proportions.
- `correlations.csv` — Pearson and Spearman correlations with formation energy and band gap, with paired-observation counts.
- PNG files — distributions and scatter plots.

The program prints `BATCH COMPLETE` with the number of successful records and errors. If resuming raises `pandas.errors.EmptyDataError` because `errors.csv` is empty, move that empty file out of the output directory and rerun with `--resume`. Keep `all_material_results.csv` in place.

## Citation

If you use this software, cite the version-specific Zenodo record using the DOI assigned at publication. The citation metadata template is provided in `CITATION.cff`; replace or supplement its DOI after the Zenodo record is published, as appropriate.

## Author and affiliation

**Author:** Volodymyr Lytvynenko  
**Affiliation:** National Technical University of Ukraine “Igor Sikorsky Kyiv Polytechnic Institute”, Department of Artificial Intelligence, Ukraine.

## License

This pilot release is distributed under the MIT License. See the `LICENSE` file for the full license text.
