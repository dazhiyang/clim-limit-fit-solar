# Data Recreation Instructions

The scripts in `Code/` expect a `Data/` directory at the project root. This document describes what is provided in `SampleData/`, how to set up `Data/`, and how to regenerate pipeline outputs from scratch.

## 1. Quick Start: Use Sample Data

`SampleData/` contains representative outputs from the full analysis pipeline plus a minimal raw-data subset for one station (`abs`). To run scripts that only need precomputed CSV/TXT files (e.g. `4.8.FalsePositive.R`, `4.9.FalseNegative.R`, `3.2.Fitted_parameters.R`, `3.3.Reject_rate.R`), copy or link `SampleData/` to `Data/`:

```bash
# From the project root — recommended: copy (keeps SampleData intact)
cp -R SampleData Data

# Or create a symbolic link
ln -s "$(pwd)/SampleData" Data
```

After setup, update the `dir0` path at the top of each R script to your local project root if it differs from the default.

### What works out of the box with the sample set

| Script | Requirement | Sample support |
|--------|-------------|----------------|
| `3.2.Fitted_parameters.R` | `cluster_parameter.csv` | Yes |
| `3.3.Reject_rate.R` | `rejection_summary.csv` | Yes |
| `4.4.ClusterVis.R` | `extraction_features.csv`, `cluster.csv` | Yes |
| `4.5.WorldMap.R` | `cluster.csv` | Yes |
| `4.8.FalsePositive.R` | `Regime2_ERL_only.txt` | Yes (local file; not in Git) |
| `4.9.FalseNegative.R` | `Regime6_New_only.txt` | Yes (local file; not in Git) |

Scripts that read station-level time series (`2.1`, `2.2`, `4.6`, `4.7`, etc.) require the full `BSRNtxt/` archive (~77 stations). The sample set includes only one illustrative station in `BSRN/` (see Section 2).

## 2. SampleData Contents

Current layout of `SampleData/`:

```text
SampleData/
├── Data_Recreation.md          # This file
├── BSRN information.csv        # Station metadata (77 stations)
├── cluster.csv                 # Station-to-regime mapping (7 clusters)
├── extraction_features.csv     # PCA input features per station
├── cluster_within_distances.csv   # Mean within-cluster distance per regime
├── cluster_distance_matrix.csv    # 7×7 within (diagonal) / between (off-diagonal) matrix
├── cluster_parameter.csv       # Fitted limit parameters (a, b) and F1 scores per regime
├── rejection_summary.csv       # Global QC rejection statistics by sensor type
├── Regime2_ERL_only.txt        # Regime 2 discrepancy cases (ERL reject, new pass) — local only
├── Regime6_New_only.txt        # Regime 6 discrepancy cases (new reject, ERL pass) — local only
├── BSRN/                       # Raw monthly BSRN archives (.dat.gz) — sample: abs/ only
│   └── abs/
├── BSRNtxt/                    # Processed tab-separated station files — empty in sample
└── McClear/                    # Clear-sky irradiance — sample: abs/ only
    └── abs/
```

### Parameter conventions (`cluster_parameter.csv`)

Limit curves follow the form `limit = a × ETR × cos(Z)^b + c`, where:

- **a, b** — optimized per cluster by `2.1.Fit_new_limits.R` (L-BFGS-B, F1 maximization)
- **c** — fixed intercepts (not optimized): **GHI = 50**, **BNI = 10**, **DHI = 30** W/m²

The `gh_c`, `bn_c`, and `dh_c` columns in the CSV reflect these fixed values. LaTeX table generation in `3.2.Fitted_parameters.R` omits the intercept columns and notes the fixed values in the caption.

### Cluster distance files (`1.4.PCA_hclust.R`)

Produced alongside `cluster.csv` when running the clustering script:

| File | Description |
|------|-------------|
| `cluster_within_distances.csv` | Mean pairwise distance within each cluster (PCA space) |
| `cluster_distance_matrix.csv` | Full 7×7 matrix; diagonal = within-cluster, off-diagonal = between-cluster |
| `cluster_distance_summary.csv` | Long-format summary (optional; regenerate via `1.4`) |

A LaTeX version of the distance matrix is also written to `Revision1/cluster_distances.tex` (local only; excluded from Git).

## 3. Full Data Directory Structure

For end-to-end replication, `Data/` should contain:

```text
Data/
├── BSRN information.csv        # Station metadata
├── BSRN/                       # Full BSRN station archive (monthly .dat.gz per station)
├── BSRNtxt/                    # Processed station files (one .txt per station)
├── McClear/                    # Clear-sky irradiance per station/year
├── cluster.csv
├── extraction_features.csv
├── cluster_within_distances.csv
├── cluster_distance_matrix.csv
├── cluster_parameter.csv
├── rejection_summary.csv
├── Regime2_ERL_only.txt
└── Regime6_New_only.txt
```

## 4. Pipeline: Regenerating Data Files

Run scripts in order after populating `BSRN/` and `McClear/` (see Section 5). Update `dir0` in each script to your project root.

| Step | Script | Primary outputs |
|------|--------|-----------------|
| 1 | `1.1.Read_BSRN.R` | `BSRNtxt/*.txt` from raw `BSRN/` archives |
| 2 | `1.3.Feature_extraction.R` | `extraction_features.csv` |
| 3 | `1.4.PCA_hclust.R` | `cluster.csv`, `cluster_within_distances.csv`, `cluster_distance_matrix.csv` |
| 4 | `2.1.Fit_new_limits.R` | `cluster_parameter.csv` (~12 min with full data) |
| 5 | `2.2.Compare_reject.R` | `rejection_summary.csv` |
| 6 | `2.3.Cases.R` | `Regime2_ERL_only.txt`, `Regime6_New_only.txt` |

Downstream figure/table scripts (`3.x`, `4.x`) read from `Data/` and write to `tex/` (and optionally `Revision1/`).

### Minimal sample workflow (station `abs` only)

To test the ingestion pipeline on the provided sample:

1. `cp -R SampleData Data`
2. Run `1.1.Read_BSRN.R` — generates `Data/BSRNtxt/abs.txt` from `Data/BSRN/abs/`
3. Run `1.3.Feature_extraction.R` — updates features for all stations with available `BSRNtxt/` files (most will be `NA` with only one station present)

Full clustering and limit fitting require all 77 station files.

## 5. How to Obtain the Full Dataset

Due to size (>1 GB), only a subset is tracked in Git.

### BSRN raw data

- **Source**: [BSRN Data Archive](https://bsrn.awi.de/)
- **License**: Refer to the BSRN data policy
- Place monthly `.dat.gz` files under `Data/BSRN/<station>/`

### McClear clear-sky data

- Downloaded via `1.2.Download_McClear.py`
- Place CSV files under `Data/McClear/<station>/`

### Large intermediate files

`Regime2_ERL_only.txt` (~215 MB) and `Regime6_New_only.txt` (~8 MB) are generated by `2.3.Cases.R` and are listed in `.gitignore`. They are present locally in `SampleData/` if you received them from the authors. For the full versions:

- **Researcher**: Dazhi Yang
- **GitHub**: [dazhiyang](https://github.com/dazhiyang)
- **Contact**: dazhiyang.nus@gmail.com

## 6. Troubleshooting

| Error | Check |
|-------|-------|
| `File not found` for CSV/TXT | `Data/` exists and contains the required file at its root |
| Missing `BSRNtxt/<stn>.txt` | Run `1.1.Read_BSRN.R` or obtain processed files for that station |
| `4.8` / `4.9` fail on regime files | Copy `Regime2_ERL_only.txt` and `Regime6_New_only.txt` into `Data/` (contact author if not available locally) |
| Empty or partial `extraction_features.csv` | Ensure all station `.txt` files exist in `Data/BSRNtxt/` |
| Path errors on a new machine | Update `dir0` in each script to your local project root |
