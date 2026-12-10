# mrna_combi_cea

Cost-effectiveness model of a combined influenza and COVID-19 mRNA vaccine (mRNA-1083) against the
current separate influenza and COVID-19 vaccines in Dutch adults. The repository holds the code and
input data behind the manuscript's tables and figures: a decision-tree model with probabilistic
(PSA), one-way deterministic (DSA) and scenario analyses.

## What you need

- R 4.6.0.
- Internet access for three things: installing packages, rebuilding the CBS datasets (see
  [Step 2](#step-2-build-the-external-datasets)) and the brand font (Open Sans, fetched from Google
  Fonts when `combi_manuscript_analysis.R` starts).
- A machine with several cores. Results do not depend on the number of cores, only the run time does.
  The full run takes about 30 minutes on a 32-core workstation with `n_cores <- 8`.
- A short project path. On Windows, paths over 260 characters make figure export fail (the appendix
  scenario figures have long file names). Clone into something like `C:\work\mrna_combi_cea`.

## Step 1: Restore the R packages

Open the project in R (or Positron/RStudio) with the repository root as working directory. The
`.Rprofile` activates renv. Then run:

```r
renv::restore()
```

All commands below are run from the repository root, because every path in the scripts is relative.

## Step 2: Build the external datasets

Population, survival, labour-market and hospitalisation inputs are Arrow (Parquet) datasets that are
not stored in this repository (`*.parquet` is git-ignored). They are built from CBS Open Data by one
script:

```r
source("II.Data/demographics/update_data.R")
```

This needs internet access and the `cbsodataR` package (included in the lockfile). It writes:

| Dataset written | CBS table |
|---|---|
| `II.Data/demographics/demographics_saved` | 85743NED (projection), 85721NED (history) |
| `II.Data/demographics/le` | 37360NED |
| `II.Data/demographics/labour_participation` | 85264NED |
| `II.Data/demographics/labour_duration` | 85275NED |
| `II.Data/demographics/nursing_home` | 82887NED |
| `II.Data/demographics/high_risk_population` | defined in the script |
| `II.Data/demographics/prob_survival` | 70701NED |
| `II.Data/hospitalization/probs` | 84522NED |

CBS revises its tables, so datasets built today can differ from those used for the manuscript, and
the results will differ accordingly. To reproduce the published numbers exactly, request the archived
datasets from the authors and place them at the paths above instead of running this step.

The other inputs (CSV, YAML and Excel files under `II.Data`) are in the repository. The cost and
utility inputs come with their own build notes: `II.Data/cpi/update_data.R` refreshes the price index
and `II.Data/uti/readme.txt` describes the utility extraction. Neither needs to be rerun.

## Step 3: Run the model

```r
source("III.Scripts/combi_manuscript_run.R")
```

The script runs the base case for the current strategy and the two combination strategies, the DSA
(two tornado diagrams), the scenario analyses and the price grids. It saves the results as dated
`.rds` files (and a few `.csv` files) in `V. Output/combi_manuscript/`.

Settings at the top of the script:

| Setting | Default | Meaning |
|---|---|---|
| `n_iter` | 2500 | PSA iterations |
| `n_cores` | 8 | parallel workers; lower it if memory is limited |
| `set.seed()` | 1991 | random seed; with it, results are identical for any `n_cores` |

Reducing `n_iter` gives a quick test run. Its results will not match the manuscript.

## Step 4: Build the tables and figures

```r
source("III.Scripts/combi_manuscript_analysis.R")
```

The script loads the newest set of results in `V. Output/combi_manuscript/` (the latest
`context_<date>.rds`) and writes the main tables and figures (`main_*`) and the appendix tables and
figures (`appendix_*`) to `VI. Tables and figures/combi_manuscript/`. Tables are saved as HTML,
figures as PNG. It runs no model code.

## Repository structure

| Folder | Content |
|---|---|
| `I. Readme` | this file |
| `II.Data` | model inputs (CSV, YAML, Excel) and the scripts that build the external datasets |
| `III.Scripts` | the run script, the analysis script and the DSA parameter labels it reads |
| `IV.Functions` | model modules (loaded with the `box` package), called from the scripts |
| `V. Output` | intermediate results written by the run script |
| `VI. Tables and figures` | tables and figures written by the analysis script |
| `aicontext` | methods documentation |

The methods are described in `aicontext/combi methods context/`.

## Input files

| Path | Content |
|---|---|
| `II.Data/flu`, `II.Data/covid` | probabilities, outcomes, costs and seasonality per disease |
| `II.Data/vaccines` | one YAML file per vaccine: effectiveness, waning, adverse events, price |
| `II.Data/coverage` | vaccination coverage by age and risk group per strategy |
| `II.Data/PAID`, `II.Data/reference_prices`, `II.Data/cpi` | unrelated future costs (PAID), Dutch unit costs (Kostenhandleiding 2024) and the price index |
| `II.Data/uti` | baseline health-state utilities |
