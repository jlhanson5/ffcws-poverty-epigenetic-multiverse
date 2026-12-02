# Childhood poverty and epigenetic aging in fourteen clocks: multiverse analysis code

R code for the primary analysis in *Childhood Poverty and Epigenetic Aging in Fourteen Clocks: A Multiverse
Analysis of the Future of Families and Child Wellbeing Study* (J. L. Hanson).

The analysis fits 18,144 regression specifications (14 epigenetic clocks × 9 poverty and material-hardship
measures × 2 ages × 3 covariate sets × 3 cell-composition adjustments × 4 array/batch approaches × 2 childhood
adversity adjustments) and tests each clock family's results against a permutation null (500 permutations).

## Data

No data are included. The analysis uses the public-use Future of Families and Child Wellbeing Study files
(ICPSR 31622), available to registered users from the Inter-university Consortium for Political and Social
Research: https://doi.org/10.3886/ICPSR31622. Two R-format files are needed:

- `DS0001/31622-0001-Data.rda` (core survey, all years)
- `DS0008/31622-0008-Data.rda` (biomarker file, including the epigenetic clock estimates)

Place them in a project folder laid out as below, and point the scripts at it with the `FFCWS_MV_ROOT`
environment variable (default `~/Desktop/Epigenetics_Multiverse`):

```
<FFCWS_MV_ROOT>/
  ICPSR_31622/DS0001/31622-0001-Data.rda
  ICPSR_31622/DS0008/31622-0008-Data.rda
  R/            <- the scripts in this repository
  output/       <- created by the scripts
```

## Requirements

R 4.6.1 with data.table (1.18.6.1), ggplot2 (4.0.3), scales and rlang; parallel and grid ship with R.
The full permutation run takes about 45 minutes on a recent multi-core laptop.

## Running the analysis

```bash
export FFCWS_MV_ROOT=/path/to/project
R=$FFCWS_MV_ROOT/R; O=$FFCWS_MV_ROOT/output
mkdir -p $O/mv1_poverty $O/mv1_poverty_complete

# Primary multiverse (fits every specification, runs the permutation tests, then draws Figure 2 via 03)
Rscript $R/02_ffcws_multiverse.R 500 20260928 $O/mv1_poverty mv1

# Fixed-sample sensitivity analysis (one complete-data sample of 1,684 children)
Rscript $R/02_ffcws_multiverse.R 500 20260928 $O/mv1_poverty_complete mv1 complete
Rscript $R/04_compare_samples.R

# Permutation seed checks (permutation k uses seed + k, so seeds must differ by more than 500)
Rscript $R/02_ffcws_multiverse.R 500 21260928 $O/mv1_poverty_seed2 mv1
Rscript $R/02_ffcws_multiverse.R 500 22260928 $O/mv1_poverty_seed3 mv1

# Figures and summaries from the saved results (no refitting)
Rscript $R/05_by_poverty_measure.R $O/mv1_poverty
Rscript $R/06_variability_one_measure.R $O/mv1_poverty
Rscript $R/07_no_hardship_figures.R $O/mv1_poverty
```

Figure 1 (the decision-point diagram) is a schematic of the design and is not generated from data.

`01_audit_variable_coding.R` is an optional check that prints every raw code and derived variable as a
cross-tab; it writes nothing.

## Scripts and where their results appear

| Script | Purpose | Manuscript |
|---|---|---|
| `01_audit_variable_coding.R` | Raw codes and derived variables, cross-tabbed (check only) | Methods |
| `02_ffcws_multiverse.R` | Builds variables, fits every specification, runs permutation tests | Results; Table S2 |
| `03_figures.R` | Specification curves by clock family (run automatically by 02) | Figure 2 |
| `04_compare_samples.R` | Complete cases per specification vs one fixed sample | Table S2 |
| `05_by_poverty_measure.R` | Results with one poverty measure held fixed; clock × measure heatmap | Figure 3 |
| `06_variability_one_measure.R` | Variance in estimates explained by each analytic choice | Figure 4 |
| `07_no_hardship_figures.R` | Income-to-needs measures only (hardship removed) | Supplement |
| `helper_labels.R` | Display labels and orderings, sourced by the figure scripts | |

`02_ffcws_multiverse.R` also supports `design = mv2` (childhood adversity exposures) and `design = main`
(an earlier 14-exposure version); the manuscript reports `mv1` only.

## Outputs (per run folder)

| File | Contents |
|---|---|
| `multiverse_results.csv` | Every specification: β, SE, df, N, t, P, CI and its analytic choices |
| `specification_curve_test.csv` | Permutation P (median; share significant in each direction) for every tested group |
| `summary_by_group.csv` | Observed median and shares significant for every group |
| `run_info.txt`, `figures/` | Seed, permutations, timing; figures |

## License

MIT (see `LICENSE`).
