# Implementing G-Computation for Multi-Arm Clinical Trials in SAS

Companion code for the PharmaSUG 2027 paper *Implementing G-Computation for Multi-Arm Clinical Trials in SAS*.

The programs simulate a four-arm trial with a binary endpoint and stratified permuted-block randomization. They then estimate marginal risk differences, risk ratios and odds ratios by G-computation, with design-adjusted standard errors and multiple imputation. The SAS results are checked against the R package RobinCar(Version 1.2.0).

## Repository contents

```
programs/
  01_generate_data.sas      simulate the trial and impute missing responses
  02_gcomp_analysis.sas     G-computation, design-adjusted variance, Rubin's rules, Tables 1-3
  03_validate_robincar.R    R RobinCar results for the first imputed dataset
  03_compare_sas_r.sas      SAS vs R comparison, Table 4
data/
  analysis_mi.csv             all 20 imputed datasets used in the paper
  imp1.csv                    first imputed dataset, input to the R validation
README.md
```
The data/ directory contains the simulated CSV datasets provided for reproducibility. SAS-generated datasets are saved in the same directory. The output/ directory is created automatically when needed.

## How to run

1. Set the repository path at the top of each SAS program:
   ```sas
   %let repo = /path/to/gcomp-multiarm-sas;
   ```
   Windows paths also work, for example `C:/projects/gcomp-multiarm-sas`.
2. In R, either edit `repo` in the script or set it before running:
   ```r
   Sys.setenv(GCOMP_REPO = "/path/to/gcomp-multiarm-sas")
   ```
3. Run the programs in this order:

| Order | Program | Main output |
|---|---|---|
| 1 | `01_generate_data.sas` | `data/analysis_mi.sas7bdat` |
| 2 | `02_gcomp_analysis.sas` | `output/table1_characteristics.csv`, `output/table2_standardized_risks.csv`, `output/table3_treatment_effects.csv`, `output/sas_imp1_results.csv`, `data/imp1.csv` |
| 3 | `03_validate_robincar.R` | `output/r_imp1_results.csv` |
| 4 | `03_compare_sas_r.sas` | `output/table4_sas_r_validation.csv` |

The `data/` and `output/` folders are created automatically.

`03_validate_robincar.R` reads `data/imp1.csv`, which is included in the repository, so the R validation can be run without SAS.

## Requirements

- SAS 9.4M5 or later, with SAS/STAT and SAS/IML. The paper results were produced with SAS 9.4M7.
- R 4.1 or later, with RobinCar 1.2.0.

## Method summary

- **Working model:** `Y ~ ARMCD + STRATUM + BASE`, logistic regression fit by maximum likelihood.
- **Point estimates:** each participant's predicted risk under every arm, averaged over all randomized participants. For this model these equal RobinCar's AIPW estimates.
- **Variance:** Ye, Bannick, Yi and Shao (2023), with the stratified permuted-block correction of Bannick et al. (2025). RR and OR SEs use the delta method on the log scale.
- **Multiple imputation:** 20 imputations, combined by Rubin's rules in PROC MIANALYZE. RR and OR are pooled on the log scale.

## References

- Ye T, Bannick M, Yi Y, Shao J (2023). Robust variance estimation for covariate-adjusted unconditional treatment effect in randomized clinical trials with binary outcomes. *Statistical Theory and Related Fields* 7(2):159–163.
- Bannick MS, Shao J, Liu J, Du Y, Yi Y, Ye T (2025). A general form of covariate adjustment in clinical trials under covariate-adaptive randomization. *Biometrika* 112(3):asaf029.
- U.S. FDA (2023). *Adjusting for Covariates in Randomized Clinical Trials for Drugs and Biological Products.* Guidance for Industry.

## License

To be added.
