# PCDS NHES-IV Supplementary Analysis Code

## Files
* **`PCDS_analysis.do`**: Stata commands for Tables 1 and 2, Figure 2, Supplementary Table S3, and proportional hazards (PH) diagnostics.
* **`README.md`**: Input requirements and running instructions.

## Requirements
* **Software:** Stata 16.0 (or later)
* **Data:** Authorized access to the prepared NHES-IV analytic dataset with one record per participant ($n = 8,743$), after all study exclusions. The input dataset must contain the derived phenotype and covariate variables, follow-up time, mortality status, sampling weight, stratum, and PSU.

## Running the Analysis
1. Open a fresh Stata session and load the prepared analytic dataset:
   ```stata
   use "path/to/approved_analytic_dataset.dta", clear
