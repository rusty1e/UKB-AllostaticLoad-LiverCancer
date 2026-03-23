# Association Between Allostatic Load, Genetic Susceptibility, and Liver Cancer Incidence

[cite_start]This repository contains the core statistical analysis code for the manuscript: **"Association Between Allostatic Load, Genetic Susceptibility, and Liver Cancer Incidence: A Large-Scale Prospective Cohort Study"**.

## ⚠️ Data Availability & Privacy Statement
[cite_start]This study was conducted using the UK Biobank Resource under **Application No. 139541**. 

Due to the strict data protection protocols, ethical approvals, and Material Transfer Agreements (MTA) of the UK Biobank, **raw participant-level data and identifiable data processing scripts cannot be shared publicly in this repository.** The UK Biobank is an open-access resource. [cite_start]Bona fide researchers can apply to use the UK Biobank dataset by registering and applying directly at [http://ukbiobank.ac.uk/register-apply/](http://ukbiobank.ac.uk/register-apply/)[cite: 190].

## 📊 Code Description
The provided R script (`Statistical_Analysis_Code.R`) represents the analytical skeleton used to generate the findings, tables, and figures in the manuscript. It is designed to run on the finalized, processed analytical dataset (which is retained on secure local servers). 

The code includes the core logic for:
1. **Multiple Imputation:** Handling missing covariates using the `mice` package.
2. [cite_start]**Survival Analysis:** Sequential Multivariable Cox Proportional Hazards Models (`survival` package) to estimate hazard ratios (HRs) and 95% CIs[cite: 19, 86].
3. [cite_start]**Dose-Response Relationship:** Restricted Cubic Splines (RCS) using the `rms` package to test for non-linearity[cite: 19, 98].
4. [cite_start]**Gene-Environment Interaction:** Stratified analyses by Polygenic Risk Score (PRS) categories and multiplicative interaction terms[cite: 18, 99].
5. [cite_start]**Sensitivity Analyses:** Implementing lag periods (e.g., excluding the first 1 or 2 years of follow-up) to minimize reverse causality[cite: 100, 163].

## 💻 Prerequisites
[cite_start]The analysis was performed using R software (version 4.4.2). Key packages include:
* `survival`
* `mice`
* `rms`
* `dplyr`

## ✉️ Contact
For reasonable requests regarding the data preprocessing logic or detailed methodological queries, please contact the corresponding author as listed in the manuscript.