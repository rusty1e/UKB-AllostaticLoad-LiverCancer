# ==============================================================================
# CODE AVAILABILITY STATEMENT
# Due to the strict data protection protocols and licensing agreements of the 
# UK Biobank (Application No. 139541), raw participant-level data cannot be 
# shared publicly. The R code provided below is designed to run on the 
# processed analytical dataset and illustrates the core statistical models 
# (Imputation, Cox Regression, Proportional Hazards Check, RCS, Interaction, 
# Population Attributable Fraction) used to generate the findings.
# 
# Data preprocessing, cohort selection, and plotting scripts are available 
# upon reasonable request.
# ==============================================================================

# Load required core libraries
library(survival)
library(mice)
library(rms)
library(dplyr)
library(ggplot2) # Included for dose-response visualization context
# ==============================================================================
# 0. Data Preprocessing & Covariate Derivation (Exemplar Module)
# ==============================================================================
# Note: Raw UKB field codes (e.g., p21001, p31) have been standardized to 
# readable variable names for transparency. The following snippet illustrates 
# the rigorous definitions applied to key lifestyle and metabolic covariates 
# prior to imputation and survival analysis.

library(dplyr)
library(stringr)

derive_clinical_covariates <- function(raw_data) {
  clean_data <- raw_data %>%
    mutate(
      # 1. Body Mass Index (BMI) Categorization (WHO criteria)
      bmi_category = case_when(
        raw_bmi < 25 ~ "Normal",
        raw_bmi >= 25 & raw_bmi < 30 ~ "Overweight", 
        raw_bmi >= 30 ~ "Obese",
        TRUE ~ NA_character_
      ),
      bmi_category = factor(bmi_category, levels = c("Normal", "Overweight", "Obese")),
      
      # 2. Employment Status Binary Encoding
      employment_binary = factor(
        case_when(
          raw_employment %in% c("In paid employment or self-employed") ~ "Employed",
          raw_employment %in% c("Retired", "Looking after home and/or family", 
                                "Unable to work because of sickness or disability", 
                                "Unemployed") ~ "Not employed",
          TRUE ~ NA_character_
        ),
        levels = c("Not employed", "Employed")
      ),
      
      # 3. Sleep Quality Assessment (Modified PSQI logic)
      # Classified based on sum of relevant sleep disruption parameters
      sleep_quality_group = factor(
        case_when(
          sleep_disruption_score <= 4 ~ "Never/rarely sleepless",
          sleep_disruption_score >= 5 & sleep_disruption_score <= 7 ~ "Sometimes sleepless",
          sleep_disruption_score >= 8 ~ "Usually sleepless",
          TRUE ~ NA_character_
        ),
        levels = c("Never/rarely sleepless", "Sometimes sleepless", "Usually sleepless")
      ),
      
      # 4. Alcohol Consumption (Unit-based stratification by biological sex)
      # Units calculated iteratively based on daily/weekly intake reports
      alcohol_cat = factor(
        case_when(
          calculated_alcohol_units == 0 ~ "Never",
          sex == "female" & calculated_alcohol_units > 0 & calculated_alcohol_units <= 7 ~ "Occasional",
          sex == "female" & calculated_alcohol_units > 7 & calculated_alcohol_units <= 14 ~ "Moderate",
          sex == "female" & calculated_alcohol_units > 14 ~ "Heavy",
          sex == "male" & calculated_alcohol_units > 0 & calculated_alcohol_units <= 14 ~ "Occasional",
          sex == "male" & calculated_alcohol_units > 14 & calculated_alcohol_units <= 28 ~ "Moderate",
          sex == "male" & calculated_alcohol_units > 28 ~ "Heavy",
          TRUE ~ NA_character_
        ),
        levels = c("Never", "Occasional", "Moderate", "Heavy")
      ),
      
      # 5. Educational Attainment (Standardized to 3-tier system)
      edu_category = factor(
        case_when(
          raw_edu_score %in% c(4, 3) ~ "College/Professional",
          raw_edu_score %in% c(2, 1, 0) ~ "HighSchoolOrBelow",
          TRUE ~ NA_character_
        ),
        levels = c("College/Professional", "HighSchoolOrBelow")
      )
    )
  
  return(clean_data)
}
# ==============================================================================
# 1. Multiple Imputation (MICE)
# ==============================================================================
# 'impute_data' contains variables with missingness (e.g., physical_activity, 
# employment_binary, edu, sleep_quality_group, smoking_status, BMI_category).
# PRS and primary outcomes (time, status) were explicitly excluded from imputation.

# Perform multiple imputation (m=5, maxit=20)
# A random seed is set for reproducibility.
set.seed(12345)
imp_result <- mice(impute_data, m = 5, maxit = 20, printFlag = FALSE)

# ==============================================================================
# 2. Main Analysis: Multivariable Cox Proportional Hazards Models
# ==============================================================================
# Define covariates for sequential models
covars_m1 <- "age + sex"
covars_m2 <- "age + sex + ethnicity + edu + employment_binary + smoking_status + alcohol_cat + physical_activity + healthy_diet + bmi_category + townsend_deprivation_index + sleep_quality_group"

# Fully adjusted model (Model 2) for Continuous AL Score
# Note: The analysis accounts for a 1-year lag period (time_analysis = follow_up - 1)
formula_m2_cont <- as.formula(paste("Surv(time_analysis, status_raw) ~ al_score +", covars_m2))

# Run models across multiply imputed datasets and pool results using Rubin's rules
models_m2_cont <- with(imp_result, coxph(formula_m2_cont))
pooled_m2_cont <- pool(models_m2_cont)
print(summary(pooled_m2_cont, conf.int = TRUE, exponentiate = TRUE))

# --- 2.1 Proportional Hazards Assumption Check ---
# Evaluate the PH assumption using Schoenfeld residuals on the first imputed dataset
dt_imputed_1 <- complete(imp_result, 1)
fit_ph_check <- coxph(formula_m2_cont, data = dt_imputed_1)
ph_test <- cox.zph(fit_ph_check)
print(ph_test)
# Note: Global P-value > 0.05 indicates no significant violation of the PH assumption.

# ==============================================================================
# 3. Restricted Cubic Splines (RCS) & Dose-Response Relationship
# ==============================================================================
# Configure data distribution limits for the rms package
dd <- datadist(dt_imputed_1)
options(datadist = "dd")

# Fit Cox model with restricted cubic splines (4 knots selected based on AIC)
formula_rcs <- as.formula(paste("Surv(time_analysis, status_raw) ~ rcs(al_score, 4) +", covars_m2))
fit_rcs <- cph(formula_rcs, data = dt_imputed_1, x = TRUE, y = TRUE)

# Test for overall association and non-linearity (ANOVA)
print(anova(fit_rcs))

# Extract predicted hazard ratios (ref = median AL score) for visualization
pred_rcs <- Predict(fit_rcs, al_score, ref.zero = TRUE, fun = exp)
# The 'pred_rcs' object is subsequently passed to ggplot2 for plotting Figure 1B.

# ==============================================================================
# 4. Joint Analysis with Polygenic Risk Score (PRS) & Interaction
# ==============================================================================
# Stratified analysis by PRS categories (Low: Bottom 20%, Intermediate: Middle 60%, High: Top 20%)
# AL is treated as a binary variable (High AL >= 3 vs Low AL 0-2)

# --- 4.1 Stratified Analysis (Example for Intermediate Risk Group) ---
dt_intermediate <- subset(dt_imputed_1, prs_cat == "Intermediate")
formula_stratified <- as.formula(paste("Surv(time_analysis, status_raw) ~ al_binary +", covars_m2))
fit_intermediate <- coxph(formula_stratified, data = dt_intermediate)
print(summary(fit_intermediate))

# --- 4.2 Gene-Environment Interaction Test (Multiplicative) ---
# Formula: AL (Binary) * PRS (Continuous)
formula_interaction <- as.formula(paste("Surv(time_analysis, status_raw) ~ al_binary * prs +", covars_m2))

# Run interaction model across all imputed datasets and pool
models_interaction <- with(imp_result, coxph(formula_interaction))
summ_inter <- summary(pool(models_interaction))
# Extract P-value for the interaction term 'al_binaryHigh:prs'
print(summ_inter[grep(":", summ_inter$term), c("term", "p.value")])

# ==============================================================================
# 5. Population Attributable Fraction (PAF) Estimation
# ==============================================================================
# Calculated for the Intermediate Genetic Risk group assuming a causal relationship.
# Formula: PAF = Pd * ((HR - 1) / HR), where Pd is the proportion of cases exposed to High AL.

# Example extraction from the intermediate group model:
# hr_intermediate <- exp(coef(fit_intermediate)["al_binaryHigh"])
# cases_exposed <- sum(dt_intermediate$status_raw == 1 & dt_intermediate$al_binary == "High")
# total_cases <- sum(dt_intermediate$status_raw == 1)
# pd <- cases_exposed / total_cases
# paf <- pd * ((hr_intermediate - 1) / hr_intermediate)
# cat(sprintf("Estimated PAF for Intermediate PRS Group: %.1f%%\n", paf * 100))

# ==============================================================================
# 6. Sensitivity Analysis (2-Year Lag) & Subgroup Stratification
# ==============================================================================
# To minimize reverse causality, exclude cases occurring within the first 2 years
dt_lag2 <- subset(dt_imputed_1, time_raw > 2)
dt_lag2$time_analysis_lag2 <- dt_lag2$time_raw - 2

formula_lag2 <- as.formula(paste("Surv(time_analysis_lag2, status_raw) ~ al_score +", covars_m2))
fit_lag2 <- coxph(formula_lag2, data = dt_lag2)
print(summary(fit_lag2))

# Subgroup analyses (e.g., by sex, BMI, smoking status) followed the identical 
# model structure restricted to respective strata. Interaction P-values were 
# derived by adding cross-product terms (e.g., al_score * BMI_category) to the 
# base multivariable models.