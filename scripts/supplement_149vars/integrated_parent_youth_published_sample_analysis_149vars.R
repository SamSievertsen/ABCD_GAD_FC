## Setup ##
library(dplyr)
library(readr)
library(tidyr)
library(purrr)
library(lme4)
library(lmerTest)
library(car)
library(emmeans)
options(digits = 8, scipen = 999, contrasts = c("contr.treatment", "contr.poly"))
emmeans::emm_options(lmer.df = "satterthwaite", lmerTest.limit = 5000, disable.lmerTest = FALSE, disable.pbkrtest = TRUE)

## Paths ##
analysis_data_path <- "./data_processed/supplement_149vars/integrated_parent_youth_GAD_HC_analysis_data_published_sample_149vars.csv"
metric_manifest_path <- "./results/results_149_vars/repeated_measures_dv_manifest_149vars.csv"
results_dir <- "./results/results_149_vars/supplement/integrated_parent_youth_published_sample"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
omnibus_out_path <- file.path(results_dir, "integrated_parent_youth_connectivity_omnibus_results.csv")
emm_out_path <- file.path(results_dir, "integrated_parent_youth_connectivity_estimated_marginal_means.csv")
contrast_out_path <- file.path(results_dir, "integrated_parent_youth_connectivity_GAD_vs_HC_contrasts.csv")
diagnostics_out_path <- file.path(results_dir, "integrated_parent_youth_connectivity_model_diagnostics.csv")
sample_out_path <- file.path(results_dir, "integrated_parent_youth_sample_characteristics.csv")

## Constants ##
analysis_events <- c("baseline_year_1_arm_1", "2_year_follow_up_y_arm_1")
expected_total_n <- 2969L
expected_group_counts <- tibble::tribble(~group, ~expected_n, "GAD", 210L, "HC", 2759L)
expected_group_event_counts <- tibble::tribble(
  ~group, ~eventname, ~expected_n,
  "GAD", "baseline_year_1_arm_1", 116L,
  "GAD", "2_year_follow_up_y_arm_1", 94L,
  "HC", "baseline_year_1_arm_1", 1503L,
  "HC", "2_year_follow_up_y_arm_1", 1256L)

## Manifest and Labels ##
metric_manifest <- readr::read_csv(metric_manifest_path, show_col_types = FALSE) %>%
  transmute(analysis_order = suppressWarnings(as.integer(analysis_order)), column_name = trimws(as.character(column_name))) %>%
  arrange(analysis_order)
if (nrow(metric_manifest) != 20L || n_distinct(metric_manifest$analysis_order) != 20L || n_distinct(metric_manifest$column_name) != 20L || !identical(metric_manifest$analysis_order, seq_len(20L))) stop("The connectivity manifest must contain exactly 20 ordered outcomes.")
metric_labels <- tibble::tribble(
  ~column_name, ~DV_Summary,
  "rsfmri_cor_ngd_au_scs_thplh", "AN - Left Thalamus",
  "rsfmri_cor_ngd_vta_scs_plrh", "VAN - Right Pallidum",
  "rsfmri_cor_ngd_smh_scs_plrh", "SMHN - Right Pallidum",
  "rsfmri_cor_ngd_au_scs_thprh", "AN - Right Thalamus",
  "rsfmri_cor_ngd_au_scs_cdelh", "AN - Left Caudate",
  "rsfmri_cor_ngd_au_scs_ptlh", "AN - Left Putamen",
  "rsfmri_c_ngd_ad_ngd_sa", "AN - SN",
  "rsfmri_cor_ngd_au_scs_pllh", "AN - Left Pallidum",
  "rsfmri_cor_ngd_smh_scs_pllh", "SMHN - Left Pallidum",
  "rsfmri_cor_ngd_au_scs_plrh", "AN - Right Pallidum",
  "rsfmri_c_ngd_vta_ngd_vta", "Within-VAN",
  "rsfmri_cor_ngd_smh_scs_thplh", "SMHN - Left Thalamus",
  "rsfmri_cor_ngd_smh_scs_thprh", "SMHN - Right Thalamus",
  "rsfmri_cor_ngd_vta_scs_ptrh", "VAN - Right Putamen",
  "rsfmri_cor_ngd_vta_scs_thplh", "VAN - Left Thalamus",
  "rsfmri_cor_ngd_vta_scs_ptlh", "VAN - Left Putamen",
  "rsfmri_cor_ngd_smh_scs_cderh", "SMHN - Right Caudate",
  "rsfmri_cor_ngd_au_scs_cderh", "AN - Right Caudate",
  "rsfmri_cor_ngd_au_scs_ptrh", "AN - Right Putamen",
  "rsfmri_cor_ngd_smh_scs_cdelh", "SMHN - Left Caudate")
metric_manifest <- metric_manifest %>% left_join(metric_labels, by = "column_name")
if (any(is.na(metric_manifest$DV_Summary))) stop("At least one manifest variable is missing a readable label.")
connectivity_vars <- metric_manifest$column_name

## Helpers ##
clean_character <- function(x) dplyr::na_if(trimws(as.character(x)), "")
assert_columns <- function(data, required, dataset_name) { missing_columns <- setdiff(required, names(data)); if (length(missing_columns) > 0L) stop(dataset_name, " is missing required columns: ", paste(missing_columns, collapse = ", "), ".") }
assert_exact_counts <- function(data, expected_counts, grouping_variables, dataset_name) {
  observed <- data %>% group_by(across(all_of(grouping_variables))) %>% summarise(observed_n = n(), .groups = "drop")
  check <- expected_counts %>% full_join(observed, by = grouping_variables) %>% mutate(expected_n = replace_na(expected_n, 0L), observed_n = replace_na(observed_n, 0L), matches = expected_n == observed_n)
  if (any(!check$matches)) { print(check); stop(dataset_name, " does not match expected counts.") }
}
capture_model_warning <- function(expr) {
  warnings <- character()
  value <- withCallingHandlers(expr, warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") })
  list(value = value, warning = paste(unique(warnings), collapse = " | "))
}

## Analysis Dataset ##
analysis_data <- readr::read_csv(analysis_data_path, show_col_types = FALSE)
assert_columns(analysis_data, c("subjectkey", "interview_age", "eventname", "group", "sex", "site_name", "family_id", "rsfmri_c_ngd_meanmotion", connectivity_vars), "Integrated parent/youth analysis dataset")
analysis_data <- analysis_data %>%
  mutate(subjectkey = clean_character(subjectkey), interview_age = suppressWarnings(as.numeric(interview_age)), eventname = clean_character(eventname), group = clean_character(group), sex = clean_character(sex), site_name = clean_character(site_name), family_id = clean_character(family_id), rsfmri_c_ngd_meanmotion = suppressWarnings(as.numeric(rsfmri_c_ngd_meanmotion)), across(all_of(connectivity_vars), ~ suppressWarnings(as.numeric(.x)))) %>%
  filter(eventname %in% analysis_events)
if (nrow(analysis_data) != expected_total_n || n_distinct(analysis_data$subjectkey) != expected_total_n) stop("Integrated parent/youth analysis sample no longer equals n = 2969.")
if (any(is.na(analysis_data[c("subjectkey", "eventname", "group", "sex", "site_name", "family_id", "rsfmri_c_ngd_meanmotion")])) || any(!complete.cases(analysis_data[connectivity_vars]))) stop("Analysis dataset contains missing required model data.")
assert_exact_counts(analysis_data, expected_group_counts, "group", "Integrated group distribution")
assert_exact_counts(analysis_data, expected_group_event_counts, c("group", "eventname"), "Integrated group-by-event distribution")
analysis_data <- analysis_data %>% mutate(group = factor(group, levels = c("HC", "GAD")), eventname = factor(eventname, levels = c("baseline_year_1_arm_1", "2_year_follow_up_y_arm_1")), sex = factor(sex), site_name = factor(site_name), family_id = factor(family_id))

## Run 20 Published-Structure Models ##
omnibus_results <- list(); emm_results <- list(); contrast_results <- list(); diagnostic_results <- list()
for (i in seq_len(nrow(metric_manifest))) {
  dv <- metric_manifest$column_name[[i]]; dv_label <- metric_manifest$DV_Summary[[i]]
  model_formula <- stats::as.formula(paste0(dv, " ~ group + rsfmri_c_ngd_meanmotion + sex + eventname + (1 | site_name) + (1 | family_id)"))
  model_attempt <- tryCatch(capture_model_warning(lmerTest::lmer(model_formula, data = analysis_data, REML = TRUE, na.action = na.omit)), error = function(e) list(value = NULL, warning = "", error = conditionMessage(e)))
  if (is.null(model_attempt$value)) stop("Model failed for ", dv_label, ": ", model_attempt$error)
  model <- model_attempt$value
  if (stats::nobs(model) != expected_total_n) stop(dv_label, " model used ", stats::nobs(model), " observations rather than 2969.")
  anova_result <- car::Anova(model, type = "II", test.statistic = "F")
  if (!"group" %in% rownames(anova_result)) stop("Group omnibus row was not found for ", dv_label, ".")
  fixed_effects <- summary(model)$coefficients
  group_beta_name <- grep("^groupGAD$", rownames(fixed_effects), value = TRUE)
  if (length(group_beta_name) != 1L) stop("Could not identify the GAD-vs-HC fixed-effect coefficient.")
  omnibus_results[[i]] <- tibble(analysis_order = i, DV = dv, DV_Summary = dv_label, n_obs = stats::nobs(model), group_beta_GAD_minus_HC = fixed_effects[group_beta_name, "Estimate"], group_beta_SE = fixed_effects[group_beta_name, "Std. Error"], group_beta_t = fixed_effects[group_beta_name, "t value"], group_beta_p = fixed_effects[group_beta_name, "Pr(>|t|)"], group_F = anova_result["group", "F"], group_df_num = anova_result["group", "Df"], group_df_den = anova_result["group", "Df.res"], group_p = anova_result["group", "Pr(>F)"])
  emm <- emmeans::emmeans(model, ~ group)
  emm_results[[i]] <- as.data.frame(emm) %>% as_tibble() %>% mutate(analysis_order = i, DV = dv, DV_Summary = dv_label, .before = 1)
  gad_minus_hc <- emmeans::contrast(emm, method = list("GAD - HC" = c(-1, 1)), adjust = "none")
  contrast_results[[i]] <- as.data.frame(summary(gad_minus_hc, infer = c(TRUE, TRUE))) %>% as_tibble() %>% mutate(analysis_order = i, DV = dv, DV_Summary = dv_label, .before = 1)
  convergence_messages <- model@optinfo$conv$lme4$messages
  diagnostic_results[[i]] <- tibble(analysis_order = i, DV = dv, DV_Summary = dv_label, n_obs = stats::nobs(model), singular = lme4::isSingular(model, tol = 1e-4), optimizer = as.character(model@optinfo$optimizer), convergence_message = if (is.null(convergence_messages)) "" else paste(convergence_messages, collapse = " | "), captured_warning = model_attempt$warning)
}
omnibus_results <- bind_rows(omnibus_results) %>% mutate(group_p_fdr_across_20 = p.adjust(group_p, method = "BH")) %>% arrange(analysis_order)
emm_results <- bind_rows(emm_results) %>% arrange(analysis_order, group)
contrast_results <- bind_rows(contrast_results) %>% mutate(p_fdr_across_20 = p.adjust(p.value, method = "BH")) %>% arrange(analysis_order)
diagnostic_results <- bind_rows(diagnostic_results) %>% arrange(analysis_order)

## Sample Characteristics ##
sample_characteristics <- analysis_data %>% group_by(group) %>% summarise(n = n(), baseline_n = sum(eventname == "baseline_year_1_arm_1"), year2_n = sum(eventname == "2_year_follow_up_y_arm_1"), female_n = sum(as.character(sex) == "F", na.rm = TRUE), mean_age_months = mean(interview_age, na.rm = TRUE), sd_age_months = sd(interview_age, na.rm = TRUE), mean_FD = mean(rsfmri_c_ngd_meanmotion), sd_FD = sd(rsfmri_c_ngd_meanmotion), .groups = "drop")

## Output ##
readr::write_csv(omnibus_results, omnibus_out_path)
readr::write_csv(emm_results, emm_out_path)
readr::write_csv(contrast_results, contrast_out_path)
readr::write_csv(diagnostic_results, diagnostics_out_path)
readr::write_csv(sample_characteristics, sample_out_path)
message("SUCCESS: all 20 corrected parent/youth GAD-vs-HC models completed using the exact historical n = 2969 sample.")
