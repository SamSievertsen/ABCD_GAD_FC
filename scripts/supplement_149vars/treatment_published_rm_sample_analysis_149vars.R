## Setup ##
library(dplyr)
library(readr)
library(tidyr)
library(purrr)
library(lme4)
library(lmerTest)
library(car)
options(digits = 8, scipen = 999, contrasts = c("contr.treatment", "contr.poly"))

## Paths ##
analysis_data_path <- "./data_processed/supplement_149vars/treatment_connectivity_analysis_data_published_rm_cohort_149vars.csv"
metric_manifest_path <- "./results/results_149_vars/repeated_measures_dv_manifest_149vars.csv"
results_dir <- "./results/results_149_vars/supplement/treatment_published_rm_cohort"
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
binary_results_out_path <- file.path(results_dir, "treatment_binary_connectivity_results.csv")
four_level_results_out_path <- file.path(results_dir, "treatment_four_level_connectivity_results.csv")
diagnostics_out_path <- file.path(results_dir, "treatment_connectivity_model_diagnostics.csv")
utilization_tests_out_path <- file.path(results_dir, "treatment_utilization_global_tests.csv")
pairwise_treatment_out_path <- file.path(results_dir, "treatment_status_pairwise_group_tests.csv")
sample_counts_out_path <- file.path(results_dir, "treatment_analysis_sample_counts.csv")

## Constants ##
analysis_events <- c("baseline_year_1_arm_1", "2_year_follow_up_y_arm_1")
expected_subjects <- 119L
expected_rows <- 238L
expected_group_counts <- tibble::tribble(~group, ~expected_n, "Continuous GAD", 12L, "GAD Converter", 55L, "GAD Remitter", 52L)
expected_four_level_counts <- tibble::tribble(~treatment_status, ~expected_n, "baseline_and_followup_tx", 53L, "no_tx_history", 22L, "tx_after_baseline", 28L, "tx_before_baseline", 16L)
expected_binary_counts <- tibble::tribble(~treatment_bw_baseline_2y, ~expected_n, "no_tx_bw_baseline_2y", 38L, "tx_bw_baseline_2y", 81L)

# Correct identities of the five FC metrics carried into the published
# treatment sensitivity analyses. These are retained ONLY as a historical
# multiplicity comparator; the primary updated correction is across all 20.
published_five_corrected_vars <- c(
  "rsfmri_c_ngd_vta_ngd_vta",     # Within-VAN
  "rsfmri_cor_ngd_au_scs_cdelh",  # Previously labeled CON - Left Amygdala
  "rsfmri_cor_ngd_smh_scs_thplh", # Previously labeled CON - Left Caudate
  "rsfmri_cor_ngd_smh_scs_pllh",  # Previously labeled DMN - Left Putamen
  "rsfmri_cor_ngd_vta_scs_plrh")  # Previously labeled SN - Left Putamen

## Manifest and Labels ##
metric_manifest <- readr::read_csv(metric_manifest_path, show_col_types = FALSE) %>% transmute(analysis_order = suppressWarnings(as.integer(analysis_order)), column_name = trimws(as.character(column_name))) %>% arrange(analysis_order)
if (nrow(metric_manifest) != 20L || n_distinct(metric_manifest$analysis_order) != 20L || n_distinct(metric_manifest$column_name) != 20L || !identical(metric_manifest$analysis_order, seq_len(20L))) stop("The connectivity manifest must contain 20 ordered outcomes.")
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
  warnings <- character(); value <- withCallingHandlers(expr, warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") }); list(value = value, warning = paste(unique(warnings), collapse = " | "))
}

## Analysis Dataset ##
analysis_data <- readr::read_csv(analysis_data_path, show_col_types = FALSE)
assert_columns(analysis_data, c("subjectkey", "group", "eventname", "sex", "site_name", "family_id", "rsfmri_c_ngd_meanmotion", "treatment_status", "treatment_bw_baseline_2y", "ever_treated", "new_services", "dropped_services", connectivity_vars), "Treatment connectivity analysis dataset")
analysis_data <- analysis_data %>%
  mutate(subjectkey = clean_character(subjectkey), group = clean_character(group), eventname = clean_character(eventname), sex = clean_character(sex), site_name = clean_character(site_name), family_id = clean_character(family_id), treatment_status = clean_character(treatment_status), treatment_bw_baseline_2y = clean_character(treatment_bw_baseline_2y), ever_treated = as.logical(ever_treated), new_services = suppressWarnings(as.integer(new_services)), dropped_services = suppressWarnings(as.integer(dropped_services)), rsfmri_c_ngd_meanmotion = suppressWarnings(as.numeric(rsfmri_c_ngd_meanmotion)), across(all_of(connectivity_vars), ~ suppressWarnings(as.numeric(.x)))) %>%
  filter(eventname %in% analysis_events)
if (nrow(analysis_data) != expected_rows || n_distinct(analysis_data$subjectkey) != expected_subjects) stop("Treatment analysis data must contain 119 participants / 238 rows.")
subject_level <- analysis_data %>% distinct(subjectkey, group, treatment_status, treatment_bw_baseline_2y, ever_treated, new_services, dropped_services)
if (nrow(subject_level) != expected_subjects) stop("Treatment variables are not stable within participant.")
assert_exact_counts(distinct(subject_level, subjectkey, group), expected_group_counts, "group", "Treatment GAD subgroup distribution")
assert_exact_counts(subject_level, expected_four_level_counts, "treatment_status", "Four-level treatment distribution")
assert_exact_counts(subject_level, expected_binary_counts, "treatment_bw_baseline_2y", "Binary treatment distribution")
if (any(is.na(analysis_data[c("subjectkey", "group", "eventname", "sex", "site_name", "family_id", "rsfmri_c_ngd_meanmotion", "treatment_status", "treatment_bw_baseline_2y")])) || any(!complete.cases(analysis_data[connectivity_vars]))) stop("Treatment analysis data contains missing required model values.")
# Match the historical factor coding for direct comparability with the
# published Type III tests. In the historical script, as.factor(eventname)
# ordered "2_year_follow_up_y_arm_1" before "baseline_year_1_arm_1", so the
# treatment main effect is the treatment-group difference AT 2-year follow-up.
# The treatment x time interaction is invariant to this reference-level choice.
analysis_data <- analysis_data %>%
  mutate(
    subjectkey = factor(subjectkey),
    group = factor(
      group,
      levels = c(
        "Continuous GAD",
        "GAD Converter",
        "GAD Remitter")),
    eventname = factor(
      eventname,
      levels = c(
        "2_year_follow_up_y_arm_1",
        "baseline_year_1_arm_1")),
    treatment_bw_baseline_2y = factor(
      treatment_bw_baseline_2y,
      levels = c(
        "no_tx_bw_baseline_2y",
        "tx_bw_baseline_2y")),
    treatment_status = factor(
      treatment_status,
      levels = c(
        "no_tx_history",
        "baseline_and_followup_tx",
        "tx_after_baseline",
        "tx_before_baseline")),
    sex = factor(sex),
    site_name = factor(site_name),
    family_id = factor(family_id))
subject_level <- analysis_data %>% distinct(subjectkey, group, treatment_status, treatment_bw_baseline_2y, ever_treated, new_services, dropped_services)

## Treatment Utilization Tests Across GAD Trajectories ##
ever_table <- table(subject_level$group, subject_level$ever_treated); ever_fisher <- fisher.test(ever_table)
new_table <- table(subject_level$group, subject_level$new_services); new_fisher <- fisher.test(new_table)
dropped_table <- table(subject_level$group, subject_level$dropped_services); dropped_fisher <- fisher.test(dropped_table)
four_table <- table(subject_level$group, subject_level$treatment_status); four_chisq <- suppressWarnings(chisq.test(four_table)); four_fisher <- fisher.test(four_table)
utilization_tests <- bind_rows(
  tibble(test = "Any treatment through 2-year follow-up by GAD subgroup", method = "Fisher exact", statistic = NA_real_, df = NA_real_, p = ever_fisher$p.value),
  tibble(test = "Treatment initiated after baseline by GAD subgroup", method = "Fisher exact", statistic = NA_real_, df = NA_real_, p = new_fisher$p.value),
  tibble(test = "Treatment before baseline only by GAD subgroup", method = "Fisher exact", statistic = NA_real_, df = NA_real_, p = dropped_fisher$p.value),
  tibble(test = "Four-level treatment history by GAD subgroup", method = "Pearson chi-square", statistic = unname(four_chisq$statistic), df = unname(four_chisq$parameter), p = four_chisq$p.value),
  tibble(test = "Four-level treatment history by GAD subgroup", method = "Fisher exact", statistic = NA_real_, df = NA_real_, p = four_fisher$p.value))

## Historical Pairwise Treatment-Status Tests ##
group_pairs <- combn(levels(subject_level$group), 2, simplify = FALSE)
treatment_levels <- levels(subject_level$treatment_status)
pairwise_treatment_results <- bind_rows(lapply(group_pairs, function(group_pair) {
  bind_rows(lapply(treatment_levels, function(current_treatment) {
    pair_data <- subject_level %>%
      filter(group %in% group_pair) %>%
      droplevels() %>%
      mutate(
        current_status =
          treatment_status == current_treatment)
    contingency <- table(pair_data$group, pair_data$current_status)
    chi <- suppressWarnings(chisq.test(contingency))
    tibble(group_1 = group_pair[[1]], group_2 = group_pair[[2]], treatment_status = current_treatment, chi_square = unname(chi$statistic), df = unname(chi$parameter), p = chi$p.value)
  }))
})) %>% mutate(p_fdr_across_12 = p.adjust(p, method = "BH"))

## Mixed-Effects Model Function ##
run_treatment_family <- function(treatment_variable, family_label) {
  family_results <- list(); family_diagnostics <- list()
  for (i in seq_len(nrow(metric_manifest))) {
    dv <- metric_manifest$column_name[[i]]; dv_label <- metric_manifest$DV_Summary[[i]]
    model_formula <- stats::as.formula(paste0(dv, " ~ ", treatment_variable, " * eventname + rsfmri_c_ngd_meanmotion + sex + (1 | subjectkey) + (1 | site_name) + (1 | family_id)"))
    model_attempt <- tryCatch(capture_model_warning(lmerTest::lmer(model_formula, data = analysis_data, REML = TRUE, na.action = na.omit)), error = function(e) list(value = NULL, warning = "", error = conditionMessage(e)))
    if (is.null(model_attempt$value)) stop(family_label, " model failed for ", dv_label, ": ", model_attempt$error)
    model <- model_attempt$value
    if (stats::nobs(model) != expected_rows) stop(family_label, " / ", dv_label, " used ", stats::nobs(model), " rows rather than 238.")
    anova_result <- car::Anova(model, type = "III", test.statistic = "F")
    interaction_candidates <- c(paste0(treatment_variable, ":eventname"), paste0("eventname:", treatment_variable))
    interaction_row <- interaction_candidates[interaction_candidates %in% rownames(anova_result)]
    if (length(interaction_row) != 1L) stop("Could not uniquely identify the treatment-by-time interaction for ", family_label, " / ", dv_label, ".")
    if (!treatment_variable %in% rownames(anova_result)) stop("Could not identify the treatment main-effect row for ", family_label, " / ", dv_label, ".")
    family_results[[i]] <- tibble(
      model_family = family_label,
      analysis_order = i,
      DV = dv,
      DV_Summary = dv_label,
      n_obs = stats::nobs(model),
      treatment_main_effect_reference_timepoint =
        "2_year_follow_up_y_arm_1",
      treatment_F =
        anova_result[treatment_variable, "F"],
      treatment_df_num =
        anova_result[treatment_variable, "Df"],
      treatment_df_den =
        anova_result[treatment_variable, "Df.res"],
      treatment_p =
        anova_result[treatment_variable, "Pr(>F)"],
      time_F =
        anova_result["eventname", "F"],
      time_df_num =
        anova_result["eventname", "Df"],
      time_df_den =
        anova_result["eventname", "Df.res"],
      time_p =
        anova_result["eventname", "Pr(>F)"],
      treatment_x_time_F =
        anova_result[interaction_row, "F"],
      treatment_x_time_df_num =
        anova_result[interaction_row, "Df"],
      treatment_x_time_df_den =
        anova_result[interaction_row, "Df.res"],
      treatment_x_time_p =
        anova_result[interaction_row, "Pr(>F)"])
    convergence_messages <- model@optinfo$conv$lme4$messages
    family_diagnostics[[i]] <- tibble(model_family = family_label, analysis_order = i, DV = dv, DV_Summary = dv_label, n_obs = stats::nobs(model), singular = lme4::isSingular(model, tol = 1e-4), optimizer = as.character(model@optinfo$optimizer), convergence_message = if (is.null(convergence_messages)) "" else paste(convergence_messages, collapse = " | "), captured_warning = model_attempt$warning)
  }
  results <- bind_rows(family_results) %>%
    mutate(
      treatment_p_fdr_across_20 =
        p.adjust(treatment_p, method = "BH"),
      treatment_x_time_p_fdr_across_20 =
        p.adjust(treatment_x_time_p, method = "BH")) %>%
    arrange(analysis_order)

  # Historical comparator: reproduce the multiplicity family used when only
  # the five published GAD-associated FC metrics were carried into treatment
  # sensitivity analyses. Do not interpret this as the primary updated FDR.
  results$treatment_p_fdr_across_published_5 <- NA_real_
  results$treatment_x_time_p_fdr_across_published_5 <- NA_real_

  published_five_rows <-
    results$DV %in% published_five_corrected_vars

  if (sum(published_five_rows) != 5L) {
    stop(
      "Five corrected historical treatment outcomes must be present ",
      "for the published-five FDR comparator.")
  }

  results$treatment_p_fdr_across_published_5[
    published_five_rows] <-
    p.adjust(
      results$treatment_p[published_five_rows],
      method = "BH")

  results$treatment_x_time_p_fdr_across_published_5[
    published_five_rows] <-
    p.adjust(
      results$treatment_x_time_p[published_five_rows],
      method = "BH")

  diagnostics <- bind_rows(family_diagnostics) %>%
    arrange(analysis_order)

  list(results = results, diagnostics = diagnostics)
}

## Run Both Published Treatment Model Families ##
binary_models <- run_treatment_family("treatment_bw_baseline_2y", "Binary treatment between baseline and 2Y")
four_level_models <- run_treatment_family("treatment_status", "Four-level treatment history")
model_diagnostics <- bind_rows(binary_models$diagnostics, four_level_models$diagnostics)
sample_counts <- subject_level %>% count(group, treatment_status, treatment_bw_baseline_2y, ever_treated, name = "n") %>% arrange(group, treatment_status)

## Output ##
readr::write_csv(binary_models$results, binary_results_out_path)
readr::write_csv(four_level_models$results, four_level_results_out_path)
readr::write_csv(model_diagnostics, diagnostics_out_path)
readr::write_csv(utilization_tests, utilization_tests_out_path)
readr::write_csv(pairwise_treatment_results, pairwise_treatment_out_path)
readr::write_csv(sample_counts, sample_counts_out_path)
message("SUCCESS: treatment sensitivity analyses completed across all 20 corrected connectivity outcomes for the 119-person GAD subset of the prioritized original repeated-measures cohort.")
