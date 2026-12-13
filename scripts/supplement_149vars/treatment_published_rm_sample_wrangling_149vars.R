## Setup ##
library(dplyr)
library(readr)
library(tidyr)
options(digits = 8, scipen = 999)

## Paths ##
published_rm_149vars_path <- "./data_processed/main_analysis/repeated_measures_grouped_imaging_data_149vars_published_cohort_sensitivity.csv"
historical_treatment_path <- "./data_processed/supplement/treatment_data.csv"
metric_manifest_path <- "./results/results_149_vars/repeated_measures_dv_manifest_149vars.csv"
output_dir <- "./data_processed/supplement_149vars"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
analysis_data_out_path <- file.path(output_dir, "treatment_connectivity_analysis_data_published_rm_cohort_149vars.csv")
subject_level_out_path <- file.path(output_dir, "treatment_subject_level_classification_published_rm_cohort.csv")
validation_out_path <- file.path(output_dir, "treatment_published_rm_sample_validation_summary.csv")
group_treatment_counts_out_path <- file.path(output_dir, "treatment_published_rm_group_treatment_counts.csv")

## Constants ##
analysis_events <- c("baseline_year_1_arm_1", "2_year_follow_up_y_arm_1")
expected_rm_subjects <- 2074L
expected_rm_rows <- 4148L
expected_gad_subjects <- 119L
expected_gad_rows <- 238L
expected_rm_group_counts <- tibble::tribble(
  ~group, ~expected_n,
  "Control", 1955L,
  "Continuous GAD", 12L,
  "GAD Converter", 55L,
  "GAD Remitter", 52L)
expected_four_level_counts <- tibble::tribble(
  ~treatment_status, ~expected_n,
  "baseline_and_followup_tx", 53L,
  "no_tx_history", 22L,
  "tx_after_baseline", 28L,
  "tx_before_baseline", 16L)
expected_binary_counts <- tibble::tribble(
  ~treatment_bw_baseline_2y, ~expected_n,
  "no_tx_bw_baseline_2y", 38L,
  "tx_bw_baseline_2y", 81L)

## Helpers ##
clean_character <- function(x) dplyr::na_if(trimws(as.character(x)), "")
assert_columns <- function(data, required, dataset_name) { missing_columns <- setdiff(required, names(data)); if (length(missing_columns) > 0L) stop(dataset_name, " is missing required columns: ", paste(missing_columns, collapse = ", "), ".") }
assert_exact_counts <- function(data, expected_counts, grouping_variables, dataset_name) {
  observed <- data %>% group_by(across(all_of(grouping_variables))) %>% summarise(observed_n = n(), .groups = "drop")
  check <- expected_counts %>% full_join(observed, by = grouping_variables) %>% mutate(expected_n = replace_na(expected_n, 0L), observed_n = replace_na(observed_n, 0L), matches = expected_n == observed_n)
  if (any(!check$matches)) { print(check); stop(dataset_name, " does not match the audited historical counts.") }
}
standardize_family_id <- function(data) {
  if ("family_id" %in% names(data)) { data$family_id <- clean_character(data$family_id); return(data) }
  if ("rel_family_id" %in% names(data)) { data$family_id <- clean_character(data$rel_family_id); return(data) }
  stop("Corrected repeated-measures data contains neither family_id nor rel_family_id.")
}

## Manifest ##
metric_manifest <- readr::read_csv(metric_manifest_path, show_col_types = FALSE) %>% transmute(analysis_order = suppressWarnings(as.integer(analysis_order)), column_name = trimws(as.character(column_name))) %>% arrange(analysis_order)
if (nrow(metric_manifest) != 20L || n_distinct(metric_manifest$analysis_order) != 20L || n_distinct(metric_manifest$column_name) != 20L || !identical(metric_manifest$analysis_order, seq_len(20L))) stop("The connectivity manifest must contain exactly 20 ordered outcomes.")
connectivity_vars <- metric_manifest$column_name

## Freeze and Validate Corrected Published Repeated-Measures Cohort ##
rm_data <- readr::read_csv(published_rm_149vars_path, show_col_types = FALSE) %>% standardize_family_id()
assert_columns(rm_data, c("subjectkey", "eventname", "group", "sex", "site_name", "family_id", "rsfmri_c_ngd_meanmotion", connectivity_vars), "Corrected published repeated-measures cohort")
rm_data <- rm_data %>% mutate(subjectkey = clean_character(subjectkey), eventname = clean_character(eventname), group = clean_character(group), sex = clean_character(sex), site_name = clean_character(site_name), family_id = clean_character(family_id), rsfmri_c_ngd_meanmotion = suppressWarnings(as.numeric(rsfmri_c_ngd_meanmotion)), across(all_of(connectivity_vars), ~ suppressWarnings(as.numeric(.x)))) %>% filter(eventname %in% analysis_events)
if (nrow(rm_data) != expected_rm_rows || n_distinct(rm_data$subjectkey) != expected_rm_subjects) stop("The corrected published repeated-measures file must contain exactly 2074 participants / 4148 rows.")
if (nrow(rm_data %>% count(subjectkey, eventname) %>% filter(n > 1L)) > 0L) stop("Repeated-measures data contains duplicated subject-event rows.")
participant_wave_counts <- rm_data %>% count(subjectkey, name = "n_rows")
if (any(participant_wave_counts$n_rows != 2L)) stop("Every participant must contribute exactly two repeated-measures rows.")
rm_subject_groups <- rm_data %>% distinct(subjectkey, group)
if (nrow(rm_subject_groups) != expected_rm_subjects) stop("At least one participant has inconsistent longitudinal group labels.")
assert_exact_counts(rm_subject_groups, expected_rm_group_counts, "group", "Published repeated-measures group distribution")
if (any(is.na(rm_data$rsfmri_c_ngd_meanmotion)) || any(!complete.cases(rm_data[connectivity_vars])) || any(is.na(rm_data$family_id)) || any(is.na(rm_data$site_name)) || any(is.na(rm_data$sex))) stop("The corrected published repeated-measures cohort has missing model data. Do not drop rows; audit the source.")

## Historical Treatment Classification ##
treatment_data <- readr::read_csv(historical_treatment_path, show_col_types = FALSE) %>%
  mutate(src_subject_id = clean_character(src_subject_id), eventname = clean_character(eventname), treatment_status = clean_character(treatment_status), received_any_treatment = suppressWarnings(as.numeric(received_any_treatment))) %>%
  filter(eventname %in% analysis_events)
assert_columns(treatment_data, c("src_subject_id", "eventname", "treatment_status", "received_any_treatment"), "Historical treatment data")
gad_rm <- rm_data %>% filter(group != "Control")
if (nrow(gad_rm) != expected_gad_rows || n_distinct(gad_rm$subjectkey) != expected_gad_subjects) stop("The corrected repeated-measures GAD subset must contain 119 participants / 238 rows.")
treatment_for_gad <- treatment_data %>% semi_join(distinct(gad_rm, subjectkey), by = c("src_subject_id" = "subjectkey"))
status_consistency <- treatment_for_gad %>% group_by(src_subject_id) %>% summarise(n_nonmissing_statuses = n_distinct(treatment_status[!is.na(treatment_status)]), .groups = "drop")
if (any(status_consistency$n_nonmissing_statuses > 1L)) stop("Treatment status is inconsistent across rows for at least one participant.")
treatment_subject_level <- treatment_for_gad %>%
  group_by(src_subject_id) %>%
  summarise(
    treatment_status = { observed <- unique(treatment_status[!is.na(treatment_status)]); if (length(observed) == 1L) observed else NA_character_ },
    ever_treated = { observed <- received_any_treatment[!is.na(received_any_treatment)]; if (length(observed) == 0L) NA else any(observed == 1) },
    .groups = "drop") %>%
  mutate(
    treatment_bw_baseline_2y = case_when(
      treatment_status %in% c("baseline_and_followup_tx", "tx_after_baseline") ~ "tx_bw_baseline_2y",
      treatment_status %in% c("no_tx_history", "tx_before_baseline") ~ "no_tx_bw_baseline_2y",
      TRUE ~ NA_character_),
    new_services = if_else(treatment_status == "tx_after_baseline", 1L, 0L, missing = NA_integer_),
    dropped_services = if_else(treatment_status == "tx_before_baseline", 1L, 0L, missing = NA_integer_))
if (nrow(treatment_subject_level) != expected_gad_subjects || any(is.na(treatment_subject_level$treatment_status)) || any(is.na(treatment_subject_level$treatment_bw_baseline_2y)) || any(is.na(treatment_subject_level$ever_treated))) stop("All 119 historical longitudinal GAD participants must have complete treatment classification.")
assert_exact_counts(treatment_subject_level, expected_four_level_counts, "treatment_status", "Four-level treatment distribution")
assert_exact_counts(treatment_subject_level, expected_binary_counts, "treatment_bw_baseline_2y", "Binary treatment-between-waves distribution")

## Attach Treatment Classification ##
analysis_data <- gad_rm %>% left_join(treatment_subject_level, by = c("subjectkey" = "src_subject_id"))
if (nrow(analysis_data) != expected_gad_rows || n_distinct(analysis_data$subjectkey) != expected_gad_subjects) stop("Joining treatment classification changed the GAD cohort.")
if (any(is.na(analysis_data$treatment_status)) || any(is.na(analysis_data$treatment_bw_baseline_2y))) stop("Treatment classification failed to merge for at least one GAD participant.")

## Aggregate Audit ##
group_treatment_counts <- analysis_data %>% distinct(subjectkey, group, treatment_status, treatment_bw_baseline_2y, ever_treated) %>% count(group, treatment_status, treatment_bw_baseline_2y, ever_treated, name = "n") %>% arrange(group, treatment_status)
validation_summary <- tibble(
  check = c("Repeated-measures rows", "Repeated-measures participants", "Repeated-measures GAD rows", "Repeated-measures GAD participants", "GAD participants with complete four-level treatment status", "GAD participants with complete binary between-waves treatment status", "Rows with complete mean motion", "Rows with all 20 corrected outcomes"),
  observed = c(nrow(rm_data), n_distinct(rm_data$subjectkey), nrow(analysis_data), n_distinct(analysis_data$subjectkey), n_distinct(analysis_data$subjectkey[!is.na(analysis_data$treatment_status)]), n_distinct(analysis_data$subjectkey[!is.na(analysis_data$treatment_bw_baseline_2y)]), sum(!is.na(analysis_data$rsfmri_c_ngd_meanmotion)), sum(complete.cases(analysis_data[connectivity_vars]))))
final_analysis_data <- analysis_data %>% select(subjectkey, group, eventname, sex, site_name, family_id, rsfmri_c_ngd_meanmotion, treatment_status, treatment_bw_baseline_2y, ever_treated, new_services, dropped_services, all_of(connectivity_vars))

## Output ##
readr::write_csv(final_analysis_data, analysis_data_out_path)
readr::write_csv(treatment_subject_level, subject_level_out_path)
readr::write_csv(validation_summary, validation_out_path)
readr::write_csv(group_treatment_counts, group_treatment_counts_out_path)
message("SUCCESS: treatment classifications preserved for all 119 GAD participants in the corrected original repeated-measures cohort.")
