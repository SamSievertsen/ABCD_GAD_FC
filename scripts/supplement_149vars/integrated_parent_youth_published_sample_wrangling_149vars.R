## Setup ##
library(dplyr)
library(readr)
library(tidyr)
options(digits = 8, scipen = 999)

## Paths ##
published_scaffold_path <- "./data_processed/supplement/GAD_HC_resampled_merged_groups.csv"
reporter_source_path <- "./data_processed/supplement/integrated_gad_reporter_data.csv"
corrected_imaging_all_rows_path <- "./data_processed/main_analysis/corrected_rsfmri_data_all_rows.csv"
corrected_imaging_validation_path <- "./data_processed/main_analysis/subset_qcd_imaging_data_149vars.csv"
qc_source_path <- "./data_raw/abcd_imgincl01.csv"
family_data_path <- "./data_raw/acspsw03.txt"
metric_manifest_path <- "./results/results_149_vars/repeated_measures_dv_manifest_149vars.csv"
output_dir <- "./data_processed/supplement_149vars"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
analysis_data_out_path <- file.path(output_dir, "integrated_parent_youth_GAD_HC_analysis_data_published_sample_149vars.csv")
validation_out_path <- file.path(output_dir, "integrated_parent_youth_published_sample_validation_summary.csv")
group_event_out_path <- file.path(output_dir, "integrated_parent_youth_published_sample_group_event_counts.csv")
reporter_out_path <- file.path(output_dir, "integrated_parent_youth_published_sample_reporter_counts.csv")
imaging_coverage_out_path <- file.path(output_dir, "integrated_parent_youth_published_sample_imaging_coverage.csv")
source_comparison_out_path <- file.path(output_dir, "integrated_parent_youth_corrected_imaging_source_comparison.csv")

## Constants ##
analysis_events <- c("baseline_year_1_arm_1", "2_year_follow_up_y_arm_1")
expected_total_n <- 2969L
expected_n_sites <- 22L
expected_group_counts <- tibble::tribble(
  ~group, ~expected_n,
  "GAD", 210L,
  "HC", 2759L)
expected_group_event_counts <- tibble::tribble(
  ~group, ~eventname, ~expected_n,
  "GAD", "baseline_year_1_arm_1", 116L,
  "GAD", "2_year_follow_up_y_arm_1", 94L,
  "HC", "baseline_year_1_arm_1", 1503L,
  "HC", "2_year_follow_up_y_arm_1", 1256L)
expected_reporter_counts <- tibble::tribble(
  ~GAD_Source, ~expected_n,
  "Concordant", 7L,
  "Parent", 157L,
  "Youth", 46L)
numeric_comparison_tolerance <- 1e-12

## Helpers ##
clean_character <- function(x) dplyr::na_if(trimws(as.character(x)), "")
assert_columns <- function(data, required, dataset_name) {
  missing_columns <- setdiff(required, names(data))
  if (length(missing_columns) > 0L) stop(dataset_name, " is missing required columns: ", paste(missing_columns, collapse = ", "), ".")
}
standardize_subject_id <- function(data, dataset_name, id_candidates = c("subjectkey", "src_subject_id"), compare_existing_subjectkey = TRUE) {
  matching_ids <- intersect(id_candidates, names(data))
  if (length(matching_ids) == 0L) stop(dataset_name, " contains no supported participant-ID column.")
  id_column <- matching_ids[[1]]
  standardized_id <- clean_character(data[[id_column]])
  if (isTRUE(compare_existing_subjectkey) && "subjectkey" %in% names(data) && id_column != "subjectkey") {
    existing_subjectkey <- clean_character(data$subjectkey)
    both_observed <- !is.na(existing_subjectkey) & !is.na(standardized_id)
    if (any(existing_subjectkey[both_observed] != standardized_id[both_observed])) stop(dataset_name, " contains disagreeing participant-ID columns.")
  }
  data$subjectkey <- standardized_id
  if (any(is.na(data$subjectkey))) stop(dataset_name, " contains missing participant identifiers.")
  message(dataset_name, ": using ", id_column, " as the participant identifier.")
  data
}
assert_unique_subject_event <- function(data, dataset_name) {
  dup <- data %>% count(subjectkey, eventname, name = "n_rows") %>% filter(n_rows > 1L)
  if (nrow(dup) > 0L) stop(dataset_name, " contains duplicated subject-event rows.")
}
assert_exact_counts <- function(data, expected_counts, grouping_variables, dataset_name) {
  observed <- data %>% group_by(across(all_of(grouping_variables))) %>% summarise(observed_n = n(), .groups = "drop")
  check <- expected_counts %>% full_join(observed, by = grouping_variables) %>% mutate(expected_n = replace_na(expected_n, 0L), observed_n = replace_na(observed_n, 0L), matches = expected_n == observed_n)
  if (any(!check$matches)) { print(check); stop(dataset_name, " does not match the audited historical counts.") }
}
write_csv_safely <- function(data, path) { dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE); readr::write_csv(data, path); message("Output written: ", path) }

## Manifest ##
metric_manifest <- readr::read_csv(metric_manifest_path, show_col_types = FALSE) %>%
  transmute(analysis_order = suppressWarnings(as.integer(analysis_order)), column_name = trimws(as.character(column_name))) %>%
  arrange(analysis_order)
if (nrow(metric_manifest) != 20L || n_distinct(metric_manifest$analysis_order) != 20L || n_distinct(metric_manifest$column_name) != 20L || any(is.na(metric_manifest$analysis_order)) || any(is.na(metric_manifest$column_name))) stop("The connectivity manifest must contain exactly 20 unique outcomes.")
if (!identical(metric_manifest$analysis_order, seq_len(20L))) stop("The connectivity manifest analysis_order must be exactly 1 through 20.")
connectivity_vars <- metric_manifest$column_name

## Freeze Historical Integrated Sample ##
published_scaffold <- readr::read_csv(published_scaffold_path, show_col_types = FALSE) %>%
  standardize_subject_id("Published parent/youth GAD-HC scaffold", c("src_subject_id", "subjectkey")) %>%
  mutate(eventname = clean_character(eventname), group = clean_character(group), interview_age = suppressWarnings(as.numeric(interview_age)), sex = clean_character(sex), site_name = clean_character(site_name), scaffold_row_order = row_number()) %>%
  filter(eventname %in% analysis_events)
assert_columns(published_scaffold, c("subjectkey", "eventname", "group", "interview_age", "sex", "site_name"), "Published parent/youth GAD-HC scaffold")
assert_unique_subject_event(published_scaffold, "Published parent/youth GAD-HC scaffold")
if (nrow(published_scaffold) != expected_total_n || n_distinct(published_scaffold$subjectkey) != expected_total_n) stop("The published integrated scaffold must contain exactly 2969 unique participants.")
if (n_distinct(published_scaffold$site_name) != expected_n_sites) stop("The published integrated scaffold must contain exactly 22 sites.")
assert_exact_counts(published_scaffold, expected_group_counts, "group", "Published parent/youth group distribution")
assert_exact_counts(published_scaffold, expected_group_event_counts, c("group", "eventname"), "Published parent/youth group-by-event distribution")

## Reporter-Source Validation ##
reporter_source <- readr::read_csv(reporter_source_path, show_col_types = FALSE) %>%
  standardize_subject_id("Historical GAD reporter-source file", c("src_subject_id", "subjectkey")) %>%
  mutate(eventname = clean_character(eventname), GAD_Source = clean_character(GAD_Source)) %>%
  select(subjectkey, eventname, GAD_Source)
assert_unique_subject_event(reporter_source, "Historical GAD reporter-source file")
published_gad_reporters <- published_scaffold %>% filter(group == "GAD") %>% select(subjectkey, eventname) %>% left_join(reporter_source, by = c("subjectkey", "eventname"))
if (any(is.na(published_gad_reporters$GAD_Source))) stop("At least one historical GAD row is missing reporter-source information.")
assert_exact_counts(published_gad_reporters, expected_reporter_counts, "GAD_Source", "Historical GAD reporter-source distribution")

## Corrected Imaging ##
corrected_imaging_all_rows <- readr::read_csv(corrected_imaging_all_rows_path, show_col_types = FALSE) %>% standardize_subject_id("Full corrected rs-fMRI source")
assert_columns(corrected_imaging_all_rows, c("subjectkey", "eventname", "rsfmri_c_ngd_meanmotion", connectivity_vars), "Full corrected rs-fMRI source")
corrected_imaging_all_rows <- corrected_imaging_all_rows %>%
  mutate(eventname = clean_character(eventname), rsfmri_c_ngd_meanmotion = suppressWarnings(as.numeric(rsfmri_c_ngd_meanmotion)), across(all_of(connectivity_vars), ~ suppressWarnings(as.numeric(.x)))) %>%
  filter(eventname %in% analysis_events) %>%
  select(subjectkey, eventname, rsfmri_c_ngd_meanmotion, all_of(connectivity_vars)) %>%
  mutate(corrected_imaging_row_present = TRUE)
assert_unique_subject_event(corrected_imaging_all_rows, "Full corrected rs-fMRI source")

## Cross-Validate Corrected Source ##
source_comparison <- tibble(variable = character(), n_overlapping_nonmissing = integer(), n_mismatched = integer(), maximum_absolute_difference = double())
if (file.exists(corrected_imaging_validation_path)) {
  corrected_imaging_validation <- readr::read_csv(corrected_imaging_validation_path, show_col_types = FALSE) %>%
    standardize_subject_id("Primary corrected 149-variable validation source") %>%
    mutate(eventname = clean_character(eventname), rsfmri_c_ngd_meanmotion = suppressWarnings(as.numeric(rsfmri_c_ngd_meanmotion)), across(all_of(connectivity_vars), ~ suppressWarnings(as.numeric(.x)))) %>%
    filter(eventname %in% analysis_events) %>%
    select(subjectkey, eventname, rsfmri_c_ngd_meanmotion, all_of(connectivity_vars))
  assert_unique_subject_event(corrected_imaging_validation, "Primary corrected 149-variable validation source")
  overlapping_sources <- corrected_imaging_all_rows %>% inner_join(corrected_imaging_validation, by = c("subjectkey", "eventname"), suffix = c("_full", "_validation"))
  if (nrow(overlapping_sources) == 0L) stop("The two corrected imaging sources have no overlapping rows.")
  comparison_vars <- c("rsfmri_c_ngd_meanmotion", connectivity_vars)
  source_comparison <- bind_rows(lapply(comparison_vars, function(variable) {
    full_values <- overlapping_sources[[paste0(variable, "_full")]]
    validation_values <- overlapping_sources[[paste0(variable, "_validation")]]
    observed_pair <- !is.na(full_values) & !is.na(validation_values)
    differences <- abs(full_values[observed_pair] - validation_values[observed_pair])
    tibble(variable = variable, n_overlapping_nonmissing = sum(observed_pair), n_mismatched = sum(differences > numeric_comparison_tolerance), maximum_absolute_difference = if (length(differences) == 0L) NA_real_ else max(differences))
  }))
  if (any(source_comparison$n_mismatched > 0L)) { print(filter(source_comparison, n_mismatched > 0L)); stop("The full corrected imaging source disagrees with the validated subset on overlapping rows.") }
} else {
  source_comparison <- tibble(variable = "Validation subset unavailable", n_overlapping_nonmissing = NA_integer_, n_mismatched = NA_integer_, maximum_absolute_difference = NA_real_)
  warning("The corrected validation subset was not found.")
}

## Direct QC ##
direct_qc <- readr::read_csv(qc_source_path, show_col_types = FALSE) %>%
  slice(-1) %>%
  standardize_subject_id("Direct rs-fMRI QC source", id_candidates = "src_subject_id", compare_existing_subjectkey = FALSE) %>%
  mutate(eventname = clean_character(eventname), imgincl_rsfmri_include = suppressWarnings(as.numeric(imgincl_rsfmri_include))) %>%
  filter(eventname %in% analysis_events) %>%
  select(subjectkey, eventname, imgincl_rsfmri_include)
assert_unique_subject_event(direct_qc, "Direct rs-fMRI QC source")

## Family ID ##
family_data <- readr::read_tsv(family_data_path, show_col_types = FALSE) %>%
  standardize_subject_id("Family ID source") %>%
  mutate(eventname = clean_character(eventname), family_id = clean_character(rel_family_id)) %>%
  filter(eventname == "baseline_year_1_arm_1") %>%
  select(subjectkey, family_id) %>% distinct()
if (nrow(family_data %>% count(subjectkey) %>% filter(n > 1L)) > 0L) stop("The family-ID source has duplicated baseline participant rows.")

## Attach Without Changing Historical Membership ##
analysis_data <- published_scaffold %>%
  left_join(published_gad_reporters, by = c("subjectkey", "eventname")) %>%
  left_join(corrected_imaging_all_rows, by = c("subjectkey", "eventname")) %>%
  left_join(direct_qc, by = c("subjectkey", "eventname")) %>%
  left_join(family_data, by = "subjectkey") %>%
  mutate(GAD_Source = if_else(group == "HC" & is.na(GAD_Source), "HC", GAD_Source))
if (nrow(analysis_data) != expected_total_n || n_distinct(analysis_data$subjectkey) != expected_total_n) stop("Joining corrected data changed the historical sample size.")
if (!identical(analysis_data$subjectkey, published_scaffold$subjectkey) || !identical(analysis_data$eventname, published_scaffold$eventname) || !identical(analysis_data$group, published_scaffold$group) || !identical(analysis_data$scaffold_row_order, published_scaffold$scaffold_row_order)) stop("Joining corrected data changed participant order, event assignment, or diagnostic group.")
complete_all_20 <- apply(!is.na(analysis_data[connectivity_vars]), 1, all)
analysis_missingness <- tibble(
  criterion = c("No corrected imaging match", "Missing mean motion", "Missing at least one corrected outcome", "No direct QC match", "Direct rs-fMRI QC is not 1", "Missing family ID"),
  n_rows = c(sum(is.na(analysis_data$corrected_imaging_row_present)), sum(is.na(analysis_data$rsfmri_c_ngd_meanmotion)), sum(!complete_all_20), sum(is.na(analysis_data$imgincl_rsfmri_include)), sum(is.na(analysis_data$imgincl_rsfmri_include) | analysis_data$imgincl_rsfmri_include != 1), sum(is.na(analysis_data$family_id))))
if (any(analysis_missingness$n_rows > 0L)) { print(analysis_missingness); stop("The frozen historical sample cannot be analyzed unchanged. Do not drop/replace rows; audit the failed criterion.") }

imaging_coverage <- analysis_data %>% mutate(complete_all_20_outcomes = complete_all_20) %>% group_by(group, eventname) %>% summarise(n = n(), n_corrected_imaging_matches = sum(corrected_imaging_row_present %in% TRUE), n_complete_mean_motion = sum(!is.na(rsfmri_c_ngd_meanmotion)), n_complete_all_20_outcomes = sum(complete_all_20_outcomes), n_direct_qc_pass = sum(imgincl_rsfmri_include == 1, na.rm = TRUE), n_family_id = sum(!is.na(family_id)), .groups = "drop")

final_analysis_data <- analysis_data %>% transmute(subjectkey, interview_age, sex, site_name, eventname, group, GAD_Source, family_id, rsfmri_c_ngd_meanmotion, across(all_of(connectivity_vars)))
assert_unique_subject_event(final_analysis_data, "Final integrated parent/youth analysis dataset")
assert_exact_counts(final_analysis_data, expected_group_counts, "group", "Final integrated group distribution")
assert_exact_counts(final_analysis_data, expected_group_event_counts, c("group", "eventname"), "Final integrated group-by-event distribution")

validation_summary <- tibble(
  check = c("Rows", "Unique participants", "Unique subject-event keys", "Number of sites", "GAD rows", "HC rows", "Rows missing corrected imaging", "Rows missing mean motion", "Rows missing any of 20 outcomes", "Rows failing/missing direct rs-fMRI QC", "Rows missing family ID"),
  observed = c(nrow(final_analysis_data), n_distinct(final_analysis_data$subjectkey), n_distinct(paste(final_analysis_data$subjectkey, final_analysis_data$eventname, sep = "||")), n_distinct(final_analysis_data$site_name), sum(final_analysis_data$group == "GAD"), sum(final_analysis_data$group == "HC"), analysis_missingness$n_rows[analysis_missingness$criterion == "No corrected imaging match"], analysis_missingness$n_rows[analysis_missingness$criterion == "Missing mean motion"], analysis_missingness$n_rows[analysis_missingness$criterion == "Missing at least one corrected outcome"], analysis_missingness$n_rows[analysis_missingness$criterion == "Direct rs-fMRI QC is not 1"], analysis_missingness$n_rows[analysis_missingness$criterion == "Missing family ID"]))
group_event_counts <- final_analysis_data %>% count(group, eventname, name = "n") %>% arrange(group, eventname)
reporter_counts <- final_analysis_data %>% filter(group == "GAD") %>% count(eventname, GAD_Source, name = "n") %>% arrange(eventname, GAD_Source)

## Output ##
write_csv_safely(final_analysis_data, analysis_data_out_path)
write_csv_safely(validation_summary, validation_out_path)
write_csv_safely(group_event_counts, group_event_out_path)
write_csv_safely(reporter_counts, reporter_out_path)
write_csv_safely(imaging_coverage, imaging_coverage_out_path)
write_csv_safely(source_comparison, source_comparison_out_path)
message("SUCCESS: exact historical parent/youth GAD-HC sample preserved (n = 2969) and all 20 corrected outcomes attached without dropping, reassigning, or resampling participants.")
