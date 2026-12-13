# Supplementary Tables S13-S15: recover missing nuisance-covariate statistics.
# Run from repository root. Only local aggregate exports; no analysis inputs
# or finalized result CSVs overwritten. Same specifications as the successful
# integrated_parent_youth_published_sample_analysis_149vars.R and
# treatment_published_rm_sample_analysis_149vars.R (final Y2 reference).
(function() {
  suppressPackageStartupMessages({
    library(readr)
    library(dplyr)
    library(lmerTest)
    library(car)
  })
  old <- options(contrasts = c('contr.treatment', 'contr.poly'))
  on.exit(options(old), add = TRUE)
  r <- 'results/results_149_vars'
  out <- file.path(r, 'manuscript_tables_inputs')
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  ck <- function(ok, msg)
    if (!isTRUE(ok))
      stop(msg, call. = FALSE)
  rd <- function(p)
    read_csv(p, show_col_types = FALSE)
  ids <- rd(file.path(r, 'repeated_measures_dv_manifest_149vars.csv'))$column_name
  ck(length(ids) == 20L &&
       !anyDuplicated(ids),
     'Invalid FC manifest')
  bl <- 'baseline_year_1_arm_1'
  y2 <- '2_year_follow_up_y_arm_1'
  base <- 'data_processed/supplement_149vars'
  py <- rd(
    file.path(
      base,
      'integrated_parent_youth_GAD_HC_analysis_data_published_sample_149vars.csv'
    )
  )
  tx <- rd(
    file.path(
      base,
      'treatment_connectivity_analysis_data_published_rm_cohort_149vars.csv'
    )
  )
  clean <- function(d, extra) {
    d <- d %>% mutate(across(all_of(
      c(
        'subjectkey',
        'group',
        'eventname',
        'sex',
        'site_name',
        'family_id',
        extra
      )
    ),  ~ na_if(trimws(
      as.character(.x)
    ), '')), across(all_of(c(
      'rsfmri_c_ngd_meanmotion', ids
    )), as.numeric))
    ck(all(complete.cases(d[c(
      'subjectkey',
      'group',
      'eventname',
      'sex',
      'site_name',
      'family_id',
      'rsfmri_c_ngd_meanmotion',
      extra,
      ids
    )])), 'Missing model variables')
    ck(
      all(d$eventname %in% c(bl, y2)) &&
        !anyDuplicated(d[c('subjectkey', 'eventname')]),
      'Unexpected participant/assessment rows'
    )
    d %>% mutate(across(c(sex, site_name, family_id), factor))
  }
  py <- clean(py, character()) %>% mutate(group = factor(group, levels =
                                                           c('HC', 'GAD')),
                                          eventname = factor(eventname, levels = c(bl, y2)))
  ck(
    nrow(py) == 2969L &&
      n_distinct(py$subjectkey) == 2969L &&
      identical(as.integer(table(py$group)), c(2759L, 210L)),
    'S13 cohort mismatch'
  )
  tx <- clean(tx, c('treatment_bw_baseline_2y', 'treatment_status')) %>% mutate(
    subjectkey = factor(subjectkey),
    group = factor(
      group,
      levels = c('Continuous GAD', 'GAD Converter', 'GAD Remitter')
    ),
    eventname = factor(eventname, levels = c(y2, bl)),
    treatment_bw_baseline_2y = factor(
      treatment_bw_baseline_2y,
      levels = c('no_tx_bw_baseline_2y', 'tx_bw_baseline_2y')
    ),
    treatment_status = factor(
      treatment_status,
      levels = c(
        'no_tx_history',
        'baseline_and_followup_tx',
        'tx_after_baseline',
        'tx_before_baseline'
      )
    )
  )
  subj <- distinct(tx,
                   subjectkey,
                   group,
                   treatment_status,
                   treatment_bw_baseline_2y)
  ck(
    nrow(tx) == 238L &&
      nrow(subj) == 119L &&
      all(table(tx$subjectkey) == 2L) &&
      all(table(tx$subjectkey, tx$eventname) == 1L) &&
      identical(as.integer(table(subj$group)), c(12L, 55L, 52L)) &&
      identical(as.integer(table(
        subj$treatment_status
      )), c(22L, 53L, 28L, 16L)) &&
      identical(as.integer(table(
        subj$treatment_bw_baseline_2y
      )), c(38L, 81L)),
    'S14/S15 cohort/treatment mismatch'
  )
  ref_py <- rd(
    file.path(
      r,
      'supplement/integrated_parent_youth_published_sample/integrated_parent_youth_connectivity_omnibus_results.csv'
    )
  )
  tx_dir <- file.path(r, 'supplement/treatment_published_rm_cohort')
  ref_b <- rd(file.path(tx_dir, 'treatment_binary_connectivity_results.csv'))
  ref_f <- rd(file.path(tx_dir, 'treatment_four_level_connectivity_results.csv'))
  compare <- function(x, y, tol, what)
    ck(
      length(x) == length(y) &&
        all(is.finite(x) &
              is.finite(y) & abs(x - y) <= tol),
      paste('Parity failed:', what)
    )
  run <- function(d, ref, predictor = NULL, table_id) {
    ck(
      nrow(ref) == 20L &&
        !anyDuplicated(ref$DV) &&
        setequal(ref$DV, ids) &&
        all(ref$n_obs == nrow(d)),
      paste(table_id, 'reference mismatch')
    )
    if (!is.null(predictor))
      ck(
        all(ref$treatment_main_effect_reference_timepoint == y2),
        'Treatment export not the final Y2-reference version'
      )
    bind_rows(lapply(ids, function(v) {
      message(table_id, ': ', v)
      form <- if (is.null(predictor))
        paste(
          v,
          '~ group + rsfmri_c_ngd_meanmotion + sex + eventname + (1 | site_name) + (1 | family_id)'
        )
      else
        paste(
          v,
          '~',
          predictor,
          '* eventname + rsfmri_c_ngd_meanmotion + sex + (1 | subjectkey) + (1 | site_name) + (1 | family_id)'
        )
      m <- lmerTest::lmer(
        as.formula(form),
        data = d,
        REML = TRUE,
        na.action = na.omit
      )
      ck(nobs(m) == nrow(d), 'Model sample mismatch')
      a <- car::Anova(m,
                      type = if (is.null(predictor))
                        'II'
                      else
                        'III',
                      test.statistic = 'F')
      co <- coef(summary(m))
      z <- ref[ref$DV == v, ]
      av <- function(term)
        as.numeric(unlist(a[term, c('F', 'Df', 'Df.res', 'Pr(>F)')], use.names =
                            FALSE))
      parity <- function(term, prefix) {
        b <- av(term)
        saved <- as.numeric(unlist(z[paste0(prefix, c('_F', '_df_num', '_df_den', '_p'))], use.names =
                                     FALSE))
        compare(b, saved, c(.001, 0, .1, 1e-5), paste(table_id, v, term))
        b - saved
      }
      if (is.null(predictor)) {
        dif <- parity('group', 'group')
        compare(
          co['groupGAD', c('Estimate', 'Std. Error', 't value', 'Pr(>|t|)')],
          as.numeric(unlist(z[c(
            'group_beta_GAD_minus_HC',
            'group_beta_SE',
            'group_beta_t',
            'group_beta_p'
          )], use.names = FALSE)),
          c(1e-6, 1e-6, .001, 1e-5),
          paste(v, 'GAD coefficient')
        )
      } else {
        it <- intersect(c(
          paste0(predictor, ':eventname'),
          paste0('eventname:', predictor)
        ), rownames(a))
        ck(length(it) == 1L, 'Missing interaction')
        dif <- c(
          parity(predictor, 'treatment'),
          parity(it, 'treatment_x_time'),
          parity('eventname', 'time')
        )
      }
      s <- av('sex')
      e <- av('eventname')
      mo <- co['rsfmri_c_ngd_meanmotion', ]
      tibble(
        table_id = table_id,
        DV = v,
        n_obs = nobs(m),
        saved_primary_p = if (is.null(predictor))
          z$group_p
        else
          z$treatment_p,
        saved_primary_F = if (is.null(predictor))
          z$group_F
        else
          z$treatment_F,
        saved_interaction_p = if (is.null(predictor))
          NA_real_
        else
          z$treatment_x_time_p,
        saved_interaction_F = if (is.null(predictor))
          NA_real_
        else
          z$treatment_x_time_F,
        saved_time_p = if (is.null(predictor))
          NA_real_
        else
          z$time_p,
        saved_time_F = if (is.null(predictor))
          NA_real_
        else
          z$time_F,
        motion_b = mo[['Estimate']],
        motion_t = mo[['t value']],
        motion_se = mo[['Std. Error']],
        motion_p = mo[['Pr(>|t|)']],
        sex_F = s[1],
        sex_df = s[2],
        sex_residual_df = s[3],
        sex_p = s[4],
        event_F = e[1],
        event_df = e[2],
        event_residual_df = e[3],
        event_p = e[4],
        max_absolute_F_difference = max(abs(dif[seq(1, length(dif), 4)])),
        max_absolute_p_difference = max(abs(dif[seq(4, length(dif), 4)])),
        singular = lme4::isSingular(m),
        convergence = paste(m@optinfo$conv$lme4$messages, collapse = '; ')
      )
    }))
  }
  ans <- bind_rows(
    run(py, ref_py, NULL, 'S13'),
    run(tx, ref_b, 'treatment_bw_baseline_2y', 'S14'),
    run(tx, ref_f, 'treatment_status', 'S15')
  )
  ck(nrow(ans) == 60L &&
       !anyDuplicated(ans[c('table_id', 'DV')]), 'Incomplete export')
  write_csv(ans,
            file.path(out, 'S13_S15_covariate_statistics_verified.csv'))
  message(
    'Saved 60 covariate rows after parity checks. Inspect convergence column; no original results overwritten.'
  )
})()
