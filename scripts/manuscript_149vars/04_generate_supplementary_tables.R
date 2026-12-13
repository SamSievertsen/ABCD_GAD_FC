# Build manuscript-ready CSV tables from validated aggregate results.
# Run at repository root. Original workbook is a LOCAL template, never edited.
# Set ABCD_GAD_SUPPLEMENT_TEMPLATE to its path if different from default.
# CSVs preserve title/header rows and column order; Excel merges/fonts/widths
# remain in the original workbook and are not representable in CSV.
(function() {
  suppressPackageStartupMessages({
    library(readr)
    library(readxl)
    library(dplyr)
  })
  opt <- options(digits = 15)
  on.exit(options(opt), add = TRUE)
  r <- 'results/results_149_vars'
  rm <- file.path(r, 'repeated_measures/published_cohort_sensitivity')
  sup <- file.path(r, 'supplement')
  dimdir <- file.path(r, 'dimensional')
  localdata <- 'data_processed/supplement_149vars'
  template <- Sys.getenv('ABCD_GAD_SUPPLEMENT_TEMPLATE',
                         'manuscript_inputs/Supplementary_Tables.xlsx')
  ck <- function(ok, msg)
    if (!isTRUE(ok))
      stop(msg, call. = FALSE)
  ck(
    file.exists(template),
    paste(
      'Place the original Supplementary_Tables.xlsx at',
      template,
      'or set ABCD_GAD_SUPPLEMENT_TEMPLATE.'
    )
  )
  ck(all(paste('Table S', 1:17, sep = '') %in% excel_sheets(template)),
     'Original 17-sheet workbook required')
  out <- file.path(r,
                   'supplementary_tables',
                   format(Sys.time(), '%Y%m%d_%H%M%S'))
  ck(!dir.exists(out),
     'Output run directory already exists; retry after one second')
  dir.create(file.path(out, 'body_only'), recursive = TRUE)
  dir.create(file.path(out, 'internal_QA'))
  dir.create(file.path(out, 'author_review_alternatives', 'body_only'),
             recursive = TRUE)
  rd <- function(p)
    read_csv(p, show_col_types = FALSE)
  mat <- function(n, nr, nc)
    as.matrix(
      read_excel(
        template,
        sheet = paste0('Table S', n),
        range = cell_limits(c(1, 1), c(nr, nc)),
        col_names = FALSE,
        col_types = 'text',
        .name_repair = 'minimal'
      )
    )
  # Format each number separately in fixed decimal notation. Do not round to a
  # fixed number of decimal places (very small nonzero p-values must survive).
  fmt <- function(x) {
    if (!is.numeric(x))
      return(as.character(x))
    ans <- vapply(x, function(v)
      if (is.na(v))
        NA_character_
      else
        format(
          v,
          digits = 16,
          trim = TRUE,
          scientific = FALSE
        ), character(1), USE.NAMES = FALSE)
    ok <- is.finite(x)
    back <- suppressWarnings(as.numeric(ans[ok]))
    ck(
      all(is.finite(back)) && all(abs(back - x[ok]) <= 1e-14 * abs(x[ok])) &&
        all((back == 0) == (x[ok] == 0)),
      'Decimal formatting changed a numeric statistic'
    )
    ans
  }
  # Keep unrounded numeric results (including small p-values); no '<.0001' substitutions.
  pack <- function(...) {
    a <- lapply(list(...), function(x)
      if (is.data.frame(x) ||
          is.matrix(x))
        as.data.frame(x)
      else
        data.frame(x))
    do.call(cbind, lapply(a, function(x)
      as.data.frame(lapply(x, fmt), check.names = FALSE)))
  }
  fields <- function(d, names) {
    ck(all(names %in% colnames(d)), paste('Missing fields:', paste(setdiff(
      names, colnames(d)
    ), collapse = ', ')))
    d[, names, drop = FALSE]
  }
  finite <- function(d, fields_) {
    z <- fields(d, fields_)
    ck(all(vapply(z, function(x)
      is.numeric(x) &&
        all(is.finite(x)), logical(1))),
      paste(
        'Missing/nonfinite statistics:',
        paste(fields_, collapse = ', ')
      ))
  }
  bh <- function(p, q, what)
    ck(
      length(p) == length(q) &&
        all(is.finite(p) &
              p >= 0 &
              p <= 1 &
              is.finite(q)) &&
        max(abs(p.adjust(p, 'BH') - q)) < 1e-8,
      paste('FDR mismatch:', what)
    )
  manifest <- rd(file.path(r, 'repeated_measures_dv_manifest_149vars.csv')) %>% arrange(analysis_order)
  ids <- manifest$column_name
  ck(length(ids) == 20L &&
       !anyDuplicated(ids),
     'Invalid outcome manifest')
  van <- 'rsfmri_c_ngd_vta_ngd_vta'
  region_order <- c('thplh',
                    'thprh',
                    'cdelh',
                    'cderh',
                    'ptlh',
                    'ptrh',
                    'pllh',
                    'plrh')
  scorder <- unlist(lapply(c('au', 'smh', 'vta'), function(n)
    paste0('rsfmri_cor_ngd_', n, '_scs_', region_order)))
  ordered <- c(van, 'rsfmri_c_ngd_ad_ngd_sa', scorder[scorder %in% ids])
  ck(length(ordered) == 20L &&
       setequal(ids, ordered),
     'Outcome order mismatch')
  cc <- c(
    ad = 'AN',
    cgc = 'CON',
    dt = 'DMN',
    dla = 'DAN',
    fo = 'FPN',
    sa = 'SN',
    vta = 'VAN',
    smh = 'SMHN'
  )
  sc <- c(
    au = 'AN',
    cerc = 'CON',
    df = 'DMN',
    dsa = 'DAN',
    fopa = 'FPN',
    sa = 'SN',
    vta = 'VAN',
    smh = 'SMHN'
  )
  reg <- c(
    aa = 'Accumbens Area',
    ag = 'Amygdala',
    cde = 'Caudate',
    hp = 'Hippocampus',
    pt = 'Putamen',
    pl = 'Pallidum',
    thp = 'Thalamus'
  )
  label <- function(v)
    vapply(v, function(s) {
      a <- regmatches(s, regexec('^rsfmri_c_ngd_([a-z]+)_ngd_([a-z]+)$', s))[[1]]
      if (length(a) == 3L &&
          all(a[2:3] %in% names(cc)))
        return(if (a[2] == a[3])
          paste0('Within-', cc[a[2]])
          else
            paste(cc[a[2]], cc[a[3]], sep = ' - '))
      a <- regmatches(s,
                      regexec('^rsfmri_cor_ngd_([a-z]+)_scs_([a-z]+)(lh|rh)$', s))[[1]]
      ck(
        length(a) == 4L &&
          a[2] %in% names(sc) &&
          a[3] %in% names(reg),
        paste('Unrecognized FC identity:', s)
      )
      paste(sc[a[2]], '-', if (a[4] == 'lh')
        'Left'
        else
          'Right', reg[a[3]])
    }, character(1), USE.NAMES = FALSE)
  order20 <- function(d, id = 'DV') {
    ck(
      nrow(d) == 20L &&
        !anyDuplicated(d[[id]]) &&
        setequal(d[[id]], ids),
      'Unexpected 20-outcome result family'
    )
    d[match(ordered, d[[id]]), , drop = FALSE]
  }
  stat <- function(d, prefix) {
    f <- paste0(prefix,
                c(
                  '_f_value',
                  '_numerator_df',
                  '_denominator_df',
                  '_p_value'
                ))
    finite(d, f)
    fields(d, f)
  }
  slope <- function(d, prefix, q = NULL) {
    f <- paste0(prefix,
                c('_estimate', '_t_value', '_std_error', '_p_value'))
    if (!is.null(q))
      f <- c(f, q)
    finite(d, f)
    fields(d, f)
  }
  fullstat <- function(d, prefix) {
    f <- paste0(prefix, c('_F', '_df_num', '_df_den', '_p'))
    finite(d, f)
    fields(d, f)
  }
  status <- list()
  changes <- list()
  record <- function(id, state, detail) {
    status[[length(status) + 1L]] <<- data.frame(table = id,
                                                 status = state,
                                                 detail = detail)
  }
  delta <- function(id, cell, old, new, why) {
    changes[[length(changes) + 1L]] <<- data.frame(
      table = id,
      cell = cell,
      old = as.character(old),
      new = as.character(new),
      reason = why
    )
  }
  put <- function(id,
                  header,
                  body,
                  detail,
                  review = FALSE,
                  alternative = FALSE) {
    b <- as.matrix(body)
    h <- as.matrix(header)
    ck(ncol(h) == ncol(b), paste(id, 'column count mismatch'))
    ck(!any(
      grepl('^[+-]?[0-9]+([.][0-9]+)?[eE][+-]?[0-9]+$', b),
      na.rm = TRUE
    ),
    paste(id, 'Scientific notation remains in table body'))
    n <- paste0('Table_', id, if (review)
      '_REVIEW_ONLY'
      else
        '', '.csv')
    dest <- if (alternative)
      file.path(out, 'author_review_alternatives')
    else
      out
    write_excel_csv(
      as.data.frame(rbind(h, b), stringsAsFactors = FALSE),
      file.path(dest, n),
      col_names = FALSE,
      na = ''
    )
    write_excel_csv(
      as.data.frame(b, stringsAsFactors = FALSE),
      file.path(dest, 'body_only', n),
      col_names = FALSE,
      na = ''
    )
    record(
      id,
      if (review)
        'REVIEW_REQUIRED'
      else if (alternative)
        'AUTHOR_REVIEW_ALTERNATIVE'
      else
        'GENERATED',
      paste0(nrow(b), ' body rows; ', ncol(b), ' columns; ', detail)
    )
  }
  run <- function(id, fun)
    tryCatch(
      fun(),
      error = function(e) {
        record(id, 'BLOCKED', conditionMessage(e))
        message(id, ': ', conditionMessage(e))
        invisible(NULL)
      }
    )
  header <- function(n, k) {
    h <- mat(n, 3, k)
    h[1, 1] <- gsub('across 94 functional', 'across 149 functional', h[1, 1], fixed =
                      TRUE)
    h[1, 1] <- gsub('5 GAD-associated', '20 GAD-associated', h[1, 1], fixed =
                      TRUE)
    h[1, 1] <- gsub('5 GAD associated', '20 GAD-associated', h[1, 1], fixed =
                      TRUE)
    h
  }
  # S1 remains one numbered family, with two adjacent sub-tables. S1A follows
  # original 94 variable order; S1B is expanded. No renumbering S2-S17.
  cross <- function(which) {
    all <- rd(file.path(
      r,
      'site_visit_all_full_model_results_149vars_verified.csv'
    ))
    orig <- rd(file.path(r, 'site_visit_corrected_original94_verified.csv'))
    o <- mat(1, 97, 19)[4:97, 1:2, drop = FALSE]
    ck(
      nrow(all) == 149L &&
        !anyDuplicated(all$DV) &&
        nrow(orig) == 94L &&
        !anyDuplicated(orig$DV) &&
        setequal(orig$DV, o[, 1]) &&
        all(orig$DV %in% all$DV) &&
        all(all$n == 3322 &
              all$n_HC == 3158 &
              all$n_GAD == 164),
      'Cross-sectional cohort/family mismatch'
    )
    ck(all(label(o[, 1]) == o[, 2]), 'Original anatomical name mapping differs')
    ck(all(abs(orig$p - all$p[match(orig$DV, all$DV)]) < 1e-12), 'Original/expanded raw p mismatch')
    bh(all$p, all$q, '149')
    bh(orig$p, orig$q_original94, '94')
    ck(setequal(all$DV[all$q <= .05], ids) &&
         all(orig$q_original94 > .05),
       'Significant set mismatch')
    d <- if (which == 'A')
      orig[match(o[, 1], orig$DV), ]
    else
      all[order(grepl('^rsfmri_cor_', all$DV), all$DV), ]
    q <- if (which == 'A')
      'q_original94'
    else
      'q'
    f <- c(
      'F',
      'df',
      'residual_df',
      'p',
      q,
      'motion_beta',
      'motion_t',
      'motion_SE',
      'motion_p',
      'sex_F',
      'sex_df',
      'sex_residual_df',
      'sex_p',
      'event_F',
      'event_df',
      'event_residual_df',
      'event_p'
    )
    finite(d, f)
    h <- mat(1, 3, 19)
    h[1, 1] <- paste0(
      'Supplementary Table 1',
      which,
      '. Linear mixed effect model statistics for youth with generalized anxiety disorder (GAD) versus healthy control (HC) group comparison and fixed effect covariates across ',
      if (which == 'A')
        'the corrected original 94'
      else
        'the expanded 149',
      ' functional connectivity metrics.'
    )
    put(
      paste0('S1', which),
      h,
      pack(d$DV, label(d$DV), fields(d, f)),
      paste('BH across', nrow(d), 'metrics')
    )
  }
  run('S1A', function()
    cross('A'))
  run('S1B', function()
    cross('B'))
  # Optional single-table representation of BOTH FDR families and the historical
  # numerical-data provenance. Use the same official old -> correct mapping
  # used by the imaging correction scripts, not matching by raw p-value.
  run('S1_combined', function() {
    a <- rd(file.path(
      r,
      'site_visit_all_full_model_results_149vars_verified.csv'
    ))
    o <- rd(file.path(r, 'site_visit_corrected_original94_verified.csv'))
    hist <- mat(1, 97, 19)[4:97, 1:2, drop = FALSE]
    ck(
      nrow(a) == 149L &&
        !anyDuplicated(a$DV) && nrow(o) == 94L && !anyDuplicated(o$DV) &&
        setequal(o$DV, hist[, 1]) &&
        all(o$DV %in% a$DV) && all(a$n == 3322 & a$n_HC == 3158 &
                                     a$n_GAD == 164),
      'Combined S1 cohort/family mismatch'
    )
    ck(all(label(hist[, 1]) == hist[, 2]) &&
         all(abs(o$p - a$p[match(o$DV, a$DV)]) < 1e-12),
       'Combined S1 label/raw p mismatch')
    bh(a$p, a$q, 'Combined S1 149')
    bh(o$p, o$q_original94, 'Combined S1 94')
    ck(
      setequal(a$DV[a$q <= .05], ids) &&
        all(o$q_original94 > .05),
      'Combined S1 significance mismatch'
    )
    map_path <- 'data_raw/rsfmri_gpnet_aseg_correction.csv'
    ck(
      file.exists(map_path),
      'Official correction map is missing; cannot verify combined S1 historical labels'
    )
    m <- rd(map_path)
    ck(all(
      c('name_nda (previously used)', 'name_nda (correct)') %in% names(m)
    ), 'Correction mapping columns missing')
    m <- m %>% transmute(old = trimws(as.character(.data[['name_nda (previously used)']])),
                         correct = trimws(as.character(.data[['name_nda (correct)']]))) %>%
      filter(!is.na(old), !is.na(correct), old != '', correct != '') %>% distinct()
    ck(
      !anyDuplicated(m$old),
      'Correction map has ambiguous old labels; review historical provenance'
    )
    # As in the patch script, an unlisted column retains its original name.
    k <- match(hist[, 1], m$old)
    mapped <- ifelse(is.na(k), hist[, 1], m$correct[k])
    ck(!anyNA(mapped) &&
         !anyDuplicated(mapped),
       'Ambiguous historical metric mapping')
    known_old <- c(
      'rsfmri_cor_ngd_cerc_scs_aglh',
      'rsfmri_cor_ngd_cerc_scs_cdelh',
      'rsfmri_cor_ngd_df_scs_ptlh',
      'rsfmri_cor_ngd_sa_scs_ptlh',
      van
    )
    known_new <- c(
      'rsfmri_cor_ngd_au_scs_cdelh',
      'rsfmri_cor_ngd_smh_scs_thplh',
      'rsfmri_cor_ngd_smh_scs_pllh',
      'rsfmri_cor_ngd_vta_scs_plrh',
      van
    )
    ck(
      all(mapped[match(known_old, hist[, 1])] == known_new),
      'Correction mapping direction failed known published findings'
    )
    # Audit all 94 historical numerical identities, including any outside 149.
    map_audit <- data.frame(
      historical_NDA_name = hist[, 1],
      historical_label = hist[, 2],
      corrected_NDA_name = mapped,
      explicit_map_entry = !is.na(k),
      in_expanded149 = mapped %in% a$DV
    )
    write_excel_csv(map_audit,
                    file.path(out, 'internal_QA/S1_historical_label_mapping.csv'))
    a <- a[order(grepl('^rsfmri_cor_', a$DV), a$DV), ]
    member <- a$DV %in% o$DV
    q94 <- o$q_original94[match(a$DV, o$DV)]
    previous <- hist[match(a$DV, mapped), 2]
    ck(
      sum(member) == 94L &&
        sum(!is.na(q94)) == 94L &&
        sum(!is.na(previous)) == sum(map_audit$in_expanded149),
      'Combined S1 provenance mismatch'
    )
    f <- c(
      'F',
      'df',
      'residual_df',
      'p',
      'q',
      'motion_beta',
      'motion_t',
      'motion_SE',
      'motion_p',
      'sex_F',
      'sex_df',
      'sex_residual_df',
      'sex_p',
      'event_F',
      'event_df',
      'event_residual_df',
      'event_p'
    )
    finite(a, f)
    h <- mat(1, 3, 19)
    h[1, 1] <- 'Supplementary Table 1. Linear mixed effect model statistics for GAD versus HC and fixed effect covariates across 149 corrected functional connectivity metrics, with the corrected original 94-metric FDR family and historical label provenance.'
    h[3, 7] <- 'FDR P Value (149 metrics)'
    h <- cbind(
      h,
      c(NA, 'Corrected original 94 family', 'Included'),
      c(NA, 'Corrected original 94 family', 'FDR P Value (94 metrics)'),
      c(
        NA,
        'Historical analysis',
        'Label originally assigned to these numerical values'
      )
    )
    outside <- sum(!map_audit$in_expanded149)
    put(
      'S1',
      h,
      pack(
        a$DV,
        label(a$DV),
        fields(a, f),
        ifelse(member, 'Yes', 'No'),
        q94,
        previous
      ),
      paste0(
        '149 and 94 BH families; ',
        sum(!is.na(previous)),
        ' historical numerical identities represented; ',
        outside,
        ' outside expanded set (see mapping audit). Blank historical label means no matching historical analyzed variable under the correction map.'
      ),
      alternative = TRUE
    )
  })
  # Shared demographic helpers. Recalculate all count percentages from counts
  # and denominator; use original completed-years age convention.
  msd <- function(m, s)
    sprintf('%.2f \u00b1 %.2f', m, s)
  np <- function(n, N) {
    ck(all(is.finite(n) &
             is.finite(N) &
             n >= 0 &
             n <= N &
             N > 0),
       'Invalid count/denominator')
    sprintf('%d (%.2f%%)', as.integer(n), 100 * n / N)
  }
  wide <- function(path, key = 'variable') {
    d <- rd(path)
    ck(key %in% names(d) &&
         !anyDuplicated(d[[key]]),
       'Invalid demographic row keys')
    d
  }
  val <- function(d, row, cols, key = 'variable') {
    ck(row %in% d[[key]] &&
         all(cols %in% names(d)),
       paste('Missing demographic field:', row))
    as.numeric(unlist(d[d[[key]] == row, cols, drop = FALSE], use.names = FALSE))
  }
  demographic <- function(n,
                          file,
                          groups,
                          counts,
                          cohort_file,
                          groupvar) {
    d <- wide(file)
    h <- mat(n, 2, length(groups) + 1L)
    b <- mat(n, 21, length(groups) + 1L)[3:21, , drop = FALSE]
    b[1, 1] <- 'Group N'
    N <- val(d, 'group_n', groups)
    ck(identical(as.integer(N), as.integer(counts)),
       'Legacy demographic counts mismatch')
    x <- rd(cohort_file)
    ck(
      nrow(x) == tail(N, 1) &&
        !anyNA(x$subjectkey) &&
        !anyDuplicated(x$subjectkey),
      'Current cohort mismatch'
    )
    g <- if (groupvar == 'GAD_Source')
      ifelse(x$group == 'HC', 'HC', x$GAD_Source)
    else
      x[[groupvar]]
    ck(!anyNA(g) &&
         setequal(unique(g), head(groups, -1)),
       'Current diagnostic groups mismatch')
    for (j in seq_along(groups)) {
      z <- if (groups[j] == 'whole_sample')
        x
      else
        x[g == groups[j], ]
      ck(nrow(z) == N[j], 'Current group count mismatch')
      age <- floor(as.numeric(z$interview_age) / 12)
      fd <- z$rsfmri_c_ngd_meanmotion
      ck(all(is.finite(age)) &&
           all(is.finite(fd)),
         'Current age/FD missing')
      ck(abs(mean(fd) - val(d, 'mean_fd', groups[j])) < 1e-7 &&
           abs(sd(fd) - val(d, 'sd_fd', groups[j])) < 1e-7,
         'FD differs from legacy summary')
      ck(
        sum(z$sex == 'F', na.rm = TRUE) == val(d, 'n_female', groups[j]),
        'Sex count differs from legacy summary'
      )
      for (k in seq_along(c('G', 'P', 'S')))
        ck(
          sum(startsWith(
            as.character(z$site_name), c('G', 'P', 'S')[k]
          ), na.rm = TRUE) == val(d, paste0(
            'n_', c('ge', 'phillips', 'siemens')[k], '_scanner'
          ), groups[j]),
          'Scanner count differs from legacy summary'
        )
      # Compare group age in completed years; if different use current selected assessment values.
      old <- msd(val(d, 'mean_age', groups[j]), val(d, 'sd_age', groups[j]))
      new <- msd(mean(age), sd(age))
      if (old != new)
        delta(
          paste0('S', n),
          paste('Age', groups[j]),
          old,
          new,
          'Recomputed from current selected assessment using floor(months/12)'
        )
      b[2, j + 1L] <- new
    }
    b[1, -1] <- N
    b[3, -1] <- np(val(d, 'n_female', groups), N)
    b[4, 1] <- 'Framewise Displacement mm, Mean \u00b1 SD'
    b[4, -1] <- msd(val(d, 'mean_fd', groups), val(d, 'sd_fd', groups))
    for (k in seq_along(c('white', 'black', 'hispanic', 'asian', 'other')))
      b[5 + k, -1] <- np(val(d, paste0(
        'n_', c('white', 'black', 'hispanic', 'asian', 'other')[k]
      ), groups), N)
    for (k in seq_along(c('ge', 'phillips', 'siemens')))
      b[11 + k, -1] <- np(val(d, paste0(
        'n_', c('ge', 'phillips', 'siemens')[k], '_scanner'
      ), groups), N)
    for (k in seq_along(c('internalizing', 'externalizing', 'anxdep', 'dsm5_anx'))) {
      nm <- paste0(c('internalizing', 'externalizing', 'anxdep', 'dsm5_anx')[k],
                   '_cbcl')
      b[15 + k, -1] <- msd(val(d, paste0('mean_', nm), groups), val(d, paste0('sd_', nm), groups))
    }
    # All legacy categorical totals must sum across mutually exclusive groups.
    for (nm in c(
      'n_female',
      'n_white',
      'n_black',
      'n_hispanic',
      'n_asian',
      'n_other',
      'n_ge_scanner',
      'n_phillips_scanner',
      'n_siemens_scanner'
    )) {
      v <- val(d, nm, groups)
      ck(sum(head(v, -1)) == tail(v, 1),
         paste('Legacy whole sample count mismatch:', nm))
    }
    put(
      paste0('S', n),
      h,
      b,
      'Historical race/CBCL summaries; current cohort, sex, scanner and FD checked; completed-year age recomputed.'
    )
  }
  run('S2', function()
    demographic(
      2,
      'results/integrated_GAD_HC_sample_characteristics.csv',
      c('Parent', 'Youth', 'Concordant', 'HC', 'whole_sample'),
      c(157, 46, 7, 2759, 2969),
      file.path(
        localdata,
        'integrated_parent_youth_GAD_HC_analysis_data_published_sample_149vars.csv'
      ),
      'GAD_Source'
    ))
  # S3 historical count table: derive original-release parent diagnoses if the
  # local raw source is available; do not silently substitute another sample.
  bl <- 'baseline_year_1_arm_1'
  y2 <- '2_year_follow_up_y_arm_1'
  events <- c(bl, y2)
  keyed <- function(d) {
    if (!'subjectkey' %in% names(d) &&
        'src_subject_id' %in% names(d))
      d$subjectkey <- d$src_subject_id
    ck(all(c('subjectkey', 'eventname') %in% names(d)), 'Missing diagnostic keys')
    d %>% mutate(subjectkey = trimws(as.character(subjectkey)),
                 eventname = trimws(as.character(eventname)))
  }
  dx_join <- function(x, path, vars, require_all = FALSE) {
    src <- keyed(rd(path)) %>% select(subjectkey, eventname, all_of(vars)) %>% semi_join(x, by =
                                                                                           c('subjectkey', 'eventname'))
    ck(!anyDuplicated(src[c('subjectkey', 'eventname')]),
       'Duplicate diagnostic keys in selected sample')
    if (require_all)
      ck(nrow(src) == nrow(x),
         'Diagnostic source does not cover every selected assessment')
    x <- left_join(x, src, by = c('subjectkey', 'eventname'))
    ck(nrow(x) > 0, 'Missing diagnosis join')
    x
  }
  positive <- function(x) {
    s <- trimws(as.character(x))
    ck(all(is.na(s) |
             s %in% c('', '0', '1', '888', '555', '999')),
       'Unexpected diagnosis code; inspect locally')
    !is.na(s) & s == '1'
  }
  flags <- function(x, union = FALSE) {
    codes <- c('ksads_8_863', 'ksads_7_861', 'ksads_1_840')
    a <- sapply(codes, function(v)
      positive(x[[paste0(v, '_p')]]) |
        (if (union)
          positive(x[[paste0(v, '_t')]])
         else
           FALSE))
    anydx <- rowSums(a) > 0
    cbind(Current = TRUE,
          Only = !anydx,
          a,
          Any = anydx)
  }
  run('S3', function() {
    h <- mat(3, 2, 5)
    old <- mat(3, 8, 5)[3:8, , drop = FALSE]
    scaf <- keyed(rd(
      'data_processed/main_analysis/site_visit_analysis_data.csv'
    ))
    x <- scaf %>% filter(tolower(analysis_group) == 'gad') %>% select(subjectkey, eventname)
    ck(
      nrow(x) == 164L &&
        !anyDuplicated(x$subjectkey) &&
        identical(as.integer(table(
          factor(x$eventname, levels = events)
        )), c(99L, 65L)),
      'Original GAD assessment counts differ'
    )
    # The historical paper used parent-administered diagnoses. Use release-4
    # anxiety and release-5.1 MDD, as in integrated_diagnosis_counts.R.
    deriv <- tryCatch({
      z <- dx_join(
        x,
        'data_raw/ksads_raw_data.csv',
        c('ksads_8_863_p', 'ksads_7_861_p'),
        require_all = TRUE
      )
      z <- dx_join(z,
                   'data_raw/mh_p_ksads_ss.csv',
                   'ksads_1_840_p',
                   require_all = TRUE)
      f <- flags(z)
      sapply(events, function(e)
        colSums(f[z$eventname == e, , drop = FALSE]))
    }, error = function(e) {
      message('S3 diagnostic check: ', conditionMessage(e))
      NULL
    })
    hist <- cbind(as.numeric(old[, 2]), as.numeric(old[, 4]))
    ck(
      all(is.finite(hist)) &&
        all(hist[1, ] == c(99, 65)) &&
        all(hist[2, ] + hist[6, ] == hist[1, ]),
      'Historical S3 counts invalid'
    )
    if (!is.null(deriv))
      write_csv(
        data.frame(
          diagnosis = old[, 1],
          legacy_baseline = hist[, 1],
          rederived_baseline = deriv[, 1],
          legacy_year2 = hist[, 2],
          rederived_year2 = deriv[, 2]
        ),
        file.path(out, 'internal_QA/S3_diagnosis_count_comparison.csv')
      )
    ok <- !is.null(deriv) && all(deriv == hist)
    b <- pack(
      old[, 1],
      hist[, 1],
      sprintf('%.2f%%', 100 * hist[, 1] / hist[1, 1]),
      hist[, 2],
      sprintf('%.2f%%', 100 * hist[, 2] / hist[1, 2])
    )
    put(
      'S3',
      h,
      b,
      if (ok)
        'Historical counts independently reproduced.'
      else
        'Historical counts retained; local diagnostic-source rederivation missing or differs. Resolve before release.',
      review = !ok
    )
  })
  run('S4', function() {
    d <- order20(rd(
      file.path(
        sup,
        'comorbidity_published_sample/comorbidity_connectivity_omnibus_results.csv'
      )
    ), 'column_name')
    bh(d$comorbidity_group_p_value,
       d$comorbidity_group_p_value_fdr_across_20,
       'S4')
    ck(
      sum(d$comorbidity_group_p_value_fdr_across_20 <= .05) == 8L,
      'Expected 8 omnibus findings'
    )
    ck(all(label(d$column_name) == d$DV_Summary), 'S4 label mismatch')
    h <- header(4, 19)
    h[1, 1] <- 'Supplementary Table 4. Linear mixed effect model statistics for the six diagnostic groups (current GAD only, current GAD with common comorbidities, current MDD without GAD, current separation anxiety without GAD, current social anxiety without GAD, and healthy controls) and fixed effect covariates across 20 GAD-associated functional connectivity metrics.'
    put(
      'S4',
      h,
      pack(
        d$column_name,
        d$DV_Summary,
        stat(d, 'comorbidity_group'),
        d$comorbidity_group_p_value_fdr_across_20,
        slope(d, 'motion'),
        stat(d, 'sex'),
        stat(d, 'event')
      ),
      'BH across 20 omnibus tests'
    )
  })
  run('S5', function() {
    h <- mat(5, 3, 11)
    b <- mat(5, 39, 11)[4:39, , drop = FALSE]
    b[, 2:11] <- NA_character_
    groups <- c('GAD Remitter',
                'GAD Converter',
                'Continuous GAD',
                'Control',
                'Whole Sample')
    N <- c(52, 55, 12, 1955, 2074)
    cols <- as.vector(t(outer(groups, events, paste, sep = '__')))
    demo <- file.path(rm, 'repeated_measures_demographics.xlsx')
    s <- read_excel(demo, sheet = 'subject_wide')
    v <- read_excel(demo, sheet = 'visit_wide')
    tx <- wide('results/repeated_measures_treatment_summary_stats.csv')
    legacy <- wide('results/repeated_measures_sample_demographic_stats.csv',
                   'Variable')
    txcols <- as.vector(t(outer(
      c(head(groups, -1), 'whole_sample'), events, paste, sep = '_'
    )))
    lc <- as.vector(t(outer(
      c(head(groups, -1), 'Whole_Sample'), events, paste, sep = '_'
    )))
    ck(
      all(val(s, 'n_subjects', groups, 'Variable') == N) &&
        all(val(v, 'n_subjects', cols, 'Variable') == rep(N, each = 2)) &&
        all(val(tx, 'group_n', txcols) == rep(N, each = 2)),
      'S5 must be published cohort N=2074'
    )
    ck(all(val(legacy, 'group_n', lc, 'Variable') == rep(2 * N, each = 2)),
       'Unexpected historical repeated-row count convention')
    # Exact per-participant age/FD/CBCL means from current published cohort are
    # also compared with historical means to establish no arbitrary changes.
    for (nm in c(
      'age',
      'fd',
      'internalizing_cbcl',
      'externalizing_cbcl',
      'anxdep_cbcl',
      'dsm5_anx_cbcl'
    ))
      for(pref in c('mean_', 'sd_'))
        ck(all(abs(
          val(v, paste0(pref, nm), cols, 'Variable') - val(legacy, paste0(pref, nm), lc, 'Variable')
        ) < 1e-7),
        paste('Published demographic differs:', pref, nm))
    odd <- seq(2, 10, by = 2)
    b[1, odd] <- N
    b[2, odd] <- np(val(s, 'n_female', groups, 'Variable'), N)
    b[3, -1] <- msd(val(v, 'mean_age', cols, 'Variable'),
                    val(v, 'sd_age', cols, 'Variable'))
    b[4, 1] <- 'Framewise Displacement mm, Mean \u00b1 SD'
    b[4, -1] <- msd(val(v, 'mean_fd', cols, 'Variable'),
                    val(v, 'sd_fd', cols, 'Variable'))
    for (k in seq_along(c('white', 'black', 'hispanic', 'asian', 'other')))
      b[5 + k, odd] <- np(val(s, paste0(
        'n_', c('white', 'black', 'hispanic', 'asian', 'other')[k]
      ), groups, 'Variable'), N)
    b[11, 1] <- 'Scanner Manufacturer (by assessment)'
    for (k in seq_along(c('ge', 'philips', 'siemens')))
      b[11 + k, -1] <- np(val(v, paste0(
        'n_', c('ge', 'philips', 'siemens')[k], '_scanner'
      ), cols, 'Variable'), rep(N, each = 2))
    for (k in seq_along(c('internalizing', 'externalizing', 'anxdep', 'dsm5_anx'))) {
      nm <- paste0(c('internalizing', 'externalizing', 'anxdep', 'dsm5_anx')[k],
                   '_cbcl')
      b[15 + k, -1] <- msd(val(v, paste0('mean_', nm), cols, 'Variable'),
                           val(v, paste0('sd_', nm), cols, 'Variable'))
    }
    txnames <- c(
      'outpatient_tx',
      'partial_hospitalization_tx',
      'inpatient_tx',
      'psychotherapy_tx',
      'medication_management_tx',
      'any_mental_health_tx',
      'antidepressants_med',
      'anxiolytics_med',
      'antidep_or_anxio_med',
      'receiving_any_tx',
      'no_tx_history',
      'baseline_and_followup_tx',
      'tx_before_baseline',
      'tx_after_baseline',
      'insufficient_data'
    )
    for (k in seq_along(txnames)) {
      a <- val(tx, paste0('n_', txnames[k]), txcols)
      ck(sum(a[c(1, 3, 5, 7)]) == a[9] &&
           sum(a[c(2, 4, 6, 8)]) == a[10],
         paste('Treatment total mismatch:', txnames[k]))
      row <- if (k <= 10)
        20 + k
      else
        21 + k
      if (k <= 10)
        b[row, -1] <- np(a, rep(N, each = 2))
      else {
        ck(all(a[seq(1, 9, 2)] == a[seq(2, 10, 2)]), 'Treatment history not stable')
        b[row, odd] <- np(a[seq(1, 9, 2)], N)
      }
    }
    ck(all(rowSums(sapply(txnames[11:15], function(nm)
      val(tx, paste0('n_', nm), txcols))) == rep(N, each = 2)),
      'Treatment history categories do not sum to cohort counts')
    old <- mat(5, 39, 11)[4:39, , drop = FALSE]
    for (i in seq_len(nrow(b)))
      for(j in 2:11)
        if(!is.na(b[i, j]) &&
           !is.na(old[i, j]) &&
           b[i, j] != old[i, j])
          delta(
            'S5',
            paste0(LETTERS[j], i + 3),
            old[i, j],
            b[i, j],
            'Published-cohort aggregate source; check formatting-only differences separately'
          )
    put(
      'S5',
      h,
      b,
      'N=2074 participants; scanner counts per assessment (unmerge B:K pairs in rows 15-17); exact treatment event order.'
    )
  })
  run('S6', function() {
    a <- rd(file.path(rm, 'anova_all_terms.csv'))
    f <- rd(file.path(rm, 'fixed_effects.csv'))
    ix <- order20(rd(file.path(
      rm, 'interaction_results_20_outcomes.csv'
    )))
    ck(
      nrow(a) == 120L &&
        nrow(f) == 200L &&
        all(a$dataset == 'published_cohort_sensitivity') &&
        all(f$dataset == 'published_cohort_sensitivity') &&
        all(ix$dataset == 'published_cohort_sensitivity'),
      'Not published-cohort longitudinal results'
    )
    bh(ix$p_value, ix$p_fdr_20_outcomes, 'S6')
    ck(
      sum(ix$p_value < .05) == 4L &&
        all(ix$p_fdr_20_outcomes > .05),
      'Longitudinal result mismatch'
    )
    aa <- function(t) {
      z <- order20(a[a$term == t, ])
      finite(z,
             c('f_value', 'numerator_df', 'denominator_df', 'p_value'))
      fields(z,
             c('f_value', 'numerator_df', 'denominator_df', 'p_value'))
    }
    ff <- order20(f[f$term == 'rsfmri_c_ngd_meanmotion', ])
    finite(ff, c('estimate', 't_value', 'std_error', 'p_value'))
    iz <- aa('group:eventname')
    ck(max(abs(iz$p_value - ix$p_value)) < 1e-12, 'S6 interaction source mismatch')
    m <- read_excel(file.path(rm, 'repeated_measures_demographics.xlsx'),
                    sheet = 'subject_wide')
    ck(
      val(m, 'n_subjects', 'Whole Sample', 'Variable') == 2074,
      'Wrong longitudinal sample'
    )
    diag <- order20(rd(file.path(rm, 'model_diagnostics.csv')))
    ck(
      all(diag$dataset == 'published_cohort_sensitivity') &&
        all(diag$n_subjects == 2074 &
              diag$n_observations == 4148),
      'Wrong longitudinal model sample'
    )
    put(
      'S6',
      header(6, 23),
      pack(
        ix$DV,
        label(ix$DV),
        iz,
        ix$p_fdr_20_outcomes,
        aa('group'),
        aa('eventname'),
        fields(ff, c(
          'estimate', 't_value', 'std_error', 'p_value'
        )),
        aa('sex')
      ),
      'Published cohort N=2074; BH across 20 interactions'
    )
  })
  sym <- c(
    cbcl_scr_syn_anxdep_t = 'Anxious-Depressed T Score',
    cbcl_scr_dsm5_anxdisord_t = 'DSM-5 Anxiety Problems T Score',
    cbcl_scr_syn_internal_t = 'Internalizing T Score',
    cbcl_scr_syn_external_t = 'Externalizing T Score',
    bpm_y_scr_internal_t = 'Internalizing T Score',
    bpm_y_scr_external_t = 'Externalizing T Score'
  )
  dim_model <- function(n, file, family, group = NULL, N) {
    d <- rd(file.path(dimdir, file))
    vars <- if (family == 'CBCL')
      names(sym)[1:4]
    else
      names(sym)[5:6]
    ck(
      nrow(d) == 20L * length(vars) &&
        setequal(d$column_name, ids) &&
        setequal(d$symptom_variable, vars) &&
        !anyDuplicated(d[c('column_name', 'symptom_variable')]) &&
        all(d$analysis_dataset == 'primary_current_complete_case') &&
        all(d$symptom_family == family),
      'Dimensional family mismatch'
    )
    d <- d[order(match(d$column_name, ordered),
                 match(d$symptom_variable, vars)), ]
    ck(all(label(d$column_name) == d$DV_Summary), 'Dimensional label mismatch')
    if (!is.null(group)) {
      ck(
        all(d$analysis_group == group) &&
          all(d$model_n_subjects == N) &&
          all(d$model_n_observations == N),
        'Subgroup sample mismatch'
      )
      bh(
        d$symptom_slope_p_value,
        d$symptom_slope_p_value_fdr_across_family,
        paste0('S', n)
      )
      h <- header(n, if (family == 'CBCL')
        20
        else
          16)
      if (family == 'CBCL')
        h[1, 1] <- paste0(
          'Supplementary Table ',
          n,
          '. Linear mixed effect model statistics for within ',
          if (group == 'GAD')
            'generalized anxiety disorder (GAD)'
          else
            'healthy control (HC)',
          ' group associations between child behavior checklist (CBCL) DSM-oriented anxiety, anxious-depressed, internalizing, and externalizing T-scores and 20 GAD-associated functional connectivity metrics and fixed effect covariates.'
        )
      sl <- slope(d,
                  'symptom_slope',
                  'symptom_slope_p_value_fdr_across_family')
      mo <- slope(d, 'motion')
      se <- stat(d, 'sex')
      body <- if (family == 'CBCL')
        pack(d$column_name,
             d$DV_Summary,
             unname(sym[d$symptom_variable]),
             sl,
             mo,
             se,
             stat(d, 'event'))
      else
        pack(d$column_name, d$DV_Summary, unname(sym[d$symptom_variable]), sl, se, mo)
    } else {
      ck(
        all(d$interaction_model_n_subjects == N) &&
          all(d$interaction_model_n_observations == N),
        'Merged dimensional sample mismatch'
      )
      bh(
        d$interaction_p_value,
        d$interaction_p_value_fdr_across_family,
        paste0('S', n, ' interaction')
      )
      bh(
        d$control_slope_from_interaction_p_value,
        d$control_slope_from_interaction_p_value_fdr_across_family,
        paste0('S', n, ' HC slope')
      )
      bh(
        d$gad_slope_from_interaction_p_value,
        d$gad_slope_from_interaction_p_value_fdr_across_family,
        paste0('S', n, ' GAD slope')
      )
      h <- header(n, if (family == 'CBCL')
        29
        else
          25)
      if (family == 'CBCL')
        h[1, 1] <- 'Supplementary Table 8. Linear mixed effect model statistics in whole sample for associations between child behavior checklist (CBCL) DSM-oriented anxiety, anxious-depressed, internalizing, and externalizing T-scores and 20 GAD-associated functional connectivity metrics, their interactions with diagnostic group, and fixed effect covariates.'
      h[2, 9] <- paste(family, 'Score (HC reference group)')
      h <- cbind(h, c(NA, 'GAD slope (interaction model)', 'b'))
      body <- pack(
        d$column_name,
        d$DV_Summary,
        unname(sym[d$symptom_variable]),
        stat(d, 'interaction'),
        d$interaction_p_value_fdr_across_family,
        slope(
          d,
          'control_slope_from_interaction',
          'control_slope_from_interaction_p_value_fdr_across_family'
        ),
        stat(d, 'diagnosis_group'),
        slope(d, 'interaction_motion'),
        stat(d, 'interaction_sex')
      )
      if (family == 'CBCL')
        body <- pack(body, stat(d, 'interaction_event'))
      body <- pack(body, d$gad_slope_from_interaction_estimate)
    }
    put(
      paste0('S', n),
      h,
      body,
      paste(
        'BH across',
        nrow(d),
        'tests for each effect family; original model blocks retained.'
      )
    )
  }
  run('S7', function()
    dim_model(7, 'cbcl_gad_group_analysis_results.csv', 'CBCL', 'GAD', 157))
  run('S8', function()
    dim_model(8, 'cbcl_merged_intx_analysis_results.csv', 'CBCL', N = 3146))
  run('S9', function()
    dim_model(
      9,
      'cbcl_hc_group_analysis_results.csv',
      'CBCL',
      'control',
      2989
    ))
  run('S10', function()
    dim_model(10, 'bpm_gad_group_results.csv', 'BPM', 'GAD', 47))
  run('S11', function()
    demographic(
      11,
      'results/clinical_comorbid_HC_connectivity_grouped_demographic_stats.csv',
      c(
        'GAD_Only',
        'GAD_with_comorbidities',
        'MDD_Only',
        'Separation_Anxiety_Only',
        'Social_Anxiety_Only',
        'HC',
        'whole_sample'
      ),
      c(123, 38, 19, 33, 111, 3364, 3688),
      file.path(
        localdata,
        'comorbidity_connectivity_analysis_data_published_sample_149vars.csv'
      ),
      'comorbidity_group'
    ))
  run('S12', function() {
    h <- mat(12, 2, 6)
    old <- mat(12, 20, 6)[3:20, , drop = FALSE]
    x <- keyed(rd(
      file.path(
        localdata,
        'integrated_parent_youth_GAD_HC_analysis_data_published_sample_149vars.csv'
      )
    )) %>% filter(group == 'GAD') %>% select(subjectkey, eventname, GAD_Source)
    ck(
      nrow(x) == 210L &&
        !anyDuplicated(x$subjectkey) &&
        identical(as.integer(table(
          factor(x$GAD_Source, levels = c('Parent', 'Youth', 'Concordant'))
        )), c(157L, 46L, 7L)),
      'Reporter cohort mismatch'
    )
    rr <- rd(
      file.path(
        localdata,
        'integrated_parent_youth_published_sample_reporter_counts.csv'
      )
    )
    obs <- count(x, eventname, GAD_Source)
    ck(
      nrow(rr) == 6L &&
        nrow(obs) == 6L &&
        all(
          inner_join(
            rr,
            obs,
            by = c('eventname', 'GAD_Source'),
            suffix = c('_saved', '_current')
          )$n_saved == inner_join(
            rr,
            obs,
            by = c('eventname', 'GAD_Source'),
            suffix = c('_saved', '_current')
          )$n_current
        ) &&
        nrow(inner_join(
          rr, obs, by = c('eventname', 'GAD_Source')
        )) == 6L,
      'Reporter count mismatch'
    )
    # The original concordance script used release 5.1 for parent/youth. Use
    # exact selected assessment keys; classify comorbidity as parent OR youth.
    codes <- c('ksads_10_869',
               'ksads_8_863',
               'ksads_7_861',
               'ksads_1_840')
    z <- dx_join(x, 'data_raw/mh_p_ksads_ss.csv', paste0(codes, '_p'))
    z <- dx_join(z, 'data_raw/mh_y_ksads_ss.csv', paste0(codes, '_t'))
    p <- positive(z$ksads_10_869_p)
    t <- positive(z$ksads_10_869_t)
    rep <- ifelse(p &
                    t, 'Concordant', ifelse(p, 'Parent', ifelse(t, 'Youth', 'None')))
    ck(
      all(rep == z$GAD_Source),
      'Raw diagnosis reporter does not match selected historical reporter; review release/assessment source before changing S12'
    )
    f <- flags(z, TRUE)
    reporters <- c('Parent', 'Youth', 'Concordant')
    counts <- function(e)
      unlist(lapply(seq_len(ncol(f)), function(k)
        as.integer(table(
          factor(z$GAD_Source[z$eventname == e & f[, k]], levels = reporters)
        ))))
    nb <- counts(bl)
    ny <- counts(y2)
    den <- function(n)
      rep(colSums(matrix(n, nrow = 3)), each = 3)
    pct <- function(n)
      ifelse(den(n) == 0, '', sprintf('%.2f%%', 100 * n / den(n)))
    # The original concordance analysis also used parent OR youth comorbidity
    # flags stratified by GAD reporter. Verify the label order and partition.
    expected_dx <- rep(
      c(
        'Current GAD',
        'Only Current GAD',
        'Current GAD with Social Anxiety Comorbidity',
        'Current GAD with Separation Anxiety Comorbidity',
        'Current GAD with MDD Comorbidity',
        'Any Current Comorbidity with GAD'
      ),
      each = 3
    )
    ck(
      identical(as.character(old[, 1]), expected_dx) &&
        identical(as.character(old[, 2]), rep(
          c('Just Parent', 'Just Youth', 'Concordant'), 6
        )),
      'S12 template row order differs'
    )
    for (e in events) {
      n <- if (e == bl)
        nb
      else
        ny
      a <- matrix(n, nrow = 3)
      expected <- as.integer(table(factor(x$GAD_Source[x$eventname == e], levels =
                                            reporters)))
      ck(
        identical(as.integer(a[, 1]), expected) && all(a[, 2] + a[, 6] == a[, 1]) &&
          all(a[, 3:5] <= a[, 6]) &&
          all(rowSums(a[, 3:5, drop = FALSE]) >= a[, 6]),
        'S12 reporter totals or comorbidity partition inconsistent'
      )
    }
    ck(sum(nb[1:3]) + sum(ny[1:3]) == 210L, 'S12 GAD total mismatch')
    b <- pack(old[, 1], old[, 2], nb, pct(nb), ny, pct(ny))
    write_csv(
      data.frame(
        diagnosis = old[, 1],
        reporter = old[, 2],
        legacy_baseline = as.numeric(old[, 3]),
        new_baseline = nb,
        legacy_year2 = as.numeric(old[, 5]),
        new_year2 = ny
      ),
      file.path(out, 'internal_QA/S12_reporter_count_comparison.csv')
    )
    put(
      'S12',
      h,
      b,
      'Recomputed 18 rows from finalized integrated sample; reporter assignments, disjoint GAD-only/any-comorbidity partitions and diagnosis-specific denominators verified; historical differences retained in QA.'
    )
  })
  # S13-S15 need the small export-only companion script, not changes to the
  # original saved primary-effect statistics. Fail closed if not present.
  covars <- function(id, d) {
    z <- rd(
      file.path(
        r,
        'manuscript_tables_inputs/S13_S15_covariate_statistics_verified.csv'
      )
    )
    ck(nrow(z) == 60L &&
         !anyDuplicated(z[c('table_id', 'DV')]),
       'Incomplete nuisance export')
    z <- order20(z[z$table_id == id, ])
    ck(
      all(z$n_obs == d$n_obs) &&
        all(z$max_absolute_F_difference <= .001) &&
        all(z$max_absolute_p_difference <= 1e-5),
      'Nuisance export parity mismatch'
    )
    
    ref_p <- if (id == 'S13')
      d$group_p
    else
      d$treatment_p
    ref_F <- if (id == 'S13')
      d$group_F
    else
      d$treatment_F
    
    ck(
      all(abs(z$saved_primary_p - ref_p) < 1e-12) &
        all(abs(z$saved_primary_F - ref_F) < 1e-10),
      'Nuisance export based on different primary results'
    )
    
    if (id != 'S13')
      ck(
        all(abs(
          z$saved_interaction_p - d$treatment_x_time_p
        ) < 1e-12) &
          all(abs(
            z$saved_interaction_F - d$treatment_x_time_F
          ) < 1e-10) &
          all(abs(z$saved_time_p - d$time_p) < 1e-12) &
          all(abs(z$saved_time_F - d$time_F) < 1e-10),
        'Nuisance export based on different treatment model results'
      )
    
    finite(
      z,
      c(
        'motion_b',
        'motion_t',
        'motion_se',
        'motion_p',
        'sex_F',
        'sex_df',
        'sex_residual_df',
        'sex_p',
        'event_F',
        'event_df',
        'event_residual_df',
        'event_p'
      )
    )
    z
  }
  run('S13', function() {
    d <- order20(rd(
      file.path(
        sup,
        'integrated_parent_youth_published_sample/integrated_parent_youth_connectivity_omnibus_results.csv'
      )
    ))
    ck(all(d$n_obs == 2969), 'Wrong S13 cohort')
    bh(d$group_p, d$group_p_fdr_across_20, 'S13')
    ck(sum(d$group_p_fdr_across_20 <= .05) == 5L,
       'S13 significant set mismatch')
    z <- covars('S13', d)
    h <- header(13, 19)
    h[1, 1] <- 'Supplementary Table 13. Linear mixed effect model statistics for youth with parent-, youth-, or concordant-reported generalized anxiety disorder (GAD) versus healthy control (HC) group comparison and fixed effect covariates across the 20 GAD-associated functional connectivity metrics.'
    put(
      'S13',
      h,
      pack(
        d$DV,
        label(d$DV),
        fullstat(d, 'group'),
        d$group_p_fdr_across_20,
        fields(
          z,
          c(
            'motion_b',
            'motion_t',
            'motion_se',
            'motion_p',
            'sex_F',
            'sex_df',
            'sex_residual_df',
            'sex_p',
            'event_F',
            'event_df',
            'event_residual_df',
            'event_p'
          )
        )
      ),
      'Original covariate blocks; BH across 20 outcomes'
    )
  })
  tx_table <- function(n, file) {
    d <- order20(rd(file.path(
      sup, 'treatment_published_rm_cohort', file
    )))
    ck(
      all(d$n_obs == 238L) &&
        all(d$treatment_main_effect_reference_timepoint == y2),
      'Wrong treatment sample/reference'
    )
    bh(d$treatment_p,
       d$treatment_p_fdr_across_20,
       'treatment main effect')
    bh(
      d$treatment_x_time_p,
      d$treatment_x_time_p_fdr_across_20,
      'treatment interaction'
    )
    ck(
      all(d$treatment_x_time_p_fdr_across_20 > .05) &&
        all(d$treatment_p_fdr_across_20 > .05),
      'Treatment FDR mismatch'
    )
    z <- covars(paste0('S', n), d)
    put(
      paste0('S', n),
      header(n, 24),
      pack(
        d$DV,
        label(d$DV),
        fullstat(d, 'treatment_x_time'),
        d$treatment_x_time_p_fdr_across_20,
        fullstat(d, 'treatment'),
        d$treatment_p_fdr_across_20,
        fields(
          z,
          c(
            'motion_b',
            'motion_t',
            'motion_se',
            'motion_p',
            'sex_F',
            'sex_df',
            'sex_residual_df',
            'sex_p'
          )
        ),
        fullstat(d, 'time')
      ),
      'Published GAD longitudinal sample N=119 / 238 rows; Y2 treatment reference; original covariate blocks'
    )
  }
  run('S14', function()
    tx_table(14, 'treatment_binary_connectivity_results.csv'))
  run('S15', function()
    tx_table(15, 'treatment_four_level_connectivity_results.csv'))
  run('S16', function()
    dim_model(16, 'bpm_merged_group_results.csv', 'BPM', N = 975))
  run('S17', function()
    dim_model(17, 'bpm_control_group_results.csv', 'BPM', 'control', 928))
  # Optional pairwise tables remain INTERNAL, pending narrative/caption review.
  # No QC-restricted tables generated. No refitting or extra analysis here.
  run('internal_pairwise', function() {
    p <- rd(
      file.path(
        sup,
        'comorbidity_published_sample/comorbidity_connectivity_pairwise_posthocs.csv'
      )
    )
    ck(
      nrow(p) == 300L &&
        all(table(p$column_name) == 15L) &&
        setequal(p$column_name, ids),
      'Comorbidity contrast family mismatch'
    )
    for (v in ids) {
      z <- p[p$column_name == v, ]
      bh(z$p_value,
         z$p_value_fdr_within_outcome,
         paste(v, 'pairwise'))
    }
    write_csv(p,
              file.path(out, 'internal_QA/comorbidity_pairwise_all20.csv'))
    p <- rd(file.path(rm, 'posthocs_nominal_outcomes.csv'))
    ck(
      nrow(p) == 40L &&
        all(p$dataset == 'published_cohort_sensitivity') &&
        all(table(p$DV) == 10L),
      'Longitudinal contrast family mismatch'
    )
    for (v in unique(p$DV)) {
      z <- p[p$DV == v, ]
      bh(z$p.value, z$p_fdr_within_outcome, paste(v, 'posthoc'))
      for (t in unique(z$contrast_family)) {
        zz <- z[z$contrast_family == t, ]
        bh(zz$p.value, zz$p_fdr_within_family, paste(v, t))
      }
    }
    write_csv(p,
              file.path(
                out,
                'internal_QA/longitudinal_posthocs_published_cohort.csv'
              ))
    record(
      'internal_pairwise',
      'INTERNAL_ONLY',
      'Exact contrast values; decide whether needed after captions/text review'
    )
  })
  notes <- data.frame(
    table = c(
      'S1A',
      'S1B',
      'S2/S5/S11',
      'S5',
      'S7/S8/S9',
      'S10/S16/S17',
      'S8/S16',
      'S12',
      'S13',
      'S14/S15'
    ),
    note = c(
      'Corrected original 94 outcomes; BH across 94.',
      'Expanded 149 outcomes; BH across 149.',
      'Age in completed years (floor interview age in months / 12); FD in mm.',
      'N=2074; exact scanner counts at each assessment; unmerge rows 15-17 in Excel.',
      'BH within each effect family across 80 FC-by-CBCL combinations.',
      'BH within each effect family across 40 FC-by-BPM combinations.',
      'Existing symptom coefficient block is HC slope from interaction model, not pooled slope. Added GAD slope from same model, descriptive beta only.',
      'GAD reporter stratification; comorbidity positive by either reporter. Percent denominators are the diagnosis-specific total at that assessment; zero denominators left blank. GAD only means no positive diagnosis among the three common comorbidities.',
      '20 primary-associated outcomes; parent-or-youth diagnosis sensitivity.',
      'BH across 20 outcomes for each treatment effect family; treatment main effect evaluated at Y2 reference.'
    )
  )
  notes <- bind_rows(
    notes,
    data.frame(table = 'S1 (alternative)', note = 'Original 94 membership refers to corrected intended anatomical metrics. Historical label refers to the numerical values actually analyzed under that label. FDR p-values are computed separately across 94 and 149; blanks in original-94 FDR column denote metrics outside that family. The historical mapping audit documents any historical values outside the 149-metric set.')
  )
  write_csv(notes, file.path(out, 'table_notes_for_review.csv'))
  write_csv(bind_rows(status),
            file.path(out, 'table_generation_QA.csv'))
  if (length(changes))
    write_csv(bind_rows(changes),
              file.path(out, 'internal_QA/demographic_cell_changes.csv'))
  message(
    'CSV run directory: ',
    out,
    '\nRead table_generation_QA.csv; do not circulate BLOCKED/REVIEW_REQUIRED tables. No original inputs overwritten.'
  )
  print(bind_rows(status))
})()
