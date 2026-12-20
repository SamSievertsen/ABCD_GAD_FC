# ABCD GAD replacement manuscript: Supplementary Figures S2-S4, author review.
# Run from repository root. No mixed model refits, no edits to analysis outputs.
# A = adjusted coefficient + pointwise CI plots; B = historical scatterplots;
# C = compact signed coefficient matrices. B uses local restricted data only.
# Figures (including raw-data scatterplots) and aggregate results are local only.
# Optional: Sys.setenv(ABCD_GAD_SCATTER='false') for aggregate-only figures.
# Optional: Sys.setenv(ABCD_GAD_SCATTER_OVERVIEW='true') for tall 80-panel PDF/PNG.
(function() {
  suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(readr)
    library(ggplot2)
    library(patchwork)
  })
  root <- 'results/results_149_vars'
  src <- file.path(root, 'dimensional')
  out <- file.path(root,
                   'supplementary_dimensional_figures',
                   format(Sys.time(), '%Y%m%d_%H%M%S'))
  ck <- function(x, msg)
    if (!isTRUE(x))
      stop(msg, call. = FALSE)
  need <- function(d, nm)
    ck(all(nm %in% names(d)), paste('Missing columns:', paste(setdiff(nm, names(
      d
    )), collapse = ', ')))
  rd <- function(p) {
    ck(file.exists(p), paste('Missing input:', p))
    read_csv(p, show_col_types = FALSE, name_repair = 'check_unique')
  }
  flag <- function(k, default) {
    x <- tolower(Sys.getenv(k, default))
    ck(x %in% c('true', 'false'), paste('Invalid setting:', k))
    x == 'true'
  }
  scatter <- flag('ABCD_GAD_SCATTER', 'true')
  overview <- flag('ABCD_GAD_SCATTER_OVERVIEW', 'false')
  ck(capabilities('cairo'), 'Cairo PDF support is required')
  ids <- rd(file.path(root, 'repeated_measures_dv_manifest_149vars.csv')) %>% arrange(analysis_order) %>% pull(column_name)
  ck(length(ids) == 20L &&
       !anyDuplicated(ids),
     'Expected 20 unique finalized outcomes')
  region <- c('thplh',
              'thprh',
              'cdelh',
              'cderh',
              'ptlh',
              'ptrh',
              'pllh',
              'plrh')
  sc <- unlist(lapply(c('au', 'smh', 'vta'), function(n)
    paste0('rsfmri_cor_ngd_', n, '_scs_', region)))
  ord <- c('rsfmri_c_ngd_vta_ngd_vta', 'rsfmri_c_ngd_ad_ngd_sa', sc[sc %in%
                                                                      ids])
  ck(length(ord) == 20L &&
       setequal(ord, ids),
     'Anatomical order mismatch')
  symptom_labels <- c(
    cbcl_scr_syn_anxdep_t = 'CBCL Anxious Depressed T Score',
    cbcl_scr_syn_external_t = 'CBCL Externalizing T Score',
    cbcl_scr_syn_internal_t = 'CBCL Internalizing T Score',
    cbcl_scr_dsm5_anxdisord_t = 'CBCL DSM-5 Anxiety T Score'
  )
  vars <- names(symptom_labels)
  symptoms <- unname(symptom_labels)
  groups <- c('HC', 'GAD')
  cols <- c(HC = '#218380', GAD = '#D81159')
  # Explicit anatomical labels, checked against all three saved exports.
  net <- c(au = 'AN', smh = 'SMHN', vta = 'VAN')
  reg <- c(
    thp = 'Thalamus',
    cde = 'Caudate',
    pt = 'Putamen',
    pl = 'Pallidum'
  )
  label <- function(v) {
    if (v == ord[1])
      return('Within-VAN')
    if (v == ord[2])
      return('AN - SN')
    m <- regmatches(v,
                    regexec(
                      '^rsfmri_cor_ngd_(au|smh|vta)_scs_(thp|cde|pt|pl)(lh|rh)$',
                      v
                    ))[[1]]
    ck(length(m) == 4L, paste('Unexpected outcome:', v))
    paste(net[m[2]], '-', if (m[4] == 'lh')
      'Left'
      else
        'Right', reg[m[3]])
  }
  lab <- vapply(ord, label, character(1), USE.NAMES = FALSE)
  names(lab) <- ord
  gad <- rd(file.path(src, 'cbcl_gad_group_analysis_results.csv'))
  hc <- rd(file.path(src, 'cbcl_hc_group_analysis_results.csv'))
  mix <- rd(file.path(src, 'cbcl_merged_intx_analysis_results.csv'))
  validate <- function(d, n, prefix, g = NULL) {
    need(
      d,
      c(
        'column_name',
        'DV_Summary',
        'symptom_variable',
        'symptom_family',
        'analysis_dataset',
        paste0(prefix, c(
          '_n_subjects', '_n_observations', '_error'
        ))
      )
    )
    ck(
      nrow(d) == 80L &&
        !anyDuplicated(d[c('column_name', 'symptom_variable')]) &&
        setequal(d$column_name, ids) &&
        setequal(d$symptom_variable, vars),
      'Expected all 80 distinct CBCL combinations'
    )
    ck(
      all(
        d$analysis_dataset == 'primary_current_complete_case' &
          d$symptom_family == 'CBCL'
      ) &&
        all(d$DV_Summary == unname(lab[d$column_name])),
      'Wrong dimensional analysis version or label'
    )
    ck(all(d[[paste0(prefix, '_n_subjects')]] == n &
             d[[paste0(prefix, '_n_observations')]] == n), 'Model sample mismatch')
    er <- d[[paste0(prefix, '_error')]]
    ck(all(is.na(er) | er == ''), 'Recorded model fitting error')
    if (!is.null(g))
      ck(all(d$analysis_group == g), 'Subgroup mismatch')
    d
  }
  gad <- validate(gad, 157L, 'model', 'GAD')
  hc <- validate(hc, 2989L, 'model', 'control')
  mix <- validate(mix, 3146L, 'interaction_model')
  bh <- function(p, q)
    ck(
      length(p) == 80L &&
        all(is.finite(p) &
              p >= 0 &
              p <= 1 &
              is.finite(q) &
              q >= 0 &
              q <= 1) &&
        max(abs(p.adjust(p, 'BH') - q)) < 1e-8,
      'CBCL BH family mismatch'
    )
  bh(mix$interaction_p_value,
     mix$interaction_p_value_fdr_across_family)
  extract <- function(d, prefix, figure, group, model, n) {
    fields <- paste0(
      prefix,
      c(
        '_estimate',
        '_std_error',
        '_df',
        '_lower_ci',
        '_upper_ci',
        '_p_value',
        '_p_value_fdr_across_family'
      )
    )
    need(d, fields)
    z <- data.frame(
      figure = figure,
      group = group,
      model = model,
      n_model = n,
      DV = d$column_name,
      connectivity = unname(lab[d$column_name]),
      symptom_variable = d$symptom_variable,
      symptom = unname(symptom_labels[d$symptom_variable]),
      estimate = d[[fields[1]]],
      SE = d[[fields[2]]],
      df = d[[fields[3]]],
      lower = d[[fields[4]]],
      upper = d[[fields[5]]],
      p = d[[fields[6]]],
      q = d[[fields[7]]],
      stringsAsFactors = FALSE
    )
    ck(
      all(vapply(z[c('estimate', 'SE', 'df', 'lower', 'upper', 'p', 'q')], function(x)
        all(is.finite(x)), logical(1))) &&
        all(z$SE > 0 &
              z$df > 0 &
              z$lower <= z$estimate &
              z$estimate <= z$upper),
      'Missing or invalid coefficient/CI'
    )
    bh(z$p, z$q)
    crit <- qt(.975, z$df)
    ck(max(abs(z$lower - (
      z$estimate - crit * z$SE
    )), abs(z$upper - (
      z$estimate + crit * z$SE
    ))) < 1e-9,
    'Saved 95% CI disagrees with coefficient, SE and df')
    z
  }
  s2 <- extract(gad,
                'symptom_slope',
                'S2',
                'GAD',
                'Separately fitted GAD models',
                157L)
  s4 <- extract(hc,
                'symptom_slope',
                'S4',
                'HC',
                'Separately fitted HC models',
                2989L)
  s3h <- extract(
    mix,
    'control_slope_from_interaction',
    'S3',
    'HC',
    'Combined interaction models',
    3146L
  )
  s3g <- extract(
    mix,
    'gad_slope_from_interaction',
    'S3',
    'GAD',
    'Combined interaction models',
    3146L
  )
  diff <- extract(
    mix,
    'gad_minus_control_slope',
    'S3',
    'GAD minus HC',
    'Combined interaction models: slope contrast',
    3146L
  )
  ck(identical(s3g[c('DV', 'symptom_variable')], s3h[c('DV', 'symptom_variable')]) &&
       max(abs(
         diff$estimate - (s3g$estimate - s3h$estimate)
       )) < 1e-10,
     'Interaction slope contrast mismatch')
  all_effects <- bind_rows(s2, s3h, s3g, diff, s4)
  ck(
    nrow(all_effects) == 400L &&
      all(all_effects$q > .05) &&
      all(mix$interaction_p_value_fdr_across_family > .05),
    'Unexpected CBCL FDR significance; inspect before plotting'
  )
  # Units per 10 T-score points (one normative SD), not standardized coefficients.
  scale_factor <- 10
  # Shared zero-centered axis and signed color limits across all model-based candidates.
  max_ci <- max(abs(c(all_effects$lower, all_effects$upper))) * scale_factor
  max_b <- max(abs(all_effects$estimate)) * scale_factor
  xlim <- max_ci * 1.08
  heatlim <- max_b
  ck(!dir.exists(out), 'Output run directory already exists')
  dir.create(out, recursive = TRUE)
  for (d in c(
    'A_adjusted_coefficients',
    'B_historical_scatter',
    'C_coefficient_matrices',
    'internal_QA'
  ))
    dir.create(file.path(out, d))
  theme_base <- theme_classic(base_size = 11, base_family = 'sans') + theme(
    plot.title = element_text(
      face = 'bold',
      size = 12,
      hjust = .5,
      margin = margin(b = 3)
    ),
    plot.tag = element_text(face = 'bold', size = 14),
    legend.position = 'bottom',
    legend.justification = 'center',
    axis.title = element_text(size = 11),
    axis.text = element_text(size = 10, colour = 'grey15'),
    plot.margin = margin(5, 7, 5, 7)
  )
  save_dual <- function(p, folder, stub, w, h) {
    path <- file.path(out, folder, stub)
    ggsave(
      paste0(path, '.pdf'),
      p,
      device = grDevices::cairo_pdf,
      width = w,
      height = h,
      units = 'in',
      bg = 'white',
      limitsize = FALSE
    )
    ggsave(
      paste0(path, '.png'),
      p,
      width = w,
      height = h,
      units = 'in',
      dpi = 300,
      bg = 'white',
      limitsize = FALSE
    )
  }
  slope_axis <- 'Connectivity change per 10 CBCL T-score points'
  forest_panel <- function(z, s) {
    z <- z[z$symptom == s, ]
    two <- length(unique(z$group)) == 2L
    z$y <- match(z$DV, rev(ord)) + if (two)
      ifelse(z$group == 'HC', .15, -.15)
    else
      0
    z$group <- factor(z$group, levels = groups)
    ggplot(z, aes(y = y, colour = group)) + geom_vline(
      xintercept = 0,
      linetype = 'dashed',
      colour = 'grey55',
      linewidth = .45
    ) +
      geom_segment(aes(
        x = lower * scale_factor,
        xend = upper * scale_factor,
        yend = y
      ),
      linewidth = .65) +
      geom_point(aes(x = estimate * scale_factor), size = 1.9) +
      scale_y_continuous(
        breaks = seq_along(ord),
        labels = rev(unname(lab)),
        limits = c(.5, 20.5),
        expand = c(0, 0)
      ) +
      scale_x_continuous(
        limits = c(-xlim, xlim),
        labels = scales::label_number(accuracy = .01),
        breaks = seq(-.03, .03, .01)
      ) +
      scale_colour_manual(
        values = cols,
        breaks = groups,
        name = NULL,
        drop = TRUE,
        guide = if (two)
          'legend'
        else
          'none'
      ) +
      labs(title = s, x = slope_axis, y = 'Connectivity metric') + theme_base + theme(axis.text.y =
                                                                                        element_text(size = 9))
  }
  message('Generating adjusted coefficient candidates (A)')
  figs <- list(S2 = s2,
               S3 = bind_rows(s3h, s3g),
               S4 = s4)
  for (id in names(figs)) {
    p <- wrap_plots(lapply(symptoms, function(s)
      forest_panel(figs[[id]], s)),
      ncol = 2,
      guides = 'collect') + plot_annotation(tag_levels = 'A') &
      theme(legend.position = 'bottom',
            plot.tag = element_text(face = 'bold', size = 14))
    save_dual(
      p,
      'A_adjusted_coefficients',
      paste0('Figure', id, '_A_adjusted_coefficients'),
      12,
      12
    )
  }
  # C: signed magnitude (not significance), shared diverging scale across all panels.
  # Separate S3 HC/GAD slopes and the directly estimated GAD-minus-HC contrast.
  heat_panel <- function(z, heading = NULL) {
    z$symptom <- factor(z$symptom, levels = symptoms)
    z$connectivity <- factor(z$connectivity, levels = rev(unname(lab)))
    ggplot(z, aes(symptom, connectivity, fill = estimate * scale_factor)) +
      geom_tile(colour = 'white', linewidth = .55) +
      scale_fill_gradient2(
        low = '#2166AC',
        mid = '#F7F7F7',
        high = '#B35806',
        midpoint = 0,
        limits = c(-heatlim, heatlim),
        name = slope_axis,
        labels = scales::label_number(accuracy = .001),
        guide = guide_colourbar(
          title.position = 'top',
          barwidth = grid::unit(7, 'cm'),
          barheight = grid::unit(.32, 'cm')
        )
      ) +
      scale_x_discrete(
        position = 'top',
        labels = c(
          'CBCL Anxious\nDepressed\nT Score',
          'CBCL\nExternalizing\nT Score',
          'CBCL\nInternalizing\nT Score',
          'CBCL DSM-5\nAnxiety\nT Score'
        ),
        expand = c(0, 0)
      ) + scale_y_discrete(expand = c(0, 0)) +
      labs(title = heading, x = NULL, y = NULL) + theme_base + theme(
        axis.line = element_blank(),
        axis.ticks = element_blank(),
        axis.text.x = element_text(size = 10, face = 'bold'),
        axis.text.y = element_text(size = 10),
        legend.title = element_text(size = 10),
        legend.text = element_text(size = 9)
      )
  }
  message('Generating signed coefficient matrix candidates (C)')
  save_dual(
    heat_panel(s2),
    'C_coefficient_matrices',
    'FigureS2_C_coefficient_matrix',
    8.5,
    8.5
  )
  p3 <- (heat_panel(s3h, 'HC') |
           heat_panel(s3g, 'GAD') |
           heat_panel(diff, 'GAD minus HC')) + plot_layout(guides = 'collect') + plot_annotation(tag_levels =
                                                                                                   'A') &
    theme(legend.position = 'bottom',
          plot.tag = element_text(face = 'bold', size = 14))
  save_dual(p3,
            'C_coefficient_matrices',
            'FigureS3_C_coefficient_matrices',
            21,
            8.5)
  save_dual(
    heat_panel(s4),
    'C_coefficient_matrices',
    'FigureS4_C_coefficient_matrix',
    8.5,
    8.5
  )
  # B: direct visual extension of the published raw scatterplot/OLS approach.
  # The annotations explicitly distinguish adjusted LMM beta from the raw OLS line.
  # Four readable pages of 5 outcome rows x 4 symptom columns; all 80 included.
  scatter_qa <- NULL
  if (scatter) {
    message('Generating historical-style scatter candidates (B) using local data')
    d <- rd('data_processed/main_analysis/dimensional_analysis_data.csv')
    req <- c(
      'subjectkey',
      'family_id',
      'eventname',
      'analysis_group',
      'group',
      'interview_age',
      'age_in_years',
      'sex',
      'site_name',
      'rsfmri_c_ngd_meanmotion',
      ord,
      vars
    )
    need(d, req)
    # Replicate the finalized analysis script's simultaneous complete-case filter.
    d <- d %>% mutate(across(all_of(
      c(
        'subjectkey',
        'family_id',
        'eventname',
        'analysis_group',
        'group',
        'sex',
        'site_name'
      )
    ),  ~ trimws(as.character(.x))),
    across(all_of(
      c(
        'interview_age',
        'age_in_years',
        'rsfmri_c_ngd_meanmotion',
        ord,
        vars
      )
    ),  ~ suppressWarnings(as.numeric(.x))))
    ck(
      all(d$analysis_group %in% c('control', 'GAD')),
      'Unexpected diagnostic group in local dimensional dataset'
    )
    d <- d %>% filter(if_all(all_of(req),  ~ !is.na(.x) &
                               trimws(as.character(.x)) != ''))
    ck(
      nrow(d) == 3146L &&
        !anyDuplicated(d$subjectkey) &&
        all(vapply(d[c(ord, vars, 'rsfmri_c_ngd_meanmotion')], function(x)
          all(is.finite(x)), logical(1))),
      'Local CBCL cohort mismatch'
    )
    ev <- c('baseline_year_1_arm_1', '2_year_follow_up_y_arm_1')
    counts <- table(factor(d$analysis_group, levels = c('control', 'GAD')),
                    factor(d$eventname, levels = ev))
    ck(identical(as.integer(counts), c(2003L, 98L, 986L, 59L)),
       'Local CBCL group/event counts mismatch')
    # Do not silently clip observations outside the historical -0.6 to +0.6 range.
    rr <- range(unlist(d[ord], use.names = FALSE))
    yl <- range(c(-.6, .6, rr))
    scatter_qa <- data.frame(
      n = nrow(d),
      n_HC = sum(d$analysis_group == 'control'),
      n_GAD = sum(d$analysis_group == 'GAD'),
      historical_lower = -.6,
      historical_upper = .6,
      actual_min = rr[1],
      actual_max = rr[2],
      display_lower = yl[1],
      display_upper = yl[2],
      n_FC_values_outside_historical = sum(abs(as.matrix(d[ord])) > .6)
    )
    # Drop identifiers before plotting; no participant-level CSV/RDS outputs.
    z <- d %>% transmute(group = factor(ifelse(
      analysis_group == 'control', 'HC', 'GAD'
    ), levels = groups), across(all_of(c(ord, vars)))) %>%
      pivot_longer(all_of(vars), names_to = 'symptom_variable', values_to =
                     'score') %>% pivot_longer(all_of(ord), names_to = 'DV', values_to = 'FC') %>%
      mutate(
        symptom = factor(unname(symptom_labels[symptom_variable]), levels = symptoms),
        connectivity = factor(unname(lab[DV]), levels = unname(lab))
      ) %>% arrange(group)
    ck(nrow(z) == 3146L * 80L, 'Local scatter expansion mismatch')
    rm(d)
    # Individual ggplots instead of facet_grid: every panel has its own axes,
    # ticks and exact historical axis titles, including ggplot2 3.4.x.
    make_scatter <- function(id, sel) {
      gg <- if (id == 'S2')
        'GAD'
      else if (id == 'S4')
        'HC'
      else
        groups
      zz <- z %>% filter(DV %in% sel, group %in% gg)
      aa <- figs[[id]] %>% filter(DV %in% sel) %>% mutate(group = factor(group, levels =
                                                                           groups)) %>% arrange(group)
      panel_grid <- expand_grid(DV = sel, symptom_variable = vars)
      panels <- lapply(seq_len(nrow(panel_grid)), function(k) {
        v <- panel_grid$DV[k]
        sv <- panel_grid$symptom_variable[k]
        x <- zz[zz$DV == v & zz$symptom_variable == sv, ]
        a <- aa[aa$DV == v & aa$symptom_variable == sv, ]
        ck(
          nrow(x) == (if (id == 'S2')
            157L
            else if (id == 'S4')
              2989L
            else
              3146L) &&
            nrow(a) == length(gg) &&
            setequal(as.character(a$group), gg),
          'Scatter panel/model mismatch'
        )
        a <- a[match(gg, as.character(a$group)), ]
        anno <- paste0(
          if (id == 'S3')
            paste0(a$group, ': ')
          else
            '',
          sprintf('adjusted b = %.6f', a$estimate),
          collapse = '\n'
        )
        # Observed-score range by symptom and sample; no clipping of FC extremes.
        ggplot(x, aes(score, FC, colour = group)) +
          geom_point(aes(alpha = group),
                     size = .65,
                     show.legend = FALSE) +
          geom_smooth(
            aes(fill = group),
            method = 'lm',
            formula = y ~ x,
            se = TRUE,
            level = .95,
            linewidth = .65,
            alpha = .15
          ) +
          annotate(
            'text',
            x = Inf,
            y = Inf,
            label = anno,
            hjust = 1.04,
            vjust = 1.15,
            size = 2.5,
            colour = 'grey20',
            lineheight = .95
          ) +
          coord_cartesian(ylim = yl) +
          scale_y_continuous(
            breaks = seq(-.6, .6, .3),
            labels = scales::label_number(accuracy = .1)
          ) +
          scale_x_continuous(breaks = scales::breaks_width(10)) +
          scale_colour_manual(
            values = cols,
            breaks = gg,
            name = 'Diagnostic Group',
            guide = if (id == 'S3')
              'legend'
            else
              'none'
          ) +
          scale_fill_manual(values = cols, guide = 'none') +
          scale_alpha_manual(values = c(HC = .18, GAD = .45), guide = 'none') +
          labs(x = unname(symptom_labels[sv]), y = unname(lab[v])) +
          theme_base + theme(
            axis.title.x = element_text(size = 10, margin = margin(t = 4)),
            axis.title.y = element_text(size = 10, margin = margin(r = 4)),
            axis.text = element_text(size = 9),
            axis.line = element_line(colour = 'black', linewidth = .7),
            plot.margin = margin(5, 5, 5, 5)
          ) +
          guides(colour = if (id == 'S3')
            guide_legend(override.aes = list(alpha = 1))
            else
              'none')
      })
      ck(length(panels) == length(sel) * length(vars),
         'Missing scatter panels')
      wrap_plots(panels, ncol = 4, guides = 'collect') &
        theme(legend.position = 'bottom',
              legend.justification = 'center')
    }
    pages <- split(ord, rep(1:4, each = 5))
    for (id in names(figs)) {
      folder <- file.path(out, 'B_historical_scatter')
      stub <- paste0('Figure', id, '_B_historical_scatter')
      # One complete multipage PDF plus page PNGs; no partial subset of results.
      grDevices::cairo_pdf(
        file.path(folder, paste0(stub, '.pdf')),
        width = 15.5,
        height = 12.5,
        onefile = TRUE,
        bg = 'white'
      )
      tryCatch({
        for (i in seq_along(pages)) {
          message(id, ' scatter page ', i, '/4')
          print(make_scatter(id, pages[[i]]))
        }
      }, finally = grDevices::dev.off())
      for (i in seq_along(pages))
        ggsave(
          file.path(folder, paste0(stub, '_page', i, '.png')),
          make_scatter(id, pages[[i]]),
          width = 15.5,
          height = 12.5,
          units = 'in',
          dpi = 300,
          bg = 'white'
        )
      if (overview)
        save_dual(
          make_scatter(id, ord),
          'B_historical_scatter',
          paste0(stub, '_all80'),
          15.5,
          48
        )
    }
  }
  # Aggregate-only QA and caption notes, not embedded in the figures.
  write_csv(all_effects,
            file.path(out, 'internal_QA', 'model_effects_plotted.csv'))
  qa <- all_effects %>% group_by(figure, group, model, n_model) %>% summarise(
    n_effects = n(),
    n_nominal = sum(p < .05),
    n_FDR = sum(q <= .05),
    min_FDR = min(q),
    .groups = 'drop'
  )
  write_csv(qa,
            file.path(out, 'internal_QA', 'dimensional_figure_QA.csv'))
  write_csv(
    mix %>% select(
      column_name,
      symptom_variable,
      interaction_p_value,
      interaction_p_value_fdr_across_family
    ),
    file.path(out, 'internal_QA', 'S3_omnibus_interactions.csv')
  )
  if (!is.null(scatter_qa))
    write_csv(scatter_qa,
              file.path(out, 'internal_QA', 'scatter_cohort_QA.csv'))
  write_csv(
    data.frame(
      page = rep(1:4, each = 5),
      DV = ord,
      connectivity = unname(lab)
    ),
    file.path(out, 'internal_QA', 'scatter_page_manifest.csv')
  )
  writeLines(
    c(
      'S2: separately fitted GAD CBCL models (n=157); S4: separately fitted HC models (n=2989).',
      'S3: HC and GAD conditional symptom slopes from the same combined interaction model (n=3146; HC=2989, GAD=157). The S3 C third panel is the directly estimated GAD-minus-HC slope contrast, not a comparison of independent subgroup fits.',
      'A: points are adjusted slopes per 10 CBCL T-score points; lines are saved pointwise 95% t-based CIs, not simultaneous intervals. All four symptom panels and 20 outcomes are shown.',
      'C: signed adjusted slope per 10 T-score points; colors encode magnitude/direction, not statistical significance. Shared scale across all C candidates.',
      'No CBCL effect family shown survives its full 80-test BH correction; no CBCL symptom-by-diagnosis omnibus interaction survives BH. Nominal effects are not singled out.',
      'B: points are observed scores/connectivity in the finalized model sample. Lines and shaded ribbons are unadjusted group-specific OLS fits and pointwise 95% mean CIs, not LMM predictions. Text is explicitly labeled adjusted b per one T-score point from the corresponding saved LMM.',
      'B: 4 pages per figure with all 80 panels; page order follows anatomical order used by Figures 1 and the supplementary tables. Each panel has its own axes and historical CBCL T Score and connectivity labels. FC tick marks follow the historical -0.6 to 0.6 range; axis limits include any observed extremes.',
      'No model refits except descriptive OLS smooths for B; no individual-level data files exported. Keep outputs local; do not commit the figures or QA exports to GitHub.'
    ),
    file.path(out, 'figure_caption_notes.txt')
  )
  print(qa)
  message('Saved supplementary figure candidates in ', out)
})()
