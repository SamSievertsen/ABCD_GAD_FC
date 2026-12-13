# Full Table S1 export; preserves original model specification and default optimizer.
# Separately runs optimizer sensitivity checks for flagged nonconvergent fits.
# ABCD GAD replacement manuscript. Run from repo root.
# Reconstruct historical sample using corrected FC sources; no input modification.
# Only aggregate outputs are exported.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(readxl)
  library(lmerTest); library(car)
})
options(digits = 8)
base_dir <- 'data_processed/main_analysis'
res_dir <- 'results/results_149_vars'
out_dir <- file.path(res_dir, 'figure1_candidates')
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
# Adjustable presentation settings
hc_col <- '#218380'; gad_col <- '#D81159'
font <- 'sans'
key <- c('subjectkey', 'eventname')
within_van <- 'rsfmri_c_ngd_vta_ngd_vta'
an_sn <- 'rsfmri_c_ngd_ad_ngd_sa'
check <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)
need <- function(d, cols, label) check(all(cols %in% names(d)), paste(label, 'missing:', paste(setdiff(cols, names(d)), collapse = ', ')))
num <- function(x) {
  y <- suppressWarnings(as.numeric(as.character(x)))
  check(!any(!is.na(x) & is.na(y)), 'Non-numeric values in a numeric imaging/model column.')
  y
}
read_input <- function(path) {
  check(file.exists(path), paste('Missing file:', path))
  readr::read_csv(path, show_col_types = FALSE, name_repair = 'check_unique')
}
keys <- function(d, label) {
  if (!'subjectkey' %in% names(d) && 'src_subject_id' %in% names(d)) d$subjectkey <- d$src_subject_id
  need(d, key, label)
  d <- d %>% mutate(across(all_of(key), ~trimws(as.character(.x))))
  check(!anyNA(d[key]) && !any(d$subjectkey == '' | d$eventname == ''), paste(label, 'missing keys'))
  check(!anyDuplicated(d[key]), paste(label, 'duplicate subject-event keys'))
  d
}
# The expanded testing universe is the 149 FC columns in the final QC subset.
# Explicitly restrict by the two tabulated FC naming conventions, not positions.
# A mismatch is an error, not an opportunity to choose a different family.
scaffold <- keys(read_input(file.path(base_dir, 'site_visit_analysis_data.csv')), 'Historical cross-sectional scaffold')
subset_fc <- keys(read_input(file.path(base_dir, 'subset_qcd_imaging_data_149vars.csv')), 'Corrected QC subset')
raw_fc <- keys(read_input(file.path(base_dir, 'corrected_rsfmri_data_all_rows.csv')), 'Full corrected imaging')
cc <- grep('^rsfmri_c_ngd_[a-z]+_ngd_[a-z]+$', names(subset_fc), value = TRUE)
sc <- grep('^rsfmri_cor_ngd_[a-z]+_scs_[a-z]+$', names(subset_fc), value = TRUE)
check(length(cc) == 37L && length(sc) == 112L,
      sprintf('Expected 37 cortical and 112 cortical-subcortical columns, found %d and %d. Verify exact historical 149-variable selection before proceeding.', length(cc), length(sc)))
all_dvs <- c(cc, sc)
check(length(unique(all_dvs)) == 149L, 'Invalid 149-metric family')
# Exact originally tested 94 variable names from submitted Table S1.
# Preserve the historical column family, including distinct named reverse pairs.
original_94 <- c(
  'rsfmri_c_ngd_cgc_ngd_cgc', 'rsfmri_c_ngd_cgc_ngd_dt', 'rsfmri_c_ngd_cgc_ngd_fo',
  'rsfmri_c_ngd_cgc_ngd_vta', 'rsfmri_c_ngd_dla_ngd_cgc', 'rsfmri_c_ngd_dla_ngd_dla',
  'rsfmri_c_ngd_dla_ngd_dt', 'rsfmri_c_ngd_dla_ngd_sa', 'rsfmri_c_ngd_dla_ngd_vta',
  'rsfmri_c_ngd_dt_ngd_dt', 'rsfmri_c_ngd_dt_ngd_fo', 'rsfmri_c_ngd_dt_ngd_sa',
  'rsfmri_c_ngd_dt_ngd_vta', 'rsfmri_c_ngd_fo_ngd_dt', 'rsfmri_c_ngd_fo_ngd_fo',
  'rsfmri_c_ngd_fo_ngd_sa', 'rsfmri_c_ngd_fo_ngd_vta', 'rsfmri_c_ngd_sa_ngd_cgc',
  'rsfmri_c_ngd_sa_ngd_sa', 'rsfmri_c_ngd_sa_ngd_vta', 'rsfmri_c_ngd_vta_ngd_dt',
  'rsfmri_c_ngd_vta_ngd_vta', 'rsfmri_cor_ngd_cerc_scs_aalh', 'rsfmri_cor_ngd_cerc_scs_aarh',
  'rsfmri_cor_ngd_cerc_scs_aglh', 'rsfmri_cor_ngd_cerc_scs_agrh', 'rsfmri_cor_ngd_cerc_scs_cdelh',
  'rsfmri_cor_ngd_cerc_scs_cderh', 'rsfmri_cor_ngd_cerc_scs_hplh', 'rsfmri_cor_ngd_cerc_scs_hprh',
  'rsfmri_cor_ngd_cerc_scs_ptlh', 'rsfmri_cor_ngd_cerc_scs_ptrh', 'rsfmri_cor_ngd_cerc_scs_thplh',
  'rsfmri_cor_ngd_cerc_scs_thprh', 'rsfmri_cor_ngd_df_scs_aalh', 'rsfmri_cor_ngd_df_scs_aarh',
  'rsfmri_cor_ngd_df_scs_aglh', 'rsfmri_cor_ngd_df_scs_agrh', 'rsfmri_cor_ngd_df_scs_cdelh',
  'rsfmri_cor_ngd_df_scs_cderh', 'rsfmri_cor_ngd_df_scs_hplh', 'rsfmri_cor_ngd_df_scs_hprh',
  'rsfmri_cor_ngd_df_scs_ptlh', 'rsfmri_cor_ngd_df_scs_ptrh', 'rsfmri_cor_ngd_df_scs_thplh',
  'rsfmri_cor_ngd_df_scs_thprh', 'rsfmri_cor_ngd_dsa_scs_aalh', 'rsfmri_cor_ngd_dsa_scs_aarh',
  'rsfmri_cor_ngd_dsa_scs_aglh', 'rsfmri_cor_ngd_dsa_scs_agrh', 'rsfmri_cor_ngd_dsa_scs_cdelh',
  'rsfmri_cor_ngd_dsa_scs_cderh', 'rsfmri_cor_ngd_dsa_scs_hplh', 'rsfmri_cor_ngd_dsa_scs_hprh',
  'rsfmri_cor_ngd_dsa_scs_ptlh', 'rsfmri_cor_ngd_dsa_scs_ptrh', 'rsfmri_cor_ngd_dsa_scs_thplh',
  'rsfmri_cor_ngd_dsa_scs_thprh', 'rsfmri_cor_ngd_fopa_scs_aalh', 'rsfmri_cor_ngd_fopa_scs_aarh',
  'rsfmri_cor_ngd_fopa_scs_aglh', 'rsfmri_cor_ngd_fopa_scs_agrh', 'rsfmri_cor_ngd_fopa_scs_cdelh',
  'rsfmri_cor_ngd_fopa_scs_cderh', 'rsfmri_cor_ngd_fopa_scs_hplh', 'rsfmri_cor_ngd_fopa_scs_hprh',
  'rsfmri_cor_ngd_fopa_scs_ptlh', 'rsfmri_cor_ngd_fopa_scs_ptrh', 'rsfmri_cor_ngd_fopa_scs_thplh',
  'rsfmri_cor_ngd_fopa_scs_thprh', 'rsfmri_cor_ngd_sa_scs_aalh', 'rsfmri_cor_ngd_sa_scs_aarh',
  'rsfmri_cor_ngd_sa_scs_aglh', 'rsfmri_cor_ngd_sa_scs_agrh', 'rsfmri_cor_ngd_sa_scs_cdelh',
  'rsfmri_cor_ngd_sa_scs_cderh', 'rsfmri_cor_ngd_sa_scs_hplh', 'rsfmri_cor_ngd_sa_scs_hprh',
  'rsfmri_cor_ngd_sa_scs_ptlh', 'rsfmri_cor_ngd_sa_scs_ptrh', 'rsfmri_cor_ngd_sa_scs_thplh',
  'rsfmri_cor_ngd_sa_scs_thprh', 'rsfmri_cor_ngd_vta_scs_aalh', 'rsfmri_cor_ngd_vta_scs_aarh',
  'rsfmri_cor_ngd_vta_scs_aglh', 'rsfmri_cor_ngd_vta_scs_agrh', 'rsfmri_cor_ngd_vta_scs_cdelh',
  'rsfmri_cor_ngd_vta_scs_cderh', 'rsfmri_cor_ngd_vta_scs_hplh', 'rsfmri_cor_ngd_vta_scs_hprh',
  'rsfmri_cor_ngd_vta_scs_ptlh', 'rsfmri_cor_ngd_vta_scs_ptrh', 'rsfmri_cor_ngd_vta_scs_thplh',
  'rsfmri_cor_ngd_vta_scs_thprh'
)
check(length(original_94)==94L && all(original_94 %in% all_dvs), 'Expanded subset does not contain every original Table S1 variable.')

# Read saved statistical results and manifest; no new selection on the plotting data.
ref <- readxl::read_excel(file.path(res_dir, 'site_visit_significant_results_149vars.xlsx'))
need(ref, c('column_name', 'Connectivity Metric', 'f_value', 'p_value', 'p_adjusted'), 'Significant results workbook')
ref <- ref %>% transmute(DV = as.character(column_name), label = as.character(`Connectivity Metric`), F_ref = num(f_value), p_ref = num(p_value), q = num(p_adjusted))
manifest <- read_input(file.path(res_dir, 'repeated_measures_dv_manifest_149vars.csv')) %>% arrange(analysis_order)
check(nrow(ref) == 20L && !anyDuplicated(ref$DV) && all(is.finite(ref$q) & ref$q <= .05 & ref$q >= 0) && all(is.finite(ref$F_ref) & is.finite(ref$p_ref)), 'Expected 20 unique FDR significant outcomes.')
check(nrow(manifest) == 20L && setequal(ref$DV, manifest$column_name) && all(ref$DV %in% all_dvs), 'Manifest/workbook/FC family disagree.')
ref <- ref[match(manifest$column_name, ref$DV), ]
# Anatomical labels derived from verified NDA variable codes, not workbook text.
net_sc <- c(au='AN', smh='SMHN', vta='VAN')
reg_sc <- c(thp='Thalamus', cde='Caudate', pt='Putamen', pl='Pallidum')
parse_sig <- function(dv) {
  if (dv == within_van) return(data.frame(network='VAN', network2=NA_character_, region=NA_character_, hemi=NA_character_, label_expected='Within-VAN'))
  if (dv == an_sn) return(data.frame(network='AN', network2='SN', region=NA_character_, hemi=NA_character_, label_expected='AN - SN'))
  m <- regmatches(dv, regexec('^rsfmri_cor_ngd_(au|smh|vta)_scs_(thp|cde|pt|pl)(lh|rh)$', dv))[[1]]
  check(length(m)==4L, paste('Unexpected significant outcome:', dv))
  net <- unname(net_sc[m[2]]); reg <- unname(reg_sc[m[3]]); hem <- if (m[4]=='lh') 'Left' else 'Right'
  data.frame(network=net, network2=NA_character_, region=reg, hemi=hem, label_expected=paste(net, '-', hem, reg))
}
ref <- bind_cols(ref, bind_rows(lapply(ref$DV, parse_sig)))
normalize_label <- function(x) gsub('[^a-z0-9]', '', tolower(x))
check(all(normalize_label(ref$label)==normalize_label(ref$label_expected)), 'Saved outcome label differs from parsed NDA identity; inspect workbook before continuing.')
ref$label <- ref$label_expected
# Historical sample and unchanged covariates; preserve selected events exactly.
need(scaffold, c('analysis_group','sex','site_name','rel_family_id','rsfmri_c_ngd_meanmotion'), 'Scaffold')
scaffold$analysis_group <- case_when(tolower(scaffold$analysis_group)=='control' ~ 'HC', tolower(scaffold$analysis_group)=='hc' ~ 'HC', tolower(scaffold$analysis_group)=='gad' ~ 'GAD', TRUE ~ NA_character_)
check(!anyNA(scaffold$analysis_group) && nrow(scaffold)==3322L && !anyDuplicated(scaffold$subjectkey) && sum(scaffold$analysis_group=='HC')==3158L && sum(scaffold$analysis_group=='GAD')==164L, 'Historical cross-sectional sample counts differ from publication.')
check(all(scaffold$eventname %in% c('baseline_year_1_arm_1','2_year_follow_up_y_arm_1')), 'Unexpected assessment event')
need(raw_fc, c(all_dvs,'rsfmri_c_ngd_meanmotion'), 'Full corrected imaging')
need(subset_fc, c(all_dvs,'rsfmri_c_ngd_meanmotion'), 'Corrected QC subset')
# Align independently by both keys; avoid joins against stale FC columns.
idx <- function(source) match(paste(scaffold$subjectkey, scaffold$eventname, sep='||'), paste(source$subjectkey, source$eventname, sep='||'))
i <- idx(subset_fc); j <- idx(raw_fc)
check(!anyNA(i) && !anyNA(j), 'Missing corrected imaging match in one or both sources for historical sample.')
compare <- function(a,b) {
  a <- num(a); b <- num(b)
  same <- (is.na(a) & is.na(b)) | (!is.na(a) & !is.na(b) & abs(a-b)<=1e-10)
  as.integer(sum(!same))
}
compare_dvs <- c(all_dvs,'rsfmri_c_ngd_meanmotion')
source_audit <- data.frame(DV=compare_dvs, n_disagree=vapply(compare_dvs, function(v) compare(subset_fc[[v]][i],raw_fc[[v]][j]), integer(1)))
# vapply integer may vary with sum() for very large inputs; counts here < 3322.
write_csv(source_audit, file.path(out_dir,'corrected_source_parity.csv'))
check(all(source_audit$n_disagree==0), paste('Corrected imaging sources disagree:',paste(source_audit$DV[source_audit$n_disagree!=0], collapse=', ')))
check(compare(scaffold$rsfmri_c_ngd_meanmotion, subset_fc$rsfmri_c_ngd_meanmotion[i])==0, 'Historical and corrected mean FD disagree.')
dat <- scaffold %>% select(all_of(key), analysis_group, sex, site_name, rel_family_id, rsfmri_c_ngd_meanmotion)
for(v in all_dvs) dat[[v]] <- num(subset_fc[[v]][i])
dat <- dat %>% mutate(analysis_group=factor(analysis_group, levels=c('HC','GAD')), across(c(sex,site_name,rel_family_id,eventname),factor), rsfmri_c_ngd_meanmotion=num(rsfmri_c_ngd_meanmotion))

# The displayed 3 x 8 matrix is a subset of the 149 tested metrics.
required_matrix_dvs <- as.vector(outer(c('au','smh','vta'),
  as.vector(outer(c('thp','cde','pt','pl'),c('lh','rh'),paste0)),
  function(n,r) paste0('rsfmri_cor_ngd_',n,'_scs_',r)))
check(all(required_matrix_dvs %in% all_dvs), 'A displayed matrix cell was not tested.')
# Replicate original type-II F tests, obtain adjusted GAD-HC coefficient + Wald t CI.
# These are validation/export fits only, not a new analytical specification.
fit_one <- function(v, optimizer = NULL) {
  d <- dat %>% select(analysis_group, rsfmri_c_ngd_meanmotion, sex, eventname, site_name, rel_family_id, all_of(v)) %>% rename(FC=all_of(v))
  d <- d[complete.cases(d),,drop=FALSE]
  ctrl <- if (is.null(optimizer)) lme4::lmerControl() else lme4::lmerControl(optimizer=optimizer, optCtrl=list(maxfun=200000))
  fit <- lmerTest::lmer(FC ~ analysis_group + rsfmri_c_ngd_meanmotion + sex + eventname + (1|site_name) + (1|rel_family_id), data=d, REML=TRUE, na.action=na.fail, control=ctrl)
  a <- car::Anova(fit, type='II', test.statistic='F')
  co <- coef(summary(fit)); b <- co['analysis_groupGAD','Estimate']; se <- co['analysis_groupGAD','Std. Error']; df_t <- co['analysis_groupGAD','df']
  get_a <- function(term, col) as.numeric(a[term,col])
  z <- data.frame(DV=v, n=nrow(d), n_HC=sum(d$analysis_group=='HC'), n_GAD=sum(d$analysis_group=='GAD'), beta_GAD_HC=b, SE=se, df_t=df_t, lower95=b-qt(.975,df_t)*se, upper95=b+qt(.975,df_t)*se,
    F=get_a('analysis_group','F'), df=get_a('analysis_group','Df'), residual_df=get_a('analysis_group','Df.res'), p=get_a('analysis_group','Pr(>F)'),
    motion_beta=co['rsfmri_c_ngd_meanmotion','Estimate'], motion_SE=co['rsfmri_c_ngd_meanmotion','Std. Error'], motion_t=co['rsfmri_c_ngd_meanmotion','t value'], motion_p=co['rsfmri_c_ngd_meanmotion','Pr(>|t|)'],
    sex_F=get_a('sex','F'),sex_df=get_a('sex','Df'),sex_residual_df=get_a('sex','Df.res'),sex_p=get_a('sex','Pr(>F)'),
    event_F=get_a('eventname','F'),event_df=get_a('eventname','Df'),event_residual_df=get_a('eventname','Df.res'),event_p=get_a('eventname','Pr(>F)'),singular=lme4::isSingular(fit), convergence=paste(c(fit@optinfo$conv$lme4$messages, if (!is.null(fit@optinfo$conv$opt) && any(fit@optinfo$conv$opt != 0)) paste('Optimizer exit code',fit@optinfo$conv$opt)),collapse='; '))
  z
}
fits <- bind_rows(lapply(seq_along(all_dvs), function(k) {
  message('Exporting model ',k,'/',length(all_dvs),': ',all_dvs[k]); fit_one(all_dvs[k])
}))
check(nrow(fits)==149L && !anyDuplicated(fits$DV) && all(is.finite(fits$p) & fits$p>=0 & fits$p<=1), 'Incomplete 149-model family')
fits$q <- p.adjust(fits$p,method='BH',n=149)
fits <- fits %>% mutate(significant=q<=.05, in_original94=DV %in% original_94)
# Avoid q collision when joining to significant reference workbook.
validation <- ref %>% left_join(select(fits,-q),by='DV') %>% mutate(F_diff=F-F_ref,p_diff=p-p_ref,parity=abs(F_diff)<=1e-3 & abs(p_diff)<=1e-5)
check(all(validation$parity %in% TRUE), 'Significant model parity failed.')
check(setequal(fits$DV[fits$significant],ref$DV), 'Full 149 FDR significant set differs from saved 20 outcomes.')
check(all(abs(fits$q[match(ref$DV,fits$DV)]-ref$q)<=1e-5), 'Full 149 FDR values differ from saved workbook.')
original <- fits[match(original_94,fits$DV),] %>% mutate(q_original94=p.adjust(p,'BH'))
check(all(original$q_original94>.05),'Corrected 94-metric result differs from recorded result.')
write_csv(fits,file.path(res_dir,'site_visit_all_full_model_results_149vars_verified.csv'))
write_csv(original,file.path(res_dir,'site_visit_corrected_original94_verified.csv'))
write_csv(validation,file.path(out_dir,'figure1_model_parity.csv'))
message('Saved full 149 and corrected original 94 results. 149 FDR significant: ',sum(fits$significant),'; original 94 FDR significant: ',sum(original$q_original94<=.05))
message('Corrected original 94 nominal p < .05: ',sum(original$p<.05),'; smallest BH adjusted p: ',format(min(original$q_original94),digits=8))
message('Within-VAN BH adjusted p: 149 family = ',format(fits$q[fits$DV==within_van],digits=8),'; original 94 family = ',format(original$q_original94[original$DV==within_van],digits=8))
# Audit flagged convergence warnings without substituting alternative fits into results.
flagged <- fits$DV[nzchar(fits$convergence)]
if(length(flagged)) {
  alt <- bind_rows(lapply(flagged,function(v) {
    default <- fits[fits$DV==v,] %>% select(DV,beta_GAD_HC,F,p,singular,convergence) %>% mutate(optimizer='default')
    others <- bind_rows(lapply(c('bobyqa','Nelder_Mead'),function(o) {
      message('Optimizer QA: ',v,' / ',o)
      tryCatch(fit_one(v,o) %>% select(DV,beta_GAD_HC,F,p,singular,convergence) %>% mutate(optimizer=o),
        error=function(e) data.frame(DV=v,beta_GAD_HC=NA_real_,F=NA_real_,p=NA_real_,singular=NA,convergence=conditionMessage(e),optimizer=o))
    }))
    bind_rows(default,others) %>% mutate(beta_diff=beta_GAD_HC-default$beta_GAD_HC,F_diff=F-default$F,p_diff=p-default$p,
      close_to_default=abs(beta_diff)<=1e-5 & abs(F_diff)<=1e-3 & abs(p_diff)<=1e-5)
  }))
} else alt <- tibble(DV=character(),beta_GAD_HC=double(),F=double(),p=double(),singular=logical(),convergence=character(),optimizer=character(),beta_diff=double(),F_diff=double(),p_diff=double(),close_to_default=logical())
write_csv(alt,file.path(res_dir,'site_visit_optimizer_QA.csv'))
message('Singular default fits: ',sum(fits$singular),'; flagged convergence fits: ',length(flagged),'. Review optimizer QA before finalizing tables.')
