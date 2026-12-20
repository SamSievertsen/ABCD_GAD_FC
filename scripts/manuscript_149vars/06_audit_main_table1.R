# ABCD GAD replacement manuscript: audit Main Table 1 descriptives.
# Run from repository root. No participant resampling, model fitting, or edits
# to analysis datasets. Outputs contain aggregate counts and statistics only.
# Compare the output against the published Table 1 before changing any values.
(function() {
  suppressPackageStartupMessages(library(dplyr))
  old <- options(scipen = 999, digits = 16)
  on.exit(options(old), add = TRUE)
  ck <- function(ok, msg) if (!isTRUE(ok)) stop(msg, call. = FALSE)
  need <- function(d, cols) ck(all(cols %in% names(d)),
    paste('Missing columns:', paste(setdiff(cols, names(d)), collapse = ', ')))
  num <- function(x) suppressWarnings(as.numeric(as.character(x)))
  events <- c('baseline_year_1_arm_1', '2_year_follow_up_y_arm_1')
  scores <- c('cbcl_scr_syn_internal_t', 'cbcl_scr_syn_external_t',
              'cbcl_scr_syn_anxdep_t', 'cbcl_scr_dsm5_anxdisord_t')
  flags <- sub('_t$', '_nm', scores)
  # The original 3,322-person cross-sectional scaffold preserves the selected
  # assessment, diagnostic group, age, sex, and motion values.
  d <- read.csv('data_processed/main_analysis/site_visit_analysis_data.csv',
                stringsAsFactors = FALSE)
  fields <- c('subjectkey','eventname','analysis_group','interview_age',
              'age_in_years','sex','site_name','rsfmri_c_ngd_meanmotion')
  need(d, fields)
  d <- d %>% select(all_of(fields)) %>%
    mutate(across(c(subjectkey,eventname,analysis_group,sex,site_name),
                  ~trimws(as.character(.x))),
           analysis_group=case_when(tolower(analysis_group) %in% c('hc','control') ~ 'HC',
                                    tolower(analysis_group)=='gad' ~ 'GAD',
                                    TRUE ~ NA_character_),
           across(c(interview_age,age_in_years,rsfmri_c_ngd_meanmotion),num))
  ck(nrow(d)==3322L && !anyNA(d$subjectkey) && all(nzchar(d$subjectkey)) &&
     !anyDuplicated(d$subjectkey) && !anyNA(d$analysis_group) &&
     sum(d$analysis_group=='HC')==3158L && sum(d$analysis_group=='GAD')==164L &&
     all(d$eventname %in% events), 'Published cross-sectional cohort mismatch')
  ck(all(is.finite(d$age_in_years) & is.finite(d$interview_age) &
         is.finite(d$rsfmri_c_ngd_meanmotion)) &&
     all(d$age_in_years==floor(d$interview_age/12)), 'Historical completed-years age or FD check failed')
  ck(all(d$sex %in% c('F','M')), 'Unexpected historical sex coding')
  # Follow the scanner-prefix convention in the existing demographic scripts.
  d <- d %>% mutate(scanner=case_when(startsWith(site_name,'G') ~ 'GE',
                                      startsWith(site_name,'P') ~ 'Philips',
                                      startsWith(site_name,'S') ~ 'Siemens',
                                      TRUE ~ NA_character_))
  ck(!anyNA(d$scanner),'Unrecognized scanner manufacturer coding')
  # Baseline race/ethnicity coding from acspsw03, as in the original analyses.
  race <- read.delim('data_raw/acspsw03.txt',stringsAsFactors=FALSE,
                     colClasses='character')
  need(race,c('subjectkey','eventname','race_ethnicity'))
  race <- race %>% filter(eventname==events[1]) %>%
    transmute(subjectkey=trimws(subjectkey),
              race=unname(c('1'='White','2'='Black','3'='Hispanic',
                            '4'='Asian','5'='Other')[trimws(race_ethnicity)])) %>%
    filter(subjectkey %in% d$subjectkey)
  ck(!anyDuplicated(race$subjectkey),'Duplicate baseline race records in the selected cohort')
  d <- left_join(d,race,by='subjectkey')
  # Preserve the historical four-scale complete-case CBCL eligibility rule used
  # in the existing demographic scripts. Also report scale-specific valid-score
  # summaries so any difference from published Table 1 can be investigated
  # rather than silently changing the reporting convention.
  cb <- read.csv('data_raw/abcd_cbcls01.csv',stringsAsFactors=FALSE)
  need(cb,c('src_subject_id','eventname',scores,flags))
  cb <- cb %>% filter(eventname %in% events) %>%
    transmute(subjectkey=trimws(as.character(src_subject_id)),
              eventname=trimws(as.character(eventname)),
              across(all_of(c(scores,flags)),num)) %>%
    semi_join(d,by=c('subjectkey','eventname'))
  ck(!anyDuplicated(cb[c('subjectkey','eventname')]),'Duplicate selected CBCL subject-event records')
  for(i in seq_along(scores)) {
    s <- scores[i]; f <- flags[i]
    cb[[s]][!is.finite(cb[[s]]) | is.na(cb[[f]]) | cb[[f]]!=0] <- NA_real_
  }
  cb <- select(cb,subjectkey,eventname,all_of(scores))
  d <- left_join(d,cb,by=c('subjectkey','eventname'))
  ck(nrow(d)==3322L && !anyDuplicated(d$subjectkey),'Demographic join changed sample')
  d$all_four_CBCL <- complete.cases(d[scores])
  groups <- list(HC=d[d$analysis_group=='HC',],GAD=d[d$analysis_group=='GAD',],Total=d)
  ms <- function(x) c(n=sum(is.finite(x)),mean=mean(x,na.rm=TRUE),sd=sd(x,na.rm=TRUE))
  row <- function(group,metric,n,denom,mean=NA_real_,sd=NA_real_,percent=NA_real_,rule='All selected participants') {
    data.frame(group,metric,n,denominator=denom,mean,sd,percent,rule,stringsAsFactors=FALSE)
  }
  res <- list(); add <- function(x) res[[length(res)+1L]] <<- x
  for(g in names(groups)) {
    x <- groups[[g]]; N <- nrow(x)
    countrow <- function(metric,cond) {n <- sum(cond,na.rm=TRUE); row(g,metric,n,N,percent=100*n/N)}
    meanrow <- function(metric,values,rule='All selected participants') {r<-ms(values); row(g,metric,unname(r['n']),N,unname(r['mean']),unname(r['sd']),rule=rule)}
    add(row(g,'Sample N',N,N))
    add(meanrow('Age (completed years)',x$age_in_years))
    add(countrow('Female',x$sex=='F'))
    add(meanrow('Framewise displacement (mm)',x$rsfmri_c_ngd_meanmotion))
    for(k in c('White','Black','Hispanic','Asian','Other')) add(countrow(paste('Race/ethnicity:',k),x$race==k))
    add(countrow('Race/ethnicity: missing or unsure',is.na(x$race)))
    for(k in c('GE','Philips','Siemens')) add(countrow(paste('Scanner:',k),x$scanner==k))
    add(countrow('Selected assessment: baseline',x$eventname==events[1]))
    add(countrow('Selected assessment: Year 2',x$eventname==events[2]))
    add(countrow('CBCL: all four valid',x$all_four_CBCL))
    for(s in scores) {
      add(meanrow(s,x[[s]][x$all_four_CBCL],'All four CBCL scores valid'))
      add(meanrow(s,x[[s]],'Scale-specific valid CBCL score (audit only)'))
    }
  }
  result <- bind_rows(res)
  # Preserve treatment reporting separately. These legacy aggregate counts
  # were already validated against the published Main Table 1; no refitting.
  tx <- read.csv('results/hc_gad_group_con_difference_treatment_summary_stats.csv',stringsAsFactors=FALSE)
  need(tx,c('variable','GAD','control','whole_sample'))
  ck(!anyDuplicated(tx$variable) && sum(tx$variable=='group_n')==1L,'Invalid treatment summary')
  ck(all(as.numeric(unlist(tx[tx$variable=='group_n',c('GAD','control','whole_sample')],use.names=FALSE))==c(164,3158,3322)),
     'Treatment summary cohort mismatch')
  for(v in tx$variable[startsWith(tx$variable,'n_')]) {
    vv<-as.numeric(unlist(tx[tx$variable==v,c('GAD','control','whole_sample')],use.names=FALSE))
    ck(all(is.finite(vv) & vv>=0 & vv==floor(vv) & vv<=c(164,3158,3322)) && sum(vv[1:2])==vv[3],paste('Invalid treatment count:',v))
    pv<-sub('^n_','percent_',v)
    ck(pv %in% tx$variable,paste('Missing treatment percentage:',pv))
    pp<-as.numeric(unlist(tx[tx$variable==pv,c('GAD','control','whole_sample')],use.names=FALSE))
    ck(all(abs(pp-100*vv/c(164,3158,3322))<1e-8),paste('Treatment percentage mismatch:',v))
  }
  out <- file.path('results/results_149_vars','manuscript_tables_inputs')
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write.csv(result,file.path(out,'main_table1_descriptive_audit.csv'),row.names=FALSE,na='')
  print(result,row.names=FALSE)
  message('Saved aggregate Table 1 audit: ',file.path(out,'main_table1_descriptive_audit.csv'))
})()
