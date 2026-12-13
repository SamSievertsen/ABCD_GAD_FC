# ABCD GAD replacement: main Figures 2–3 and Supplementary Figure S1.
# Run from repo root; uses existing finalized model exports and corrected local
# plotting data. No model refitting, no individual-level data exported.
suppressPackageStartupMessages({library(dplyr);library(readr);library(ggplot2);library(patchwork)})
res_dir <- 'results/results_149_vars'
sup_dir <- file.path(res_dir,'supplement')
out_dir <- file.path(res_dir,'figures_author_review')
dir.create(out_dir,recursive=TRUE,showWarnings=FALSE)
read <- function(p) read_csv(p,show_col_types=FALSE)
check <- function(x,msg) if(!isTRUE(x)) stop(msg,call.=FALSE)
manifest <- read(file.path(res_dir,'repeated_measures_dv_manifest_149vars.csv')) %>% arrange(analysis_order)
check(nrow(manifest)==20L && !anyDuplicated(manifest$column_name),'Unexpected outcome manifest')
ids <- manifest$column_name
van <- 'rsfmri_c_ngd_vta_ngd_vta'
# Keep the outcome order aligned with Figure 1 B/C, not the significance rank.
region_order <- c('thplh','thprh','cdelh','cderh','ptlh','ptrh','pllh','plrh')
sc_order <- unlist(lapply(c('au','smh','vta'),function(n) paste0('rsfmri_cor_ngd_',n,'_scs_',region_order)))
ordered <- c(van,'rsfmri_c_ngd_ad_ngd_sa',sc_order[sc_order %in% ids])
check(length(ordered)==20L && setequal(ordered,ids),'Outcome order mismatch')
validate_ids <- function(d,v='DV') check(nrow(d)==20L && !anyDuplicated(d[[v]]) && setequal(d[[v]],ids),'Result file does not match finalized outcome manifest')
validate_cohort <- function(d,g,counts) {
  check('subjectkey' %in% names(d) && !anyNA(d$subjectkey) && !anyDuplicated(d$subjectkey),'Unexpected duplicate/missing participant keys')
  check(all(c(g,ids) %in% names(d)),'Missing group or corrected outcomes')
  check(nrow(d)==sum(counts) && all(as.integer(table(factor(d[[g]],levels=names(counts))))==counts),'Unexpected cohort counts')
}
base_theme <- theme_classic(base_size=11) + theme(plot.title=element_text(face='bold',size=12,hjust=.5,margin=margin(b=2)),plot.subtitle=element_text(size=9,hjust=.5),legend.position='bottom',plot.caption=element_text(size=8,hjust=0),axis.text.x=element_text(size=9))
save <- function(p,stub,w,h) {
  check(capabilities('cairo'),'Cairo support is required for PDF export.')
  ggsave(file.path(out_dir,paste0(stub,'.pdf')),p,device=grDevices::cairo_pdf,width=w,height=h,units='in',bg='white')
  ggsave(file.path(out_dir,paste0(stub,'.png')),p,width=w,height=h,units='in',dpi=300,bg='white')
}
# FIGURE 3 first: from aggregate EMMs; legacy folder named sensitivity is the
# published cohort prioritized for the replacement paper, not the QC subset.
rm_dir <- file.path(res_dir,'repeated_measures','published_cohort_sensitivity')
rm <- read(file.path(rm_dir,'interaction_results_20_outcomes.csv'))
validate_ids(rm)
check(all(rm$dataset=='published_cohort_sensitivity') && sum(rm$p_value<.05)==4L && all(rm$p_fdr_20_outcomes>.05),'Unexpected longitudinal results')
check(max(abs(p.adjust(rm$p_value,'BH')-rm$p_fdr_20_outcomes))<1e-8,'Longitudinal FDR mismatch')
em <- read(file.path(rm_dir,'emmeans_nominal_outcomes.csv'))
check(all(em$dataset=='published_cohort_sensitivity'),'Unexpected EMM cohort')
check(setequal(unique(em$DV),rm$DV[rm$p_value<.05]),'EMMs do not match four nominal interactions')
lev <- c('HC','Continuous GAD','GAD Converter','GAD Remitter')
cols <- c(HC='#218380','Continuous GAD'='#D81159','GAD Converter'='#FDB833','GAD Remitter'='#5390D9')
leg <- c('HC (n = 1955)','Continuous GAD (n = 12)','GAD Converter (n = 55)','GAD Remitter (n = 52)')
# Between-group contrasts compare follow-up minus baseline change, NOT groups
# at a given visit. Keep the published-cohort results and the saved BH families.
# Default: BH across all 10 posthocs per outcome, consistent with the analysis
# workflow. Set to 'within_family' for the separate six-change-contrast family.
# Both sets of adjusted p values are checked; neither implies a significant
# omnibus interaction. The external caption must describe the selected family.
change_fdr_scope <- 'within_outcome'
# 'compact': one small superscript code per displayed contrast, no plot-area text.
# 'caption': no comparison codes on the plot; report all contrasts in the caption.
change_display <- 'compact'
check(change_display %in% c('compact','caption'),'Invalid change display')
check(change_fdr_scope %in% c('within_outcome','within_family'),'Invalid change FDR scope')
long_post <- read(file.path(rm_dir,'posthocs_nominal_outcomes.csv'))
nominal <- c(van,setdiff(rm$DV[rm$p_value<.05],van))
check(all(long_post$dataset=='published_cohort_sensitivity') &&
      setequal(unique(long_post$DV),nominal) && nrow(long_post)==40L &&
      all(table(long_post$DV)==10L),'Unexpected longitudinal posthoc family')
change_family <- 'Between-group difference in longitudinal change'
within_family <- 'Within-group follow-up minus baseline'
check(all(long_post$contrast_family %in% c(change_family,within_family)) &&
      all(is.finite(long_post$p.value) & long_post$p.value>=0 & long_post$p.value<=1),
      'Invalid longitudinal posthoc records')
long_post <- long_post %>% group_by(DV) %>%
  mutate(q_check_all=p.adjust(p.value,'BH')) %>% ungroup() %>%
  group_by(DV,contrast_family) %>% mutate(q_check_family=p.adjust(p.value,'BH')) %>% ungroup()
check(all(abs(long_post$q_check_all-long_post$p_fdr_within_outcome)<1e-8) &&
      all(abs(long_post$q_check_family-long_post$p_fdr_within_family)<1e-8),
      'Longitudinal posthoc FDR mismatch')
changes <- long_post %>% filter(contrast_family==change_family)
check(nrow(changes)==24L && all(table(changes$DV)==6L) &&
      all(table(long_post$DV[long_post$contrast_family==within_family])==4L),
      'Expected six between-group and four within-group contrasts per outcome')
spl <- strsplit(changes$group_pairwise,' - ',fixed=TRUE)
check(all(lengths(spl)==2L),'Unrecognized longitudinal group contrast')
canonical_group <- function(x) ifelse(x=='Control','HC',x)
changes$group1 <- canonical_group(vapply(spl,`[`,character(1),1L))
changes$group2 <- canonical_group(vapply(spl,`[`,character(1),2L))
i <- match(changes$group1,lev); j <- match(changes$group2,lev)
check(!anyNA(i) && !anyNA(j) && all(i!=j) &&
      !anyDuplicated(paste(changes$DV,pmin(i,j),pmax(i,j))),
      'Longitudinal posthoc group mapping failed')
check(all(changes$eventname_revpairwise=='2_year_follow_up_y_arm_1 - baseline_year_1_arm_1'),
      'Unexpected change contrast orientation')
# Confirm that the saved posthoc estimates are differences of the plotted EMM changes.
change_em <- em %>% mutate(group=canonical_group(group)) %>% group_by(DV,group) %>%
  summarise(delta=emmean[eventname=='2_year_follow_up_y_arm_1']-emmean[eventname=='baseline_year_1_arm_1'],.groups='drop')
changes <- changes %>%
  left_join(rename(change_em,group1=group,delta1=delta),by=c('DV','group1')) %>%
  left_join(rename(change_em,group2=group,delta2=delta),by=c('DV','group2'))
check(all(is.finite(changes$delta1) & is.finite(changes$delta2)) &&
      all(abs(changes$estimate-(changes$delta1-changes$delta2))<1e-8),
      'Change estimates disagree with plotted EMMs')
changes$q_plot <- if(change_fdr_scope=='within_outcome') changes$p_fdr_within_outcome else changes$p_fdr_within_family
# Fixed pair codes shared across all panels. These identify CONTRASTS, not
# group memberships or differences at a particular assessment.
pair_key <- data.frame(
  pair_code=letters[1:6],
  group_a=c('HC','GAD Converter','Continuous GAD','HC','HC','Continuous GAD'),
  group_b=c('GAD Remitter','GAD Remitter','GAD Remitter','Continuous GAD','GAD Converter','GAD Converter'),
  stringsAsFactors=FALSE)
pair_id <- function(a,b) paste(pmin(match(a,lev),match(b,lev)),pmax(match(a,lev),match(b,lev)),sep=':')
pair_key$id <- pair_id(pair_key$group_a,pair_key$group_b)
changes$pair_code <- pair_key$pair_code[match(pair_id(changes$group1,changes$group2),pair_key$id)]
check(!anyNA(changes$pair_code) && all(table(changes$DV,changes$pair_code)==1L),'Pair code mapping failed')
changes <- changes %>% mutate(symbol=case_when(q_plot<=.05~'*',p.value<.05~'+',TRUE~''),
  annotation=if_else(symbol=='','',paste0(pair_code,symbol)),
  panel=LETTERS[match(DV,nominal)],
  displayed_code=if (change_display=='compact') annotation else '')
# Aggregate-only audit and external caption key. Preserve both adjustment families.
write_csv(changes %>% select(DV,DV_Summary,panel,group1,group2,pair_code,estimate,p.value,
  p_fdr_within_outcome,p_fdr_within_family,q_plot,symbol,annotation,displayed_code),
  file.path(out_dir,'figure3_change_contrast_annotation_audit.csv'))
write_csv(pair_key %>% select(-id),file.path(out_dir,'figure3_pair_code_key.csv'))
long_panel <- function(v, main=FALSE) {
  r <- rm[rm$DV==v,]; z <- em[em$DV==v,] %>% mutate(group=factor(if_else(group=='Control','HC',group),levels=lev), time=factor(eventname,levels=c('baseline_year_1_arm_1','2_year_follow_up_y_arm_1'),labels=c('Baseline','2-Year Follow-up')))
  check(nrow(z)==8L && !anyNA(z[c('group','time','emmean','lower.CL','upper.CL')]) && !anyDuplicated(z[c('group','time')]),'Invalid longitudinal EMM grid')
  z <- z %>% mutate(time_num=as.integer(time)-1L) %>% arrange(group,time_num)
  codes <- changes %>% filter(DV==v,displayed_code!='') %>% arrange(pair_code) %>% pull(displayed_code)
  # Superscripts are in the existing outcome-heading row, not in the data region.
  # Standalone figure retains its within-VAN y-axis label and adds only the
  # compact code row when requested; caption-only mode has no standalone title.
  heading <- as.character(r$DV_Summary)
  title <- if(main && length(codes)==0L) NULL else if(length(codes))
    bquote(bold(.(heading))^.(paste(codes,collapse=', '))) else heading
  ggplot(z,aes(time_num,emmean,colour=group,group=group)) +
    geom_ribbon(aes(ymin=lower.CL,ymax=upper.CL,fill=group),alpha=.075,colour=NA,show.legend=FALSE) +
    geom_line(linewidth=.65) + geom_point(size=2.4) +
    scale_x_continuous(breaks=c(0,1),labels=c('Baseline','2-Year Follow-up'),
                       expand=expansion(mult=c(.16,.19))) +
    scale_y_continuous(expand=expansion(mult=c(.04,.04))) +
    scale_fill_manual(values=cols,guide='none') +
    scale_colour_manual(values=cols,breaks=lev,labels=leg,name='Diagnostic group') +
    labs(x=NULL,y=if(main && length(codes)==0L)'Within-VAN connectivity' else 'Connectivity',
         title=title,tag=if(main)NULL else LETTERS[match(v,nominal)]) +
    base_theme + theme(plot.margin=margin(4,13,6,8),legend.justification='center',
      plot.tag=element_text(face='bold',size=13,hjust=0,vjust=1),plot.tag.position=c(.015,.995)) +
    guides(colour=guide_legend(nrow=2,byrow=TRUE))
}
fig3 <- long_panel(van,TRUE)
save(fig3,'Figure3_Within_VAN',7.5,5.4)
fig3_extra <- wrap_plots(lapply(nominal,long_panel),ncol=2,guides='collect') &
  theme(legend.position='bottom',legend.justification='center')
save(fig3_extra,'Figure3_alternative_four_nominal_interactions',10,8)
# FIGURE 2: historical six-group distribution plots, significance dots from
# adjusted pairwise contrasts (15 comparisons per FC outcome).
com_dir <- file.path(sup_dir,'comorbidity_published_sample')
com <- read(file.path(com_dir,'comorbidity_connectivity_omnibus_results.csv'))
validate_ids(com,'column_name')
post <- read(file.path(com_dir,'comorbidity_connectivity_pairwise_posthocs.csv'))
check(nrow(post)==300L && setequal(post$column_name,ids) && all(table(post$column_name)==15L),'Expected 15 pairwise contrasts per outcome')
check(max(abs(p.adjust(com$comorbidity_group_p_value,'BH')-com$comorbidity_group_p_value_fdr_across_20))<1e-8,'Comorbidity FDR mismatch')
com_data <- read('data_processed/supplement_149vars/comorbidity_connectivity_analysis_data_published_sample_149vars.csv')
g <- c('HC','GAD_with_comorbidities','GAD_Only','MDD_Only','Separation_Anxiety_Only','Social_Anxiety_Only')
counts <- setNames(c(3364,38,123,19,33,111),g)
validate_cohort(com_data,'comorbidity_group',counts)
# Check model covariates and connectivity completeness before plotting.
check(all(c('family_id','sex','eventname','site_name','rsfmri_c_ngd_meanmotion') %in% names(com_data)),'Missing comorbidity covariates')
check(all(complete.cases(com_data[c('comorbidity_group','family_id','sex','eventname','site_name','rsfmri_c_ngd_meanmotion',ids)])),'Comorbidity model/plot complete cases differ; inspect diagnostics.')
com_labels <- c('HC','GAD +\nComorbidity','GAD Only','MDD\nno GAD','Separation\nAnx no GAD','Social Anx\nno GAD')
com_cols <- setNames(c('#F8766D','#B79F00','#00BA38','#00BFC4','#619CFF','#F564E3'),g)
com_panel <- function(v) {
  r <- com[com$column_name==v,]; z <- data.frame(g=factor(com_data$comorbidity_group,levels=g),FC=com_data[[v]])
  # Color-coded comparison rows, with a single dot per pair (not duplicated).
  pp <- post[post$column_name==v,]
  check(max(abs(p.adjust(pp$p_value,'BH')-pp$p_value_fdr_within_outcome))<1e-8,'Pairwise FDR mismatch')
  spl <- strsplit(pp$contrast,' - ',fixed=TRUE)
  check(all(lengths(spl)==2L),'Unrecognized contrast label')
  i <- match(vapply(spl,`[`,character(1),1L),g); j <- match(vapply(spl,`[`,character(1),2L),g)
  check(!anyNA(i) && !anyNA(j) && all(i!=j) && !anyDuplicated(paste(pmin(i,j),pmax(i,j))),'Pairwise contrast group mapping failed')
  # Earlier group in displayed order = colored row; later group = dot above violin.
  rr <- range(z$FC,finite=TRUE); delta <- max(diff(rr),.01)
  y0 <- rr[2]+.045*delta; gap <- .058*delta
  lines <- data.frame(g=factor(g,levels=g),y=y0+(6:1)*gap)
  marks <- data.frame(g=factor(g[pmin(i,j)],levels=g),x=pmax(i,j),p=pp$p_value,q=pp$p_value_fdr_within_outcome) %>% mutate(y=lines$y[match(g,lines$g)],status=if_else(q<=.05,'FDR','Nominal')) %>% filter(p<.05)
  ggplot(z,aes(as.numeric(g),FC,group=g,fill=g)) + geom_violin(trim=TRUE,linewidth=.35,colour='black') + geom_boxplot(width=.12,fill='white',alpha=1,colour='grey20',outlier.shape=NA,linewidth=.3) + geom_segment(data=lines,aes(x=1,xend=6,y=y,yend=y,colour=g),inherit.aes=FALSE,linewidth=.5,alpha=.8) + geom_point(data=marks %>% filter(status=='FDR'),aes(x=x,y=y),inherit.aes=FALSE,shape=21,fill='black',colour='black',size=1.35,stroke=.28) + geom_point(data=marks %>% filter(status=='Nominal'),aes(x=x,y=y),inherit.aes=FALSE,shape=21,fill='white',colour='black',size=1.35,stroke=.28) + scale_x_continuous(breaks=1:6,labels=com_labels) + scale_fill_manual(values=com_cols,guide='none') + scale_colour_manual(values=com_cols,guide='none') + labs(x=NULL,y='Connectivity',title=r$DV_Summary) + base_theme + theme(axis.text.x=element_text(angle=40,hjust=1,size=8))
}
pass <- com$column_name[com$comorbidity_group_p_value_fdr_across_20<=.05]
check(length(pass)==8L && van %in% pass,'Unexpected eight omnibus findings')
pass <- ordered[ordered %in% pass]
focus <- c(van,'rsfmri_cor_ngd_au_scs_thplh','rsfmri_cor_ngd_au_scs_ptlh')
check(all(focus %in% pass),'Focus outcomes not in significant omnibus family')
# One compact legend, physically centered in the entire figure, independent of
# which statuses are present in any individual panel. Filled white nominal dots
# mask the colored comparison lines beneath them.
key <- grid::legendGrob(labels=c('FDR-corrected p <= .05','Nominal p < .05 only'),
  nrow=1,byrow=TRUE,pch=c(21,21),gp=grid::gpar(col='black',fill=c('black','white'),fontsize=10),
  hgap=grid::unit(1.2,'lines'))
shared_key <- grid::grobTree(key,vp=grid::viewport(width=grid::grobWidth(key),height=grid::grobHeight(key)))
compose_com <- function(v,ncol,h) {
  panels <- wrap_plots(lapply(v,com_panel),ncol=ncol)
  wrap_plots(wrap_elements(full=panels),wrap_elements(full=shared_key),ncol=1,heights=c(h,.42))
}
fig2 <- compose_com(pass,2,12)
save(fig2,'Figure2_eight_omnibus_significant',12,13)
fig2_focus <- compose_com(focus,3,4.5)
save(fig2_focus,'Figure2_alternative_three_focused',13,5.2)
# SUPPLEMENTARY FIGURE S1: parent OR youth diagnosis sensitivity.
int_dir <- file.path(sup_dir,'integrated_parent_youth_published_sample')
int <- read(file.path(int_dir,'integrated_parent_youth_connectivity_omnibus_results.csv'))
validate_ids(int)
check(sum(int$group_p_fdr_across_20<=.05)==5L && max(abs(p.adjust(int$group_p,'BH')-int$group_p_fdr_across_20))<1e-8,'Parent/youth FDR mismatch')
int_data <- read('data_processed/supplement_149vars/integrated_parent_youth_GAD_HC_analysis_data_published_sample_149vars.csv')
validate_cohort(int_data,'group',c(HC=2759,GAD=210))
check(all(c('family_id','sex','eventname','site_name','rsfmri_c_ngd_meanmotion') %in% names(int_data)),'Missing parent/youth covariates')
check(all(complete.cases(int_data[c('group','family_id','sex','eventname','site_name','rsfmri_c_ngd_meanmotion',ids)])) && all(int$n_obs==nrow(int_data)),'Parent/youth plot/model sample mismatch')
int_panel <- function(v) {
  r <- int[int$DV==v,]; z <- data.frame(group=factor(int_data$group,levels=c('HC','GAD')),FC=int_data[[v]])
  ggplot(z,aes(group,FC,fill=group)) + geom_violin(trim=TRUE,colour='grey25',linewidth=.3) + geom_boxplot(width=.1,outlier.shape=NA,fill='white',alpha=1,colour='grey20',linewidth=.3) + scale_fill_manual(values=c(HC='#218380',GAD='#D81159'),guide='none') + labs(title=paste0(r$DV_Summary,if(r$group_p_fdr_across_20<=.05)' *' else if(r$group_p<.05)' +' else ''),x=NULL,y='Connectivity') + base_theme
}
figS1 <- wrap_plots(lapply(ordered,int_panel),ncol=4)
save(figS1,'FigureS1_parent_youth_20_outcomes',12,13)
message('Author-review Figures 2, 3 and S1 saved in ',out_dir)
