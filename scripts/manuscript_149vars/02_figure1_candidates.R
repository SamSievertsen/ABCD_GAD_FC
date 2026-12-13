# ABCD GAD replacement manuscript. Run from repo root.
# Reconstruct historical sample using corrected FC sources; no input modification.
# Only aggregate outputs are exported.
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(readr); library(readxl)
  library(ggplot2); library(patchwork); library(ggseg); library(ggsegGordon)
})
options(digits = 8)
base_dir <- 'data_processed/main_analysis'
res_dir <- 'results/results_149_vars'
cache_dir <- file.path(res_dir, 'figure1_candidates')
out_dir <- file.path(res_dir, 'figure1_author_review')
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
# Use the successfully validated aggregate output from the first run. Only use
# this cache with unchanged analysis inputs. If inputs change, rerun full export.
cache <- read_input(file.path(cache_dir,'figure1_model_parity.csv'))
need(cache,c('DV','F_ref','p_ref','q','F','p','n','n_HC','n_GAD','beta_GAD_HC','parity'),'Model parity cache')
check(nrow(cache)==20L && !anyDuplicated(cache$DV) && setequal(cache$DV,ref$DV),'Invalid parity cache')
cache <- cache[match(ref$DV,cache$DV),]
check(all(cache$parity %in% TRUE) && all(abs(cache$F-ref$F_ref)<=1e-3 & abs(cache$p-ref$p_ref)<=1e-5) && all(abs(cache$q-ref$q)<=1e-10),'Cached models do not match current reference results')
check(all(cache$n==3322 & cache$n_HC==3158 & cache$n_GAD==164) && all(is.finite(cache$beta_GAD_HC) & cache$beta_GAD_HC>0),'Unexpected cached sample counts or effect direction')
validation <- bind_cols(ref,select(cache,n,n_HC,n_GAD,beta_GAD_HC))
# Plot model-specific complete cases; violin distributions are unadjusted.
res <- validation
check(all(is.finite(res$beta_GAD_HC)), 'Missing adjusted contrast')
# Select EXACT names in the installed atlas; counts reflect supplied atlas listing.
network_prefix <- c(AN='Auditory', SMHN='SMhand', VAN='VentralAttn', SN='Salience')
network_n <- c(AN=24L,SMHN=38L,VAN=23L,SN=4L)
aseg_name <- c(Thalamus='thalamus proper',Caudate='caudate',Putamen='putamen',Pallidum='pallidum')
brain_plots <- list(); sub_plots <- list(); atlas_audit <- list()
for (net in names(network_prefix)) {
  pnames <- grep(paste0('^',network_prefix[net],'_[0-9]+$'),brain_regions(gordon),value=TRUE)
  check(length(pnames)==network_n[net] && !anyDuplicated(pnames),paste('Unexpected Gordon parcel count:',net))
  atlas_data <- sf::st_drop_geometry(gordon$data)
  need(atlas_data,c('region','hemi'),'Gordon atlas')
  check(all(pnames %in% atlas_data$region) && setequal(tolower(unique(atlas_data$hemi[atlas_data$region %in% pnames])),c('left','right')), paste('Gordon parcel geometry/hemisphere mismatch:',net))
  check(all(pnames %in% names(gordon$palette)),paste('Missing Gordon colors:',net))
  atlas_audit[[net]] <- data.frame(atlas='Gordon',network_or_region=net,hemi=NA_character_,region=pnames)
  pdat <- data.frame(region=pnames,reg_col=pnames)
  brain_plots[[net]] <- ggseg(pdat,atlas=gordon,colour='black',size=.1,show.legend=FALSE,position='stacked',mapping=aes(fill=reg_col)) + scale_fill_brain2(gordon$palette[pnames]) + labs(title=net,x=NULL,y=NULL) + theme_void(base_family=font) + theme(plot.title=element_text(hjust=.5,size=11.5,margin=margin(b=2)),plot.margin=margin(1,1,1,1))
}
a <- sf::st_drop_geometry(aseg$data)
need(a,c('region','hemi','side'),'aseg atlas')
for(reg in names(aseg_name)) for(hem in c('Left','Right')) {
  nm <- unname(aseg_name[reg]); h <- tolower(hem); tag <- paste(hem,reg)
  sel <- a[which(a$region==nm & tolower(a$hemi)==h),,drop=FALSE]
  check(nrow(sel)>0L && nm %in% names(aseg$palette),paste('Missing exact aseg region/hemisphere:',tag))
  check(any(tolower(sel$side)=='coronal',na.rm=TRUE),paste('Missing coronal geometry:',tag))
  atlas_audit[[tag]] <- data.frame(atlas='aseg',network_or_region=reg,hemi=h,region=nm)
  pdat <- data.frame(region=nm,hemi=h,reg_col=nm)
  sub_plots[[tag]] <- ggseg(pdat,atlas=aseg,colour='black',size=.1,show.legend=FALSE,view='coronal',mapping=aes(fill=reg_col)) + scale_fill_brain2(aseg$palette[nm]) + labs(title=tag,x=NULL,y=NULL) + theme_void(base_family=font) + theme(plot.title=element_text(hjust=.5,size=10.5,margin=margin(b=2)),plot.margin=margin(1,1,1,1))
}
write_csv(bind_rows(atlas_audit),file.path(out_dir,'atlas_parcel_manifest.csv'))
# All plotted points are distributions only; no individual points printed/exported.
q_lab <- function(q) ifelse(q<.001,'q < .001',paste0('q = ',sub('^0','',sprintf('%.3f',q))))
violin <- function(r) {
  d <- dat %>% select(analysis_group, rsfmri_c_ngd_meanmotion, sex,eventname,site_name,rel_family_id, all_of(r$DV)) %>% rename(FC=all_of(r$DV))
  d <- d[complete.cases(d),,drop=FALSE]
  check(nrow(d)==r$n,'Plot/model sample mismatch')
  ggplot(d,aes(analysis_group,FC,fill=analysis_group)) + geom_violin(trim=TRUE,colour='grey25',linewidth=.3) + geom_boxplot(width=.10,fill='white',alpha=1,colour='grey20',outlier.shape=NA,linewidth=.3) + scale_fill_manual(values=c(HC=hc_col,GAD=gad_col)) + labs(title=r$label,x=NULL,y='Connectivity') + theme_bw(base_size=10,base_family=font) + theme(panel.grid=element_blank(),legend.position='none',plot.title=element_text(hjust=.5,size=12,face='bold',margin=margin(b=2)),plot.subtitle=element_text(hjust=.5,size=9),plot.margin=margin(3,3,3,3))
}
# Candidate A: compact significance matrix + both cortical effects + detailed VAN.
# Grey = tested, did not survive FDR; fill does not encode magnitude/direction.
region_levels <- as.vector(rbind(paste('Left',c('Thalamus','Caudate','Putamen','Pallidum')),paste('Right',c('Thalamus','Caudate','Putamen','Pallidum'))))
scs <- res %>% filter(!is.na(region)) %>% mutate(structure=paste(hemi,region))
check(nrow(scs)==18L && !anyDuplicated(scs[c('network','structure')]),'Unexpected matrix mapping')
grid <- expand_grid(network=c('AN','SMHN','VAN'),structure=region_levels) %>% left_join(scs %>% select(network,structure,q),by=c('network','structure')) %>% mutate(network=factor(network,levels=c('AN','SMHN','VAN')),structure=factor(structure,levels=rev(region_levels)),sig=!is.na(q))
mat <- ggplot(grid,aes(network,structure)) + geom_tile(aes(fill=sig),colour='white',linewidth=1) + geom_text(data=filter(grid,sig),aes(label=q_lab(q)),colour='white',size=3.1) + scale_fill_manual(values=c('TRUE'=gad_col,'FALSE'='#EEEEEE'),guide='none') + scale_x_discrete(position='top',expand=c(0,0)) + scale_y_discrete(expand=c(0,0)) + labs(title='Cortical network-subcortical connectivity',x=NULL,y=NULL) + theme_minimal(base_size=11,base_family=font) + theme(panel.grid=element_blank(),axis.text.x=element_text(size=10,face='plain'),plot.title=element_text(face='bold',size=13,margin=margin(b=2)))
cr <- res %>% filter(DV %in% c(within_van,an_sn)) %>% mutate(label=factor(label,levels=c('Within-VAN','AN - SN')))
strip <- ggplot(cr,aes(label,1)) +
  geom_tile(fill=gad_col,colour='white',linewidth=1,width=1,height=1) +
  geom_text(aes(label=q_lab(q)),colour='white',size=3.1) +
  scale_x_discrete(position='top',expand=c(0,0)) +
  scale_y_continuous(breaks=NULL,expand=c(0,0)) +
  labs(title='Cortical network-cortical network connectivity',x=NULL,y=NULL) +
  theme_minimal(base_size=11,base_family=font) +
  theme(panel.grid=element_blank(),axis.text.x=element_text(size=10,face='plain'),
        plot.title=element_text(face='bold',size=13,margin=margin(b=2)))
van <- res[res$DV==within_van,]
# Separate bold panel tags from headings, and keep the cortical tiles compact.
header <- function(tag, heading) {
  ggplot() + annotate('text',x=.015,y=.5,label=tag,fontface='bold',size=5.3,hjust=0,family=font) +
    annotate('text',x=.085,y=.5,label=heading,size=4.4,fontface='bold',hjust=0,family=font) +
    coord_cartesian(xlim=c(0,1),ylim=c(0,1),expand=FALSE,clip='off') + theme_void(base_family=font)
}
left <- (mat / strip) + plot_layout(heights=c(4.5,1.25))
# Give the VAN block more width and vertically center its label and anatomy.
van_anatomy <- wrap_plots(plot_spacer(),brain_plots[['VAN']],plot_spacer(),
                         ncol=1,heights=c(.65,3.7,.65))
detail <- wrap_plots(violin(van) + labs(title=NULL,y='Connectivity'),
                     wrap_elements(full=van_anatomy),ncol=2,widths=c(1,1.45))
A <- wrap_plots(header('A',''),header('B','Within-VAN connectivity'),
                wrap_elements(full=left),wrap_elements(full=detail),ncol=2,byrow=TRUE,
                widths=c(1.05,1),heights=c(.30,5))
# Candidate B: all outcomes paired with actual Gordon and aseg anatomy, as in Fig1.
# Preserve within-VAN first, then anatomically group the other panels.
ord <- c(within_van,an_sn,unlist(lapply(c('AN','SMHN','VAN'),function(n) scs$DV[scs$network==n][order(match(scs$structure[scs$network==n],region_levels))])))
check(length(ord)==20L && setequal(ord,res$DV),'Panel order lost outcomes')
res_plot <- res[match(ord,res$DV),]
# Wrap atlas plots separately so their fixed aspect ratios cannot override the
# relative allocation of the three columns. One coronal image is approximately
# the width of ONE cortical view, i.e. half the width of the 2 x 2 cortical block.
panel <- function(r) {
  v <- violin(r)
  p <- wrap_elements(full=brain_plots[[r$network]])
  if(!is.na(r$network2)) return((v | p | wrap_elements(full=brain_plots[[r$network2]])) + plot_layout(widths=c(1.5,1.4,1.4)))
  if(!is.na(r$region)) return((v | p | wrap_elements(full=sub_plots[[paste(r$hemi,r$region)]])) + plot_layout(widths=c(1.5,1.4,.70)))
  (v | p | plot_spacer()) + plot_layout(widths=c(1.5,1.4,.70))
}
# Assign one bold letter to each complete outcome panel, in reading order.
# Tag the wrapped composite (not each anatomical view) for candidate B.
panel_tag <- theme(plot.tag=element_text(face='bold',size=13,hjust=0,vjust=1),
                   plot.tag.position=c(.015,.995))
Bpanels <- lapply(seq_len(nrow(res_plot)),function(k) {
  wrap_elements(full=panel(res_plot[k,])) + labs(tag=LETTERS[k]) + panel_tag
})
B <- wrap_plots(Bpanels,ncol=2)
C <- wrap_plots(lapply(seq_len(nrow(res_plot)),function(k) {
  violin(res_plot[k,]) + labs(tag=LETTERS[k]) + panel_tag
}),ncol=4)
# Stable caption reference for both layouts (same A-T mapping).
write_csv(data.frame(panel=LETTERS[seq_len(nrow(res_plot))],DV=res_plot$DV,
                     connectivity=res_plot$label),file.path(out_dir,'figure1_B_C_panel_key.csv'))
# Cairo embeds fonts and avoids the default PDF device's Unicode conversion issues.
check(capabilities('cairo'),'Cairo support is required for PDF export; check capabilities("cairo").')
save_dual <- function(p,stub,w,h) {
  ggsave(file.path(out_dir,paste0(stub,'.pdf')),p,device=grDevices::cairo_pdf,width=w,height=h,units='in',bg='white')
  ggsave(file.path(out_dir,paste0(stub,'.png')),p,width=w,height=h,units='in',dpi=300,bg='white')
}
save_dual(wrap_plots(c(brain_plots,sub_plots),ncol=4),'atlas_QA',12,8)
save_dual(A,'Figure1_A_hybrid',11.5,5.6)
save_dual(B,'Figure1_B_published_extension',14,24)
save_dual(C,'Figure1_C_violin_grid',12,13)
message('Saved author-review Figure 1 candidates A-C in ',out_dir,'. Previous figures and model cache are unchanged.')
