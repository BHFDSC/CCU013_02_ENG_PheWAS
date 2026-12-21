#clear workspace
rm(list=ls())

library("DBI")
library('parallel')
library('survival')
library('data.table')
library('plyr')
library('dplyr')
library('tidyr')
library('glue')


setwd("path/to/atlas")

getwd()

source("00_atlas_functions.R")
source("00_atlas_MM_functions.R")

###############################################
#calculate prevalence and prevalence ratio
#input: output from  MM_cooc_dis_1.R
#and main results to get deno for cov cohorts
#################################################
prev_MM_deno<- function(results_count_df, df_all_cohorts_sm){
  
  
  #'description:
  #calculate prevalence of co-occuring disease in index disease
  
  #@param results_count_df -- output from phe_comorb_sort 
  #@param df_all_cohorts_sm -- sex and age bands from each atlascode and covid cohorts
  
  #'usage:
  #'prev_MM_deno(results_count[[x]], data_all_sm)
  
  
 
  #to observe only a number of co-occurring diseases:
  #select first N rows of the df - sorted by frequency
  #results_count_df <- head(results_count_df, 101)

  index_dis <- results_count_df$index_dis[1]
  print(index_dis)
  
  if (index_dis %in% cov_cohorts){
    
    print('in covcohort')
    
    df_all_cohorts_sm_tmp <- df_all_cohorts_sm %>% filter(cohort == index_dis)
    
    index_dis_deno <- df_all_cohorts_sm_tmp$n_cohort
    
    print(index_dis_deno)
    
  }else if (index_dis %in% cov_pheno){
    
    print('in cov_pheno_hes')
    
    df_all_cohorts_sm_tmp <- df_all_cohorts_sm %>% filter(cohort == index_dis)
    
    index_dis_deno <- df_all_cohorts_sm_tmp$n_cohort
    
    print(index_dis_deno)
    
  } else {
    
    index_dis_deno <- results_count_df$n_indiv[1]
    
  }
 
  results_count_df$n_indiv<- as.numeric(results_count_df$n_indiv)
  results_count_df <- results_count_df[order(-results_count_df$n_indiv),]
  results_count_df$prevalence <- results_count_df$n_indiv/index_dis_deno * 100
  results_count_df <- results_count_df[complete.cases(results_count_df), ]
  
  #df for counts - ci  
  df_n_deno_ci <- data.frame(matrix(nrow = nrow(results_count_df), ncol=4))
  colnames(df_n_deno_ci) <- c('index_dis', 'atlascode', 'n_indiv', 'index_dis_deno')
  
  df_n_deno_ci$index_dis <- results_count_df[, c('index_dis')]
  df_n_deno_ci$atlascode <- results_count_df[, c('atlascode')]
  df_n_deno_ci$n_indiv <- results_count_df[, c('n_indiv')]
  df_n_deno_ci$index_dis_deno <- index_dis_deno
  
  #clean before output 
  results_count_df$n_indiv <- NULL
  
  return(list(results_count_df, df_n_deno_ci))
  
}


fun_age_sex_prev_cooc_dis_to_index_3arg_deno <- function(df, df_MM_prev, df_gen_pop){
  
  
  #'description:
  #calculates
  #function to calculate age and sex standardized prevalence of 
  #coocurring disease adjusted to index population
  #
  #@param df: main analysis, to get age bands per atlascode 
  #@param df_MM_prev (output prev)
  #@param df_gen_pop: gen_pop age and sex bands
  #
  #'usage:
  #' fun_age_sex_prev_cooc_dis_to_index_3arg_deno(data_all_sm, res_prev_MM[[x]], gen_pop)
  #' 
  #' 
  #subset each list prev_cooc[[1]] and info_for_ci[[2]] 
  #excluding XROOT
  #1:
  df_MM_prev_cooc <- df_MM_prev[[1]] %>% filter(atlascode != 'XROOT')
  #Testing -  n=3 rows
  # df_MM_prev_cooc <- df_MM_prev_cooc %>% slice_head(n = 3)
  # #get this for prev_ratio later
  # print(df_MM_prev_cooc)
  
  #2:
  prev_cooc_dis_n_deno_for_ratio_ci <- df_MM_prev[[2]] %>% filter(atlascode != 'XROOT')
  #Testing - n=3 rows  
  # prev_cooc_dis_n_deno_for_ratio_ci <- prev_cooc_dis_n_deno_for_ratio_ci %>% slice_head(n = 3) 
  # print(prev_cooc_dis_n_deno_for_ratio_ci)
  
  #prepare for later
  df_prev <- merge(df_MM_prev_cooc, prev_cooc_dis_n_deno_for_ratio_ci[, c('atlascode', 'n_indiv', 'index_dis_deno')], by=c('atlascode'))
  df_prev <- df_prev%>% arrange(desc(prevalence))
  #####

  #prepare to calculate standand prev using list of index and phe from 1
  #index_dis, list_cooc_dis,

  index_dis <- df_MM_prev_cooc$index_dis[1]
  
  list_cooc_dis <- df_MM_prev_cooc$atlascode
  prev_cooc_dis<- df_MM_prev_cooc$prevalence

  # print(paste0('Standardised prevalence index disease:', index_dis))
  # print('Co-ocurring diseases: ')
  # print(list_cooc_dis)

  #get age sex bands index dis from main results (n=56M)
  index_dis_res <- df %>% filter(cohort == index_dis)

  
  df_all_cooc = data.frame()

  for (cooc_dis in list_cooc_dis){

    #get age bands
    index_dis_bands <- index_dis_res %>% dplyr::select(matches("^B[0-9]"))

    #pull age sex bands cooc dis in main res (n = 56m):
    cooc_dis_res <- df %>% filter(cohort == cooc_dis)
    cooc_dis_bands <- cooc_dis_res %>% dplyr::select(matches("^B[0-9]"))

    
    ####
    #not doing anything but keeping this if input was masked: if -100 set n to 5
    index_dis_bands_t <- transpose(index_dis_bands)
    #index_dis_bands_t$age_sex_band_23_01_2020 <- index_dis_bands_t$V1
    index_dis_bands_t$N_index_dis <- index_dis_bands_t$V1
    index_dis_bands_t$V1 <- NULL
    index_dis_bands_t$N_index_dis <- ifelse(index_dis_bands_t$N_index_dis == -100, 5, index_dis_bands_t$N_index_dis)
  
    
    cooc_dis_bands_t <- transpose(cooc_dis_bands)
    #cooc_dis_bands_t$age_sex_band_23_01_2020 <- cooc_dis_bands_t$V1
    cooc_dis_bands_t$N_cooc_dis <- cooc_dis_bands_t$V1
    cooc_dis_bands_t$V1 <- NULL
    cooc_dis_bands_t$N_cooc_dis <- ifelse(cooc_dis_bands_t$N_cooc_dis == -100, 5, cooc_dis_bands_t$N_cooc_dis)

    #calculate prevalence cooc_dis in gen pop adjusted to age sex structure of index_dis
    #merge
    #cbind for now (add bands names when transpose? index and cooc counts)
    pops <- cbind(cooc_dis_bands_t, df_gen_pop, index_dis_bands_t)
    pops  <- pops %>% relocate(age_sex_band_23_01_2020)
    pops$age_sex_specific_cooc_in_genpop <- pops$N_cooc_dis/pops$n_indiv
    
    #new: !!create weights index dis 
    pops$N_index_dis_w <- (pops$N_index_dis/sum(pops$N_index_dis,na.rm = TRUE)) 

    #stand prev (age and sex specif of cooc in gen pop * weight index)
    pops$expected_prev_cooc_in_index_dis <- pops$age_sex_specific_cooc_in_genpop*pops$N_index_dis_w
    
    #new:
    age_sex_adjusted_prev_cooc_dis_in_gen_pop <- sum(pops$expected_prev_cooc_in_index_dis, na.rm = TRUE) * 100

    #num and deno for ci
    deno_gen_pop_total<- sum(pops$n_indiv, na.rm = TRUE)
    #num_cooc_adjusted_index_dis <-sum(pops$N_cooc_dis * pops$N_index_dis_w, na.rm = TRUE )
    #same method as in main (M): 
    num_cooc_adjusted_index_dis <- (age_sex_adjusted_prev_cooc_dis_in_gen_pop/100) * deno_gen_pop_total
    
    df_res<- data.frame(index_dis, cooc_dis, age_sex_adjusted_prev_cooc_dis_in_gen_pop, num_cooc_adjusted_index_dis, deno_gen_pop_total)

    df_all_cooc=rbind(df_all_cooc, df_res)
    
  }
  
  
  #merge with df_all_cooc and age_sex stand prev and new columns for ci ratio
  prev_st_prev <- merge(df_prev, df_all_cooc, by.x = c('index_dis', 'atlascode'), by.y = c('index_dis','cooc_dis'))
  prev_st_prev <- prev_st_prev %>% arrange(desc(prevalence))
  
  #calculate prev ratio
  prev_st_prev$prev_ratio <- prev_st_prev$prevalence/prev_st_prev$age_sex_adjusted_prev_cooc_dis_in_gen_pop
  
  prev_st_prev <-prev_ratio_ci_vect(prev_st_prev, 
                     'prev_ratio', 'n_indiv', 'index_dis_deno', 
                     'num_cooc_adjusted_index_dis', 'deno_gen_pop_total', 
                     'ci_left_prev_ratio', 'ci_right_prev_ratio')
  

  #pvalue 
  prev_st_prev$SE <- (log(prev_st_prev$ci_right_prev_ratio) - log(prev_st_prev$ci_left_prev_ratio))/(2*1.96)
  prev_st_prev$Z <- abs(log(prev_st_prev$prev_ratio)/prev_st_prev$SE)  
  prev_st_prev$P <- exp(-0.717*prev_st_prev$Z - 0.416* (prev_st_prev$Z^2))
 

  #apply bonf corretion 
  corr_p <- 0.05/(n_dis_nodes*n_dis_nodes)
  prev_st_prev$bonf <- ifelse(prev_st_prev$P < corr_p, 'yes', 'no')
    
  #select only rows with bonf = yes or no
  #prev_st_prev <- prev_st_prev %>% filter(bonf == 'no')  

  #output1: 
  #index_dis, atlascode, prev_ratio
  out_prev_ratio <- data.frame(matrix(nrow = nrow(prev_st_prev), ncol=3))
  colnames(out_prev_ratio) <- c('index_dis', 'atlascode', 'prev_ratio')
  
  out_prev_ratio$index_dis <- prev_st_prev[, c('index_dis')]
  out_prev_ratio$atlascode <- prev_st_prev[, c('atlascode')]
  out_prev_ratio$prev_ratio <- round(prev_st_prev[, c('prev_ratio')], 4)
  
  #output2: 
  out_ci_left_prev_ratio <- data.frame(matrix(nrow = nrow(prev_st_prev), ncol=3))
  colnames(out_ci_left_prev_ratio) <- c('index_dis', 'atlascode', 'ci_left_prev_ratio')
  
  out_ci_left_prev_ratio$index_dis <- prev_st_prev[, c('index_dis')]
  out_ci_left_prev_ratio$atlascode <- prev_st_prev[, c('atlascode')]
  out_ci_left_prev_ratio$ci_left_prev_ratio <- round(prev_st_prev[, c('ci_left_prev_ratio')], 4)
  
  #output3: 
  out_ci_right_prev_ratio <- data.frame(matrix(nrow = nrow(prev_st_prev), ncol=3))
  colnames(out_ci_right_prev_ratio) <- c('index_dis', 'atlascode', 'ci_right_prev_ratio')
  
  out_ci_right_prev_ratio$index_dis <- prev_st_prev[, c('index_dis')]
  out_ci_right_prev_ratio$atlascode <- prev_st_prev[, c('atlascode')]
  out_ci_right_prev_ratio$ci_right_prev_ratio <- round(prev_st_prev[, c('ci_right_prev_ratio')], 4)
  
  #output4: 
  out_pvalue_prev_ratio <- data.frame(matrix(nrow = nrow(prev_st_prev), ncol=3))
  colnames(out_pvalue_prev_ratio) <- c('index_dis', 'atlascode', 'pvalue_prev_ratio')
  
  out_pvalue_prev_ratio$index_dis <- prev_st_prev[, c('index_dis')]
  out_pvalue_prev_ratio$atlascode <- prev_st_prev[, c('atlascode')]
  out_pvalue_prev_ratio$pvalue_prev_ratio <- prev_st_prev[, c('P')]
  
  #output5: 
  out_bonf_prev_ratio <- data.frame(matrix(nrow = nrow(prev_st_prev), ncol=3))
  colnames(out_bonf_prev_ratio) <- c('index_dis', 'atlascode', 'bonf_prev_ratio')
  
  out_bonf_prev_ratio$index_dis <- prev_st_prev[, c('index_dis')]
  out_bonf_prev_ratio$atlascode <- prev_st_prev[, c('atlascode')]
  out_bonf_prev_ratio$bonf_prev_ratio <- prev_st_prev[, c('bonf')]
  
  return(list(out_prev_ratio, out_ci_left_prev_ratio, out_ci_right_prev_ratio, out_pvalue_prev_ratio, out_bonf_prev_ratio))
  
  
}


######
#severity cohort as named in the events table
cov_cohorts <- c('cohort_01', 'cohort_02', 'cohort_03', 'cohort_04')
#standalone covid phenotypes as name in its respective events table
cov_pheno <- c('')
#test query covid: to run a as index in t3
sql = ("SELECT distinct(atlascode) from DB_COLLAB.TABLE_PHE_COHORT_COVID_HOSP_HES_T3_FIRST")
df_cov_syndromes <- DBI::dbGetQuery(con, sql)

cov_pheno <- df_cov_syndromes$atlascode

#RUN ONLY new phenotypes - for phenotypes post t0 existing in t0, TEST  denominators in stand_prev fun  
cov_pheno <- cov_pheno[grepl("COV", cov_pheno)]


############
#read main results all cohorts - 
#to get deno cov and counts age bands for stand prev
pathfile_cov <- paste0('results/v200/main_May28_cov.csv')
data_cov <- fread(file=pathfile_cov)
data_cov_sm <- data_cov %>% dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

pathfile_phe <- paste0('results/v200/main_May28_phe.csv')
data_phe <- fread(file=pathfile_phe)
data_phe_sm <- data_phe %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

#cov_nosev:
data_cov_nosev <- fread('results/v200/main_May28f_cov_nosev_t1.csv')
data_cov_nosev_sm <- data_cov_nosev %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

data_cov_syndrom <- fread('results/v200/main_May28f_cov_syndr_t3.csv')
data_cov_syndrom_sm <- data_cov_syndrom %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

#select one for t0, or t1,t2 or t3 - to get right denominator
#should have only one t* so each index is only once in this df: this is used to get the denominator and t is not used, only index disease
data_all_sm <- rbind(data_cov_sm, 
                     data_phe_sm, 
                     #data_cov_nosev_sm #t1 or t2
                     data_cov_syndrom_sm
                     ) #for running t3

########

#define n nodes
nodes <- get_nodes_atlascodes_from_table('TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')
n_dis_nodes <- length(nodes)   
  
#################################
#only one can be TRUE
MM_phe <- FALSE
MM_cov_cohorts <- FALSE
MM_cov_hosp <- TRUE


#read - needs to read output from  MM_cooc_dis_1.R, now with cov or phe
#################################
if(MM_phe){
  
  str_out <- 'phe'

  } else if (MM_cov_cohorts){
  
  str_out <- 'cov'
    
  } else if (MM_cov_hosp){
    
    str_out <- 'cov_syndr_t3'
} 

print(str_out) 

results_count <-readRDS(paste0('results/v200/MM_1_dis_May28_', str_out, '.rds'))


#read results counts and calculate prevalence 

print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
res_prev_MM <- lapply(1:length(results_count), function(x) {prev_MM_deno(results_count[[x]], data_all_sm)})
saveRDS(res_prev_MM, paste0('results/v200/MM_1_dis_prev_May28_long_allassoc_', str_out, '.rds'))
#see below to update this to retain only atlascodes with prev ratio that survived bonf correction below- to align outputs


##############################
#calculate prev_ratio
##############################
#read 
#main res with age bands - phe and cov (done above)

#count gen pop 
gen_pop <- dbGetQuery(con, "SELECT * FROM DB_COLLAB.TABLE_N_COUNT_GENPOP_STRATAS")
gen_pop <- dplyr::arrange(gen_pop, age_band_23_01_2020, sex)
gen_pop$age_sex_band_23_01_2020 <- paste(gen_pop$age_band_23_01_2020, gen_pop$sex, sep="_")
gen_pop$n_indiv <- as.numeric(gen_pop$n_indiv)
gen_pop$age_band_23_01_2020 <- NULL
gen_pop$sex <- NULL

#calculate age-sex stand prevalence in co-occurring diseases
print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
res_st_prev_MM <- mclapply(1:length(res_prev_MM), function(x) {fun_age_sex_prev_cooc_dis_to_index_3arg_deno(data_all_sm, res_prev_MM[[x]], gen_pop)}, mc.cores = 8)
print(paste0("End: ", Sys.Date(), " ", Sys.time() ))

#save as input of MM_diff
saveRDS(res_st_prev_MM, paste0('results/v200/MM_1_dis_bonf_May28_allassoc_', str_out,'.rds'))


################################  
 
prev_MM_bonf <- function(df_res_st_prev_MM, df_res_prev_MM){
  
  #'description:
  # function to subset from cooc prevalence results the rows (atlascodes) that survived bonf in ratio - to align all exports with only these

  
  #@param: df_res_st_prev_MM: output of the stand prev function and df there (already filtered)
  #@param: df_res_prev_MM: prev cooc result with long list 
  
  #'usage:
  #' prev_MM_bonf(res_st_prev_MM[[x]][[1]], res_prev_MM[[x]][[1]])
  #' 
  
  bonf_res_prev_MM <- merge(df_res_st_prev_MM[,c('index_dis', 'atlascode')], df_res_prev_MM[,c('atlascode', 'prevalence')], by = 'atlascode')
  
  #order like prev_ratio to prepare for code to export
  indx_bonf_res_prev_MM  <- match(df_res_st_prev_MM$atlascode, bonf_res_prev_MM$atlascode)
  
  #apply index
  bonf_res_prev_MM <- bonf_res_prev_MM[indx_bonf_res_prev_MM, ]
  
  return(bonf_res_prev_MM)
}

#filter prev results to retain only atlascodes that survived mult comp correction (ratio)
res_prev_MM_bonf <- lapply(1:length(res_st_prev_MM), function(x) prev_MM_bonf(res_st_prev_MM[[x]][[1]], res_prev_MM[[x]][[1]]))
saveRDS(res_prev_MM_bonf, paste0('results/v200/MM_1_dis_prev_May28_assoc_', str_out, '.rds'))



################################################################################
#From here: Optional - save, explore, export preliminary or full set of results   
################################################################################


################################################################################
#Outline of the most recent system for exporting results: 
################################################################################

#concatenate
all_MM_long <- data.frame() 

for (i in 1: length(res_st_prev_MM)){
  
  
  #comb results ratio
  res_st_prev_MM_allcols <- cbind(res_st_prev_MM[[i]][[1]],
                                  res_st_prev_MM[[i]][[2]]$ci_left_prev_ratio, 
                                  res_st_prev_MM[[i]][[3]]$ci_right_prev_ratio,
                                  res_st_prev_MM[[i]][[4]]$pvalue_prev_ratio, 
                                  res_st_prev_MM[[i]][[5]]$bonf_prev_ratio)

  colnames(res_st_prev_MM_allcols) <- c('index_dis', 'atlascode', 'prev_ratio', 'ci_left_prev_ratio', 'ci_right_prev_ratio', 'pvalue_prev_ratio', 'bonf_prev_ratio')

  #combine results prev
  res_prev_MM_allcols <- cbind(res_prev_MM[[i]][[1]], 
                               res_prev_MM[[i]][[2]]$n_indiv)
  

  colnames(res_prev_MM_allcols) <- c('index_dis', 'atlascode', 'prevalence', 'n_indiv')
  
  res_prev_MM_allcols$index_dis <- NULL
  

  all_mm_phe <- merge(res_prev_MM_allcols, 
                      res_st_prev_MM_allcols, by = 'atlascode')
  

  all_MM_long <- rbind(all_mm_phe, all_MM_long)
  
}


all_MM_long <- all_MM_long %>% filter(index_dis != atlascode)

all_MM_long <- all_MM_long %>% filter(index_dis %in% cov_pheno)

all_MM_long <- all_MM_long %>% filter(n_indiv >= 10)

all_MM_long$timepoint <- 't3'
temp_df  <- all_MM_long %>% filter(index_dis == 'XPOSTCOV')

saveRDS(all_MM_long, paste0('results/v200/MM_1_May28_bonf_allresults_long_allassoc_', str_out, '.rds'))



mm_all <- readRDS('results/v200/MM_1_May28_bonf_allresults_long_allassoc_cov_syndr_t3XPOSTCOV.rds')

cols <- c('n_indiv')

for (i in cols){
  print(i)
  mm_all <- fun_mask_round(mm_all, i)
}

#saveRDS(mm_all, paste0('results/v200/MM_1_May28_bonf_allresults_long_noassoc_phe_cov_rounded.rds'))
write.csv(mm_all, paste0('results/v200/export/MM_1_May28_export_allassoc', str_out,'.csv'), row.names = FALSE)


################

library(dplyr)
library(purrr)
library(readr)

#save in 10 files: 
df_list <- mm_all %>% 
  mutate(group_id = ntile(row_number(), 10)) %>% 
  group_split(group_id, .keep = FALSE)

# Loop through the list and save each as a CSV
iwalk(df_list, ~ write_csv(.x, paste0('results/v200/export/MM_1_May28_export_allassoc', str_out, .y, ".csv")))

#select cov cohort to export - separately: 
cov_cohort <- c('cohort_01', 'cohort_02', 'cohort_03', 'cohort_04')

mm_cov_exp <- mm_all %>% filter(index_dis %in% cov_cohort) %>% arrange(index_dis, desc(prevalence)) %>% relocate(index_dis, atlascode, n_indiv_m_r)
write.csv(mm_cov_exp, 'results/v200/export/MM_1_noassoc_cov.csv', row.names = FALSE)
