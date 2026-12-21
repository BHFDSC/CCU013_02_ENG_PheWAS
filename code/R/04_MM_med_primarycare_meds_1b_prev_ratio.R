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


#########


fun_age_sex_prev_bnf_to_index <- function(df, 
                                          df_med_1, 
                                          df_gen_pop, 
                                          all_bnf_bands){

  
  #'description:
  ##function to calculate age and sex standardized prevalence of 
  #BNF6 med adjusted to index population

  #@param df: main analysis, to get age bands per atlascode 
  #@param df_meds_1 (output meds_1 with prev BNF6)
  #@param df_gen_pop : gen_pop age and sex bands
  #@param all_bnf_bands : meds_1y_bands, sex and age bands of BNF6 prescriptions
  
  #'usage:
  #' fun_age_sex_prev_bnf_to_index(data_all_sm, res_med_MM[[x]], gen_pop, meds_1y_bands)
  
  #1:
  #Testing -  n=3 rows
  #df_med_prev <- df_med_1[[1]] %>% slice_head(n = 3)
  df_med_prev <- df_med_1[[1]]
  
  #2:
  #Testing - n=3 rows  
  #prev_bnf_deno_for_ratio_ci <- df_med_1[[2]] %>% slice_head(n = 3) 
  prev_bnf_deno_for_ratio_ci <- df_med_1[[2]]  
  
  #prepare for later
  df_prev <- merge(df_med_prev, prev_bnf_deno_for_ratio_ci[, c('BNFcomp', 'n_indiv')], by=c('BNFcomp'))
  df_prev <- df_prev%>% arrange(desc(prevalence))
  
  #####
  #prepare to calculate standand prev
  
  index_dis <- df_med_prev$index_dis[1]
  list_BNFcomp <- df_med_prev$BNFcomp
  prev_BNFcomp <- df_med_prev$prevalence
  
  print(paste0('Standardised BNF prevalence index disease:', index_dis))
  
  #get age sex bands index dis from main results (n=56M)
  index_dis_res <- df %>% filter(cohort == index_dis)

  df_all_BNFcomp = data.frame()
  
  
  for (bnfcomp in list_BNFcomp){
    

    #get age bands
    index_dis_bands <- index_dis_res %>% dplyr::select(matches("^B[0-9]"))

    #pull age sex bands cooc dis in main res (n = 56m):
    bnf_bands <- all_bnf_bands %>% filter(BNFcomp == bnfcomp)
    
    if (nrow(bnf_bands) < 20){
      
      dummy_bands <- all_bnf_bands %>% filter(BNFcomp == 'dummy_bnfcomp')
      bnf_bands <- merge(dummy_bands, bnf_bands, by = c('age_band_23_01_2020', 'sex'), all.x = TRUE)
      bnf_bands$n_indiv.x <- NULL
      bnf_bands$BNFcomp.x<- NULL
      bnf_bands<- rename(bnf_bands, BNFcomp = BNFcomp.y)
      bnf_bands$n_indiv <- bnf_bands$n_indiv.y
      bnf_bands$n_indiv[is.na(bnf_bands$n_indiv)] <- 0
      bnf_bands$n_indiv.y <-NULL
      bnf_bands$BNFcomp <- bnfcomp
    }
    
    bnf_bands <- bnf_bands %>% arrange(age_band_23_01_2020, sex)
    bnf_bands <- rename(bnf_bands, n_indiv_BNFcomp = n_indiv)

    
    ####

    index_dis_bands_t <- transpose(index_dis_bands)
    index_dis_bands_t$N_index_dis <- index_dis_bands_t$V1
    index_dis_bands_t$V1 <- NULL
    index_dis_bands_t$N_index_dis <- ifelse(index_dis_bands_t$N_index_dis == -100, 5, index_dis_bands_t$N_index_dis)
    
    
    #calculate prevalence cooc_dis in gen pop adjusted to age sex structure of index_dis
    pops <- cbind(bnf_bands, df_gen_pop, index_dis_bands_t)
    pops  <- pops %>% relocate(age_sex_band_23_01_2020)
    pops$age_sex_specific_BNFcomp_in_genpop <- pops$n_indiv_BNFcomp/pops$n_indiv
    
    #create weights index dis 
    pops$N_index_dis_w <- (pops$N_index_dis/sum(pops$N_index_dis,na.rm = TRUE)) 
    
    #stand prev (age and sex specif of BNF6 in gen pop * weight index)
    pops$expected_prev_BNFcomp_index_dis <- pops$age_sex_specific_BNFcomp_in_genpop*pops$N_index_dis_w
    
    
    #stand prev
    age_sex_adjusted_prev_BNFcomp_in_gen_pop <- sum(pops$expected_prev_BNFcomp_index_dis, na.rm = TRUE) * 100
    
    #num and deno for ci
    deno_gen_pop_total<- sum(pops$n_indiv, na.rm = TRUE)
    
    num_BNFcomp_adjusted_index_dis <- (age_sex_adjusted_prev_BNFcomp_in_gen_pop/100) * deno_gen_pop_total
    
    df_res<- data.frame(index_dis, bnfcomp, age_sex_adjusted_prev_BNFcomp_in_gen_pop, num_BNFcomp_adjusted_index_dis, deno_gen_pop_total)
    
    df_all_BNFcomp=rbind(df_all_BNFcomp, df_res)
    
  }
  
  
  #print(df_prev)
  
  #merge for ci ratio
  prev_st_prev <- merge(df_prev, df_all_BNFcomp, by.x = c('index_dis', 'BNFcomp'), by.y = c('index_dis','bnfcomp'))
  prev_st_prev <- prev_st_prev %>% arrange(desc(prevalence))
  
  #calculate prev ratio
  prev_st_prev$prev_ratio <- prev_st_prev$prevalence/prev_st_prev$age_sex_adjusted_prev_BNFcomp_in_gen_pop
  
  prev_st_prev <-prev_ratio_ci_vect(prev_st_prev, 
                                    'prev_ratio', 'n_indiv', 'index_dis_deno', 
                                    'num_BNFcomp_adjusted_index_dis', 'deno_gen_pop_total', 
                                    'ci_left_prev_ratio', 'ci_right_prev_ratio')

  
  #pvalue 
  prev_st_prev$SE <- (log(prev_st_prev$ci_right_prev_ratio) - log(prev_st_prev$ci_left_prev_ratio))/(2*1.96)
  prev_st_prev$Z <- abs(log(prev_st_prev$prev_ratio)/prev_st_prev$SE)  #take positive value of z
  prev_st_prev$P <- exp(-0.717*prev_st_prev$Z - 0.416* (prev_st_prev$Z^2))
  
  
  
  
  #output1: 
  #index_dis, atlascode, prev_ratio
  out_prev_ratio <- data.frame(matrix(nrow = nrow(prev_st_prev), ncol=3))
  colnames(out_prev_ratio) <- c('index_dis', 'BNFcomp', 'prev_ratio')
  
  out_prev_ratio$index_dis <- prev_st_prev[, c('index_dis')]
  out_prev_ratio$BNFcomp <- prev_st_prev[, c('BNFcomp')]
  out_prev_ratio$prev_ratio <- prev_st_prev[, c('prev_ratio')]
  
  #output2: 
  out_ci_left_prev_ratio <- data.frame(matrix(nrow = nrow(prev_st_prev), ncol=3))
  colnames(out_ci_left_prev_ratio) <- c('index_dis', 'BNFcomp', 'ci_left_prev_ratio')
  
  out_ci_left_prev_ratio$index_dis <- prev_st_prev[, c('index_dis')]
  out_ci_left_prev_ratio$BNFcomp <- prev_st_prev[, c('BNFcomp')]
  out_ci_left_prev_ratio$ci_left_prev_ratio <- prev_st_prev[, c('ci_left_prev_ratio')]
  
  #output3: 
  out_ci_right_prev_ratio <- data.frame(matrix(nrow = nrow(prev_st_prev), ncol=3))
  colnames(out_ci_right_prev_ratio) <- c('index_dis', 'BNFcomp', 'ci_right_prev_ratio')
  
  out_ci_right_prev_ratio$index_dis <- prev_st_prev[, c('index_dis')]
  out_ci_right_prev_ratio$BNFcomp <- prev_st_prev[, c('BNFcomp')]
  out_ci_right_prev_ratio$ci_right_prev_ratio <- prev_st_prev[, c('ci_right_prev_ratio')]
  
  
  #output4: 
  out_pvalue_prev_ratio <- data.frame(matrix(nrow = nrow(prev_st_prev), ncol=3))
  colnames(out_pvalue_prev_ratio) <- c('index_dis', 'BNFcomp', 'pvalue_prev_ratio')
  
  out_pvalue_prev_ratio$index_dis <- prev_st_prev[, c('index_dis')]
  out_pvalue_prev_ratio$BNFcomp <- prev_st_prev[, c('BNFcomp')]
  out_pvalue_prev_ratio$pvalue_prev_ratio <- prev_st_prev[, c('P')]
  
  return(list(out_prev_ratio, out_ci_left_prev_ratio, out_ci_right_prev_ratio, out_pvalue_prev_ratio))
  
}


#################################
#only one can be TRUE
meds_phe <- FALSE
meds_cov <- FALSE
meds_cov_hosp <- TRUE
#################################

if(meds_phe){
  
  str_out <- 'phe'


} else if (meds_cov){
  
  str_out <- 'cov'
  
} else if(meds_cov_hosp){
  
  str_out <- 'cov_syndr_t3'
}


res_med_MM <-readRDS(paste0('results/v200/med_May28_', str_out, '.rds'))
print(length(res_med_MM))

meds_1y_bands <- dbGetQuery(con, "SELECT * FROM DB_COLLAB.TABLE_PRIM_CARE_MEDS_COHORT_BANDS_COMP")
meds_1y_bands$n_indiv <- as.numeric(meds_1y_bands$n_indiv)

#this dummy df is to used as template in paragraphs not in all age sex bands
dummy_BNFcomp_bands <- meds_1y_bands %>% filter(BNFcomp=='0901011P0')
dummy_BNFcomp_bands$n_indiv <- 0
dummy_BNFcomp_bands$BNFcomp <- 'dummy_bnfcomp'
meds_1y_bands<-rbind(meds_1y_bands, dummy_BNFcomp_bands)

#count gen pop 
gen_pop <- dbGetQuery(con, "SELECT * FROM DB_COLLAB.TABLE_N_COUNT_GENPOP_STRATAS")
gen_pop <- dplyr::arrange(gen_pop, age_band_23_01_2020, sex)

#pathfile<- 'results/current/counts/atlas_main_September12_counts.csv'
#gen_pop <- fread(file=pathfile)
gen_pop$age_sex_band_23_01_2020 <- paste(gen_pop$age_band_23_01_2020, gen_pop$sex, sep="_")
gen_pop$age_band_23_01_2020 <- NULL
gen_pop$sex <- NULL
gen_pop$n_indiv <- as.numeric(gen_pop$n_indiv)


#main  has age sex bands in gen pop 
#read main results all cohorts - 
#to get deno cov and counts age bands for stand prev
pathfile_cov <- paste0('results/v200/main_May28_cov.csv')
data_cov <- fread(file=pathfile_cov)
data_cov_sm <- data_cov %>% dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))


pathfile_phe <- paste0('results/v200/main_May28_phe.csv')
data_phe <- fread(file=pathfile_phe)
data_phe_sm <- data_phe %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

#cov syndrome phenotypes:
pathfile_phe <- paste0('results/v200/main_May28f_cov_nosev_t1.csv')
data_phe_cov_nosev <- fread(file=pathfile_phe)
data_phe_cov_nosev <- data_phe_cov_nosev  %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))


data_cov_syndrom <- fread('results/v200/main_May28f_cov_syndr_t3.csv')
data_cov_syndrom_sm <- data_cov_syndrom %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))


#combine: 
data_all_sm <- rbind(data_cov_sm, 
                     #data_phe_sm, 
                     #data_cov_nosev_sm #t1 or t2
                     data_cov_syndrom_sm
) 


#################################

cov_cohorts <- c('cohort_01', 'cohort_02', 'cohort_03', 'cohort_04')

sql = ("SELECT distinct(atlascode) from DB_COLLAB.TABLE_PHE_COHORT_COVID_HOSP_HES_T3_FIRST")
df_cov_syndromes <- DBI::dbGetQuery(con, sql)

cov_pheno <- df_cov_syndromes$atlascode
cov_pheno <- cov_pheno[grepl("COV", cov_pheno)]
#################################


unique_bnf_comp  <- dbGetQuery(con, "select distinct(BNFcomp) from DB_COLLAB.TABLE_PRIM_CARE_MEDS_COHORT_FIRST where BNF2 NOT in ('18', '19', '20', '21', '22', '23') ")
n_comp <- nrow(unique_bnf_comp)

########
print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
res_st_prev_med <- mclapply(1:length(res_med_MM), function(x) {fun_age_sex_prev_bnf_to_index(data_all_sm, res_med_MM[[x]], gen_pop, meds_1y_bands)}, mc.cores = 12)
print(paste0("End: ", Sys.Date(), " ", Sys.time() ))
#this output has prev_ratio, ci_left, ci_right
saveRDS(res_st_prev_med, paste0('results/v200/med_May28_st_prev_', str_out, '.rds'))


####################################
#to export results - as example
####################################

results_groups_sorted <- readRDS('results/v200/med_May28_cov_syndr_t3.rds')

#concatenate
all_meds <- data.frame() 

for (i in 1: length(res_st_prev_med)){
  
  SUR <- merge(res_st_prev_med[[i]][[1]][,c('BNFcomp', 'prev_ratio')], results_groups_sorted[[i]][[1]][,c('index_dis_deno', 'BNFcomp', 'prevalence')], by='BNFcomp')
  SUR <- merge(SUR, results_groups_sorted[[i]][[2]][,c('BNFcomp','n_indiv')], by='BNFcomp')
  SUR <- merge(SUR, res_st_prev_med[[i]][[2]], by = 'BNFcomp')
  SUR <- merge(SUR, res_st_prev_med[[i]][[3]][,c('BNFcomp', 'ci_right_prev_ratio')], by = 'BNFcomp')
  SUR <- merge(SUR,  res_st_prev_med[[i]][[4]][, c('BNFcomp', 'pvalue_prev_ratio')], by = 'BNFcomp')
  
  all_meds <- rbind(SUR, all_meds)

}

#prev > 1 : 
all_meds <- all_meds %>% filter(prevalence > 1)

#tidy up and remove columns 
all_meds <- all_meds %>% relocate(index_dis, index_dis_deno, BNFcomp, prevalence,n_indiv, prev_ratio, ci_left_prev_ratio, ci_right_prev_ratio, pvalue_prev_ratio)


cols <- c('n_indiv', 'index_dis_deno')

for (i in cols){
  print(i)
  all_meds <- fun_mask_round(all_meds, i)
}


all_meds$timepoint <- 't3'
all_meds$timepoint_date <- '2021-11-30'


write.csv(all_meds, 'results/v200/export/meds_covsyndr_t3.csv', row.names = FALSE)



################################################################################
#From here: Optional - save, explore, export preliminary or full set of results   
################################################################################


# 
# #combine in one cell related values 
# all_meds$index_dis_BNFcomp <- paste0(all_meds$index_dis, ',', all_meds$BNFcomp)
# all_meds$prev_prev_ratio <- paste0(round(all_meds$prevalence, 4), ',', round(all_meds$prev_ratio, 4))
# all_meds$ci_left_right_prev_ratio <- paste0(round(all_meds$ci_left_prev_ratio, 4), ',', round(all_meds$ci_right_prev_ratio, 4))
# 
# #prepare to export 1000 rows?
# all_meds_min <- all_meds %>% select(index_dis_BNFcomp, prev_prev_ratio, ci_left_right_prev_ratio, pvalue_prev_ratio)
# # 
# all_meds_min_nrows  <- split(all_meds_min, seq(nrow(all_meds_min)) %/% 1000)
# 
# 
# for (i in 1: length(all_meds_min_nrows)){
#   
#   #placeholder rows so all are 1000 rows
#   temp_df <- data.frame(matrix(nrow = 1000 - nrow(all_meds_min_nrows[[i]]), ncol=ncol(all_meds_min_nrows[[i]])))
#   colnames(temp_df) <- colnames(all_meds_min_nrows[[i]])
#   
#   if (nrow(all_meds_min_nrows[[i]] < 1000)){
#     
#     all_meds_min_nrows[[i]] <- rbind(all_meds_min_nrows[[i]], temp_df)
#     
#   }
#   
# }
# 
# 
# 
# #run, then see n rows to go out: 
# set1 <- cbind(all_meds_min_nrows[[1]], all_meds_min_nrows[[2]], all_meds_min_nrows[[3]], 
#               all_meds_min_nrows[[4]], all_meds_min_nrows[[5]], all_meds_min_nrows[[6]], 
#               all_meds_min_nrows[[7]])
# 
# write.csv(all_meds, 'results/v200/export/meds_cov_nosev_t2.csv', row.names = FALSE)

