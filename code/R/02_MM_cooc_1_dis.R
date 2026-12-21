
#clear workspace
rm(list=ls())

library("DBI")
library('parallel')
library('survival')
library('data.table')
library('dplyr')
library('tidyr')

setwd("path/to/atlas")

getwd()

source("00_atlas_MM_functions.R")

########
#functions used here:
#count_MM
#phe_comorb_sort

##############

#Call functions:

#find atlascodes as index disease: 
##atlascodes with N > 10 using results main analysis - 
##most recent results of atlas_main.R
main_res <- read.csv("results/v200/main_May28_phe.csv")
main_res <- read.csv('results/v200/main_May28f_cov_syndr_t3.csv')

main_res_n10 <- main_res %>% filter(n_cohort>=10)

#subset atlascodes from event table and n > 10
phenotypes_nodes_dis <- get_nodes_atlascodes_from_table('TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')
phenotypes_run <- phenotypes_nodes_dis[phenotypes_nodes_dis %in% main_res_n10$cohort]
 
#severity cohort as named in the events table
cov_cohorts <- c('cohort_01', 'cohort_02', 'cohort_03', 'cohort_04')

#standalone covid phenotypes as name in its respective events table -for index in t1 and t2
cov_pheno <- c('XCOVID19')

#test query covid: to run a as index in t3
sql = ("SELECT distinct(atlascode) from DB_COLLAB.TABLE_PHE_COHORT_COVID_HOSP_HES_T3_FIRST")
df_cov_syndromes <- DBI::dbGetQuery(con, sql)

cov_pheno <- df_cov_syndromes$atlascode


#################################
#only one can be TRUE
MM_phe <- FALSE
MM_cov_cohorts <- FALSE
MM_cov_hosp <- TRUE
#################################


if(MM_phe){
  
  str_out <- 'phe'
  
  print(str_out)
  
  #run in steps - easier to save - set in two parts and then concatenate - v200 May28 run it in smaller sets 
  phenotypes_run_first <-phenotypes_run[1:(round(length(phenotypes_run)/2)-2)]
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  res_MM_ma_first <- mclapply(phenotypes_run_first, function(i) {count_MM(i, 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')}, mc.cores = 8)
  #res_MM_ma_first <- lapply(phenotypes_run_first, function(i) {count_MM(i, 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')})
  print(paste0("END: ", Sys.Date(), " ", Sys.time() ))
  saveRDS(res_MM_ma_first, paste0('results/v200/MM_1_dis_May28_first_', str_out, '.rds'))

 
  phenotypes_run_second <-phenotypes_run[((length(phenotypes_run_first)+1):length(phenotypes_run))]
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  res_MM_ma_second <- mclapply(phenotypes_run_eight, function(i) {count_MM(i, 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')}, mc.cores = 8)
  #res_MM_ma_second <- lapply(phenotypes_run_first, function(i) {count_MM(i, 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')})
  print(paste0("END: ", Sys.Date(), " ", Sys.time() ))
  saveRDS(res_MM_ma_second, paste0('results/v200/MM_1_dis_May28_second_', str_out, '.rds'))
  
  #contatenate separate sets
  res_MM_ma <- c(res_MM_ma_first, res_MM_ma_second)

  
} else if(MM_cov_cohorts){
  
  str_out <- 'cov'
  
  print(str_out)
  
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  res_MM_ma <- mclapply(cov_cohorts, function(i) {count_MM(i, 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST')}, mc.cores = 2)
  #res_MM_ma <- lapply(cov_cohorts, function(i) {count_MM(i, 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST')})
  print(paste0("END: ", Sys.Date(), " ", Sys.time() ))
 

} else if(MM_cov_hosp){
  

  #t3: rare covid inflamm phenotypes
  str_out <- 'cov_syndr_t3'
  print(str_out)
  
  
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  #res_MM_ma <- mclapply(cov_pheno, function(i) {count_MM(i, 'phe_cohort_covid_hosp_hes')}, mc.cores = 2)
  res_MM_ma <- mclapply(cov_pheno, function(i) {count_MM(i, 'TABLE_PHE_COHORT_COVID_HOSP_HES_T3_FIRST')},  mc.cores = 2)
  print(paste0("END: ", Sys.Date(), " ", Sys.time() ))
  
  
}

#save long list for phe and cov
saveRDS(res_MM_ma, paste0('results/v200/MM_1_dis_May28_long_', str_out, '.rds'))

#sort - per index disease 
results <- lapply(1:length(res_MM_ma), function(x) (phe_comorb_sort(res_MM_ma[[x]])))
saveRDS(results, paste0('results/v200/MM_1_dis_May28_', str_out, '.rds'))
#file is used as input in script MM_2 
#################################################################################