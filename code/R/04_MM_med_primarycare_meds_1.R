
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

######
# 

#TABLE_PRIM_CARE_MEDS_COHORT has events restriction (1 year)
count_MM_n_med_groups <- function(results_count_df, df_all_cohorts_sm, tablename){
  
  #'description:
  #subquery: gives the population of individuals with a atlascode
  #outer query: counts the number of medication groups in primary_care_meds table per individual
  
  #@param results_count_df 
  #@param df_all_cohorts_sm for deno in cov
  #@param tablename
  
  #'usage:
  #'count_MM_n_med_groups(results_count[[x]], data_all_sm, 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')
  #' 
  
  index_dis <- results_count_df$index_dis[1]
  print(index_dis)
  

  if (meds_cov | meds_cov_hosp){ 
    
    print('in covcohort or cov_pheno')
    
    df_all_cohorts_sm_tmp <- df_all_cohorts_sm %>% filter(cohort == index_dis)
    
    index_dis_deno <- df_all_cohorts_sm_tmp$n_cohort
    
    print(index_dis_deno)
    

  }else if (meds_phe){   
    index_dis_deno <- results_count_df$n_indiv[1]
    
  }
  
  # Get data
  print(paste0("Extracting data for ", index_dis))
  
  if (meds_phe){

    sql = glue_sql("SELECT  {index_dis*} as index_dis, {index_dis_deno*} as index_dis_deno, count(distinct(g.Person_ID_DEID)) as n_indiv, g.BNFcomp 
               from DB_COLLAB.TABLE_PRIM_CARE_MEDS_COHORT_FIRST g
               where g.Person_ID_DEID in 
               (select t2.person_id_deid
                from DB_COLLAB.", tablename, " t2
                INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT s
                ON t2.person_id_deid = s.NHS_NUMBER_DEID
                where atlascode ={index_dis*}
                AND s.SEX IN (1,2) 
                AND s.IMD_quintile not like ('Unknown%')
                AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                GROUP BY t2.person_id_deid, t2.atlascode, s.dob) 
               group by g.BNFcomp", .con = con)
    
    
  } else if (meds_cov){
    
    sql = glue_sql("SELECT  {index_dis*} as index_dis, {index_dis_deno*} as index_dis_deno, count(distinct(g.Person_ID_DEID)) as n_indiv, g.BNFcomp 
               from DB_COLLAB.TABLE_PRIM_CARE_MEDS_COHORT_FIRST g
               where g.Person_ID_DEID in 
               (select d.person_id_deid 
                 FROM DB_COLLAB.", tablename, " d
                 INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT s
                 ON d.person_id_deid = s.NHS_NUMBER_DEID
                 where d.covid_cohort ={index_dis*}
                 AND s.SEX IN (1,2) 
                 AND s.IMD_quintile not like ('Unknown%')
                 AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                 GROUP BY d.person_id_deid, d.covid_cohort, s.dob) 
               group by g.BNFcomp", .con = con)
    
  } else if (meds_cov_hosp){
    
    
    sql = glue_sql("SELECT  {index_dis*} as index_dis, {index_dis_deno*} as index_dis_deno, count(distinct(g.Person_ID_DEID)) as n_indiv, g.BNFcomp 
               from DB_COLLAB.TABLE_PRIM_CARE_MEDS_COHORT_FIRST g
               where g.Person_ID_DEID in 
               (select d.person_id_deid 
                 FROM DB_COLLAB.", tablename, " d
                 INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT s
                 ON d.person_id_deid = s.NHS_NUMBER_DEID
                 where d.atlascode ={index_dis*}
                 AND s.SEX IN (1,2) 
                 AND s.IMD_quintile not like ('Unknown%')
                 AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                 GROUP BY d.person_id_deid, d.atlascode, s.dob) 
               group by g.BNFcomp", .con = con)
    
    
  } 
   
  
  
  
  df <- DBI::dbGetQuery(con, sql)
  
}


#same structure as MM_1

#This function sorts the counts of the function above 
#it does this by index disease
phe_group_sort <- function(count_MM_n_med_groups_out) {
  
  #restrict to medicine chapters - 01 to 17 
  #to select only meds chapters 
  chapt_not_med <- c('18', '19', '20', '21', '22', '23')
  
  count_MM_n_med_groups_out$BNF2 <- substr(count_MM_n_med_groups_out$BNFcomp,1,2)
  
  count_MM_n_med_groups_out <- count_MM_n_med_groups_out %>% filter(!BNF2 %in% chapt_not_med)
  
  count_MM_n_med_groups_out$BNF2 <- NULL 
  
  ####
  
  count_MM_n_med_groups_out$n_indiv<- as.numeric(count_MM_n_med_groups_out$n_indiv)
  count_MM_n_med_groups_out <- count_MM_n_med_groups_out[order(-count_MM_n_med_groups_out$n_indiv),]
  #deno is count_MM_out$N[1] - do outside TRE, complicates pivots here
  count_MM_n_med_groups_out$prevalence <- count_MM_n_med_groups_out$n_indiv/count_MM_n_med_groups_out$index_dis_deno[1] * 100
  
  #count_MM_n_med_groups_sorted <- count_MM_n_med_groups_out[1:100,]
  count_MM_n_med_groups_sorted <- count_MM_n_med_groups_out
  
  # list will have na if there are less than 50 atlascodes (co-occ diseases) available - 
  # exclude these rows with na
  count_MM_n_med_groups_sorted <- count_MM_n_med_groups_sorted[complete.cases(count_MM_n_med_groups_sorted), ]

  
  #restrict to groups with at least 10 indiv for output and to populate ci output
  count_MM_n_med_groups_sorted <- count_MM_n_med_groups_sorted %>% filter(n_indiv >=10)
  

  #for atlascodes with no BNF n > 10
  if (nrow(count_MM_n_med_groups_sorted) == 0 ){
    
    count_MM_n_med_groups_sorted[1,] <- 0
    
    
    count_MM_n_med_groups_sorted$index_dis <- count_MM_n_med_groups_out$index_dis[1]
    count_MM_n_med_groups_sorted$index_dis_deno <- count_MM_n_med_groups_out$index_dis_deno[1]
    count_MM_n_med_groups_sorted$BNFcomp <- 'dummy_bnfcomp'
    count_MM_n_med_groups_sorted$prevalence <-0
    

  }
  
  #df output- num (n BNF) and den (n index dis) for ratio ci
  #df for counts - ci  
  df_n_med_deno_ci <- data.frame(matrix(nrow = nrow(count_MM_n_med_groups_sorted), ncol=4))
  colnames(df_n_med_deno_ci) <- c('index_dis', 'BNFcomp', 'n_indiv', 'index_dis_deno')
  
  #assign values to df for ci ratio
  df_n_med_deno_ci$index_dis_deno <- count_MM_n_med_groups_sorted$index_dis_deno[1]
 
  df_n_med_deno_ci$index_dis <- count_MM_n_med_groups_sorted[, c('index_dis')]
  df_n_med_deno_ci$BNFcomp <- count_MM_n_med_groups_sorted[, c('BNFcomp')]
  df_n_med_deno_ci$n_indiv <- count_MM_n_med_groups_sorted[, c('n_indiv')]
  
  #set to null and return prevalence
  count_MM_n_med_groups_sorted$n_indiv <- NULL
  
  #return(count_MM_n_med_groups_sorted)
  return(list(count_MM_n_med_groups_sorted, df_n_med_deno_ci))
  
  #save info for CI and update pivots below
}



######
#read main results all cohorts - 
#to get deno cov and counts age bands for stand prev
pathfile_cov <- paste0('results/v200/main_May28_cov.csv')
data_cov <- fread(file=pathfile_cov)
data_cov_sm <- data_cov %>% dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

pathfile_phe <- paste0('results/v200/main_May28_phe.csv')
data_phe <- fread(file=pathfile_phe)
data_phe_sm <- data_phe %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

#cov no sev: 
main_res_covnosev <- read.csv('results/v200/main_May28f_cov_nosev_t1.csv')
data_phe_cov_nosev <- main_res_covnosev %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

data_cov_syndrom <- fread('results/v200/main_May28f_cov_syndr_t3.csv')
data_cov_syndrom_sm <- data_cov_syndrom %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

#combine: 
data_all_sm <- rbind(data_cov_sm, 
                     #data_phe, 
                     #data_cov_nosev_sm #t1 or t2 
                     data_cov_syndrom_sm
) 

#################################

cov_cohorts <- c('cohort_01', 'cohort_02', 'cohort_03', 'cohort_04')

sql = ("SELECT distinct(atlascode) from DB_COLLAB.TABLE_PHE_COHORT_COVID_HOSP_HES_T3_FIRST")
df_cov_syndromes <- DBI::dbGetQuery(con, sql)
cov_pheno <- df_cov_syndromes$atlascode
cov_pheno <- cov_pheno[grepl("COVID19", cov_pheno)]
#################################
#only one can be TRUE
meds_phe <- FALSE
meds_cov <- FALSE
meds_cov_hosp <- TRUE

#################################
#for testing 
#res <- count_MM_n_med_groups(results_count[[1]], data_all_sm, 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST')

if(meds_phe){
  
  str_out <- 'phe'
  
  #find index of set to run from this file: 
  results_count <-readRDS(paste0('results/v200/MM_1_dis_May28_', str_out, '.rds'))
  
  #Run all (in small groups - not all in one go - then combine): 
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  res_MM_n_med_groups <- mclapply(phe_rest_results_count, function(x) {count_MM_n_med_groups(results_count[[x]], data_all_sm, 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')}, mc.cores = 4)
  #res_MM_n_med_groups <- lapply(phe_rest_results_count[1:5], function(x) {count_MM_n_med_groups(results_count[[x]], data_all_sm, 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')})
  saveRDS(res_MM_n_med_groups,'results/v200/med_May28_temp_alpha.rds')
  print(paste0("END: ", Sys.Date(), " ", Sys.time() )) 
  
  # combine for dic export:
  # res_MM_n_med_groups <- c(med_May28_1, med_May28_2)
  
  
  
} else if (meds_cov){
  
  str_out <- 'cov'
  
  results_count <-readRDS(paste0('results/v200/MM_1_dis_May28_', str_out, '.rds'))

  #Run all: 
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  #res_MM_n_med_groups <- mclapply(1:length(results_count), function(x) {count_MM_n_med_groups(results_count[[x]])}, mc.cores = 4)
  res_MM_n_med_groups <- lapply(1:length(results_count), function(x) {count_MM_n_med_groups(results_count[[x]], data_all_sm, 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST')})
  
  
} else if(meds_cov_hosp){
  
  str_out <- 'cov_syndr_t3'
  
  results_count <-readRDS(paste0('results/v200/MM_1_dis_May28_', str_out, '.rds'))
  
  #Run all: 
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  #res_MM_n_med_groups <- mclapply(1:length(results_count), function(x) {count_MM_n_med_groups(results_count[[x]])}, mc.cores = 4)
  #res_MM_n_med_groups <- lapply(1:length(results_count), function(x) {count_MM_n_med_groups(results_count[[x]], data_all_sm, 'TABLE_PHE_COHORT_COVID_HOSP_HES_T1_FIRST')})
  
  res_MM_n_med_groups <- lapply(1:length(results_count), function(x) {count_MM_n_med_groups(results_count[[x]], data_all_sm, 'TABLE_PHE_COHORT_COVID_HOSP_HES_T3_FIRST')})
  
  
}

print(str_out) 


#res2 <- phe_group_sort(res)
results_groups_sorted <- lapply(1:length(res_MM_n_med_groups), function(x) (phe_group_sort(res_MM_n_med_groups[[x]])))
saveRDS(results_groups_sorted,paste0('results/v200/med_May28_',str_out, '.rds'))

#View results prev [[1]] and save
results_pivoted <- lapply(1:length(results_groups_sorted), function(x) (pivot_wider(results_groups_sorted[[x]][[1]], names_from = BNFcomp, values_from = prevalence)))
saveRDS(results_pivoted, paste0('results/v200/med_prev_pivoted_May28_', str_out, '.rds'))



################################################################################
#From here: Optional - save, explore, export preliminary or full set of results   
################################################################################

#test: aligned with  results of count_MM_n_med_groups
test_bnf <- dbGetQuery(con, "SELECT u.person_id_deid FROM DB_COLLAB.phedatav4_unrolled_first u
inner join DB_COLLAB.TABLE_PRIM_CARE_MEDS_COHORT b
where u.person_id_deid = b.Person_ID_DEID
and u.atlascode=='XG562'
and b.BNF6 == '130503'
")
########

unique_bnf_groups  <- dbGetQuery(con, "select distinct(BNF6) from DB_COLLAB.TABLE_PRIM_CARE_MEDS_COHORT")
#export unique BNF6 

#########
#frequency counts exported:
count_by_bnfgroup <- dbGetQuery(con,"select BNF6, 
                                   count(distinct(Person_ID_DEID)) as n_indiv
                                   from DB_COLLAB.TABLE_PRIM_CARE_MEDS_COHORT
                                   group by BNF6
                                   order by n_indiv desc")


cols <- c('n_indiv')

count_by_bnfgroup$n_indiv <- as.numeric(count_by_bnfgroup$n_indiv)

for (i in cols){
  count_by_bnfgroup <- fun_mask_round(count_by_bnfgroup, i)
}

write.csv(count_by_bnfgroup, 'results/MM/v4/02November_MM_3_medgroups_BNF6_groups_count_m_r.csv', row.names = FALSE)

