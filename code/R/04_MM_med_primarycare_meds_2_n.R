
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


#in R Studio Server: 
setwd("path/to/atlas")

getwd()


source("00_atlas_functions.R")
#######



count_MM_med_n <- function(results_med_prev, 
                           tablename, 
                           df_all_cohorts_sm ){
  
  #'description:
  # for population in index disease, the number of unique bnf groups from the 
  #top BNF groups with frequency > 1% in that index disease 
  
  #@param input here is count_MM_n_med_groups_sorted, this is the output of med_1 (all groups)
  
  #'usage: count_MM_med_n(results_med_prev[[x]][[1]], 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP', data_all_sm)
  #' 
  #' 
  index_dis <- results_med_prev$index_dis[1]
  
  print(index_dis)
  
  #list_phe_top_BNFcomp <- results_med_prev$BNFcomp
  
  results_med_prev_sm <- results_med_prev %>% filter(prevalence >= 1) 
  
  list_phe_top_BNFcomp <- results_med_prev_sm$BNFcomp
  
  print(length(list_phe_top_BNFcomp))
  
  if (meds_n_phe == TRUE & results_med_prev$BNFcomp[1]!= 'dummy_bnfcomp'){
    
    index_dis_deno <- results_med_prev$index_dis_deno[1]
    
    
    print(paste0("Extracting data for ", index_dis))
    
    #can add ID for testing, exclude when running as id not needed

    sql = glue_sql("SELECT{index_dis*} as index_dis, {index_dis_deno*} as index_dis_deno,  count(distinct(g.BNFcomp)) as n_bnfcomp, count(distinct(g.BNF6)) as n_bnfpar 
               from DB_COLLAB.TABLE_PRIM_CARE_MEDS_COHORT_FIRST g
               where g.BNFcomp in ({list_phe_top_BNFcomp*})
               and g.Person_ID_DEID in 
               (select t2.person_id_deid
                from DB_COLLAB.", tablename, " t2
                INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
                ON t2.person_id_deid = s.NHS_NUMBER_DEID
                where atlascode ={index_dis*}
                AND s.SEX IN (1,2) 
                AND s.IMD_quintile not like ('Unknown%')
                AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                GROUP BY t2.person_id_deid, t2.atlascode, s.dob) 
               group by g.person_id_deid", .con = con)
    
    df <- DBI::dbGetQuery(con, sql)

  
  } else if (meds_n_cov == TRUE & results_med_prev$BNFcomp[1]!= 'dummy_bnfcomp') {
    
    df_all_cohorts_sm_tmp <- df_all_cohorts_sm %>% filter(cohort == index_dis)
    
    index_dis_deno <- df_all_cohorts_sm_tmp$n_cohort
    
    print(index_dis_deno)
    
    
    sql = glue_sql("SELECT {index_dis*} as index_dis, {index_dis_deno*} as index_dis_deno,  count(distinct(g.BNFcomp)) as n_bnfcomp,  count(distinct(g.BNF6)) as n_bnfpar 
               from DB_COLLAB.TABLE_PRIM_CARE_MEDS_COHORT_FIRST g
               where g.BNFcomp in ({list_phe_top_BNFcomp*})
               and g.Person_ID_DEID in 
               (select d.person_id_deid 
                 FROM DB_COLLAB.", tablename, " d
                 INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
                 ON d.person_id_deid = s.NHS_NUMBER_DEID
                 where d.covid_cohort ={index_dis*}
                 AND s.SEX IN (1,2) 
                 AND s.IMD_quintile not like ('Unknown%')
                 AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                 GROUP BY d.person_id_deid, d.covid_cohort, s.dob) 
               group by g.person_id_deid", .con = con)
    
    df <- DBI::dbGetQuery(con, sql)
    
  } else if (meds_n_cov_nosev == TRUE & results_med_prev$BNFcomp[1]!= 'dummy_bnfcomp') {
    
    df_all_cohorts_sm_tmp <- df_all_cohorts_sm %>% filter(cohort == index_dis)
    
    index_dis_deno <- df_all_cohorts_sm_tmp$n_cohort
    
    print(index_dis_deno)
    
    
    sql = glue_sql("SELECT {index_dis*} as index_dis, {index_dis_deno*} as index_dis_deno,  count(distinct(g.BNFcomp)) as n_bnfcomp,  count(distinct(g.BNF6)) as n_bnfpar 
               from DB_COLLAB.TABLE_PRIM_CARE_MEDS_COHORT_FIRST g
               where g.BNFcomp in ({list_phe_top_BNFcomp*})
               and g.Person_ID_DEID in 
               (select d.person_id_deid 
                 FROM DB_COLLAB.", tablename, " d
                 INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
                 ON d.person_id_deid = s.NHS_NUMBER_DEID
                 where d.atlascode ={index_dis*}
                 AND s.SEX IN (1,2) 
                 AND s.IMD_quintile not like ('Unknown%')
                 AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                 GROUP BY d.person_id_deid, d.atlascode, s.dob) 
               group by g.person_id_deid", .con = con)
    
    df <- DBI::dbGetQuery(con, sql)
    
  }else {
    
    print(paste0("not bnf paragraphs in atlascode ", index_dis))
    
    #create dataframe
    df <- data.frame(matrix(nrow = 1, ncol=3))
    colnames(df) <- c('index_dis', 'index_dis_deno', 'n_bnfcomp')
    
    n_indiv_index_dis <- results_med_prev$index_dis_deno[1]
    
    df$index_dis <- index_dis
    df$index_dis_deno <- n_indiv_index_dis
    df$n_bnfcomp <- 0
    
  }
  
  
  return(df)
  
}


med_n_bnfcomp <- function(count_MM_med_n_out) {
  
  #'description:
  #save median, mean, % of deno_index with medication
  #summary of N bnf6 all patients in each index_disease 
  
  #@param count_MM_med_N_out df
  
  #'usage:
  #'med_n_bnfcomp(res_MM_med_n[[x]])
  
  #create dataframe
  df_out <- data.frame(matrix(nrow = 1, ncol=7))
  colnames(df_out) <- c('index_dis', 'index_dis_deno','median_n_bnfpar', 'IQR_n_bnfpar', 
                        'mean_n_bnfpar', 'sd_n_bnfpar','percent_index_pop_top_med')
  
  #add index_dis from input
  df_out$index_dis <-count_MM_med_n_out$index_dis[1]
  
  df_out$index_dis_deno <- count_MM_med_n_out$index_dis_deno[1]
  
  #add % pop with medications only when there are records (nrow > 1, otherwise this indicates)
  
  if (count_MM_med_n_out$n_bnfcomp[1]>0){  

    #median n groups across indiv
    df_out$median_n_bnfpar<- median(as.numeric(count_MM_med_n_out$n_bnfpar))
    # IQR
    df_out$IQR_n_bnfpar <- IQR(as.numeric(count_MM_med_n_out$n_bnfpar))
    
    #mean n diseases across indiv 
    df_out$mean_n_bnfpar<- mean(as.numeric(count_MM_med_n_out$n_bnfpar))
    
    #st n diseases across indiv 
    df_out$sd_n_bnfpar <- sd(as.numeric(count_MM_med_n_out$n_bnfpar))
    
    # n indiv wiht prescriptsion / N index disease 
    df_out$percent_index_pop_top_med <- (nrow(count_MM_med_n_out)/count_MM_med_n_out$index_dis_deno[1])*100
    
    
    #this is where no prescriptions pass filter (there are no prescriptions in this index disease) then set df with 0
  } else if (count_MM_med_n_out$n_bnfcomp[1] == 0){ 
    
    #median n groups across indiv
    df_out$median_n_bnfpar<- 0
    # IQR
    df_out$IQR_n_bnfpar <- 0
    
    #mean n diseases across indiv 
    df_out$mean_n_bnfpar<- 0
    
    #st n diseases across indiv 
    df_out$sd_n_bnfpar <- 0
    
    df_out$percent_index_pop_top_med <- 0
  
    
  }

  return(df_out)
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


#cov syndrome phenotypes: 
pathfile_phe <- paste0('results/v200/main_May28f_cov_nosev_t2.csv')
data_phe_cov_nosev <- fread(file=pathfile_phe)
data_phe_cov_nosev_sm <- data_phe_cov_nosev %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))
#data_all_sm <- rbind(data_all_sm, data_phe_cov_nosev)

data_cov_syndrom <- fread('results/v200/main_May28f_cov_syndr_t3.csv')
data_cov_syndrom_sm <- data_cov_syndrom %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

#combine: 
data_all_sm <- rbind(data_cov_sm, 
                     data_cov_syndrom_sm
) 



#################################

cov_cohorts <- c('cohort_01', 'cohort_02', 'cohort_03', 'cohort_04')


sql = ("SELECT distinct(atlascode) from DB_COLLAB.TABLE_PHE_COHORT_COVID_HOSP_HES_T3_FIRST")
df_cov_syndromes <- DBI::dbGetQuery(con, sql)

cov_pheno <- df_cov_syndromes$atlascode
cov_pheno <- cov_pheno[grepl("COV", cov_pheno)]

#read output from med_1 - has prevalence
#test_med_n <- count_MM_med_n(results_med_prev[[1]][[1]])
#################################
#only one can be TRUE
meds_n_phe <- FALSE
meds_n_cov <- FALSE
meds_n_cov_nosev <- TRUE
#################################



if(meds_n_phe == TRUE){
  
  str_out <- 'phe'
  print(str_out)
  
} else if (meds_n_cov == TRUE){
  
  str_out <- 'cov'
  print(str_out) 
  
}else if (meds_n_cov_nosev == TRUE){
  
  str_out <- 'cov_syndr_t3'
  print(str_out) 

}


results_med_prev <- readRDS(paste0('results/v200/med_May28_', str_out, '.rds'))



if(meds_n_phe == TRUE){
  
  print(str_out)
  
  # results_med_prev <- readRDS(paste0('results/v200/med_May28_', str_out, '.rds'))
  
  #run in small lists, then combine
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  #res_MM_med_n <- mclapply( 1:length(results_med_prev), function(x) {count_MM_med_n(results_med_prev[[x]][[1]])}, mc.cores = 4)
  res_MM_med_n <- lapply(1:length(results_med_prev), function(x) {count_MM_med_n(results_med_prev[[x]][[1]], 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP', data_all_sm)})
  saveRDS(res_MM_med_alpha_3,'results/v200/med_2_n_May28_alpha_3_phe.rds')
  print(paste0("END: ", Sys.Date(), " ", Sys.time() )) 
  
  #res_MM_med_n <- c(res_MM_med_a, res_MM_med_b)
   
  
} else if (meds_n_cov == TRUE){
  
  print(str_out)
  
  # results_med_prev <- readRDS(paste0('results/v200/med_May28_', str_out, '.rds'))
  
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  #res_MM_med_n <- mclapply( 1:length(results_med_prev), function(x) {count_MM_med_n(results_med_prev[[x]][[1]])}, mc.cores = 4)
  res_MM_med_n <- lapply(1:length(results_med_prev), function(x) {count_MM_med_n(results_med_prev[[x]][[1]], 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST', data_all_sm)})
  print(paste0("END: ", Sys.Date(), " ", Sys.time() )) 
  
} else if (meds_n_cov_nosev == TRUE){
  
  print(str_out)
  
  # results_med_prev <- readRDS(paste0('results/v200/med_May28_', str_out, '.rds'))
  
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  #res_MM_med_n <- mclapply( 1:length(results_med_prev), function(x) {count_MM_med_n(results_med_prev[[x]][[1]])}, mc.cores = 4)
  res_MM_med_n <- lapply(1:length(results_med_prev), function(x) {count_MM_med_n(results_med_prev[[x]][[1]], 'TABLE_PHE_COHORT_COVID_HOSP_HES_T3_FIRST', data_all_sm)})
  print(paste0("END: ", Sys.Date(), " ", Sys.time() )) 
  
}


#calculate agregg values (mean, median etc)
results_med_n <- lapply(1:length(res_MM_med_n), function(x) (med_n_bnfcomp(res_MM_med_n[[x]])))
print(paste0("END: ", Sys.Date(), " ", Sys.time() )) 

#export this csv 
output_med_n <- bind_rows(results_med_n)

#output_med_n <- output_med_n %>% filter(index_dis %in% cov_pheno)
output_med_n <- output_med_n %>% filter(index_dis_deno >=10)


output_med_n$timepoint <- 't3'
output_med_n$timepoint_date <- '2021-11-30'

cols <- c('index_dis_deno')

for (i in cols){
  output_med_n <- fun_mask_round(output_med_n, i)
}

output_med_n <- output_med_n %>% arrange(desc(index_dis_deno_m_r))

write.csv(output_med_n, paste0("results/v200/export/med_2_n_May28_", str_out, ".csv"), row.names = FALSE)

