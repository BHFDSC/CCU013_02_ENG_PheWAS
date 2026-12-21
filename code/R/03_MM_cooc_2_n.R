#clear workspace
rm(list=ls())

#library('collapse')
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
source("05b_outputs_functions_lists.R")


MM_time_diff <- function(results_count, 
                         tablename){
  
  
  #'description:
  #Function to calculate the interval duration between index and cooc in each index disease population 
  
  #@param results_count - output of MM_1
  
  #'usage:
  #' MM_time_diff(res_st_prev_MM[[x]][[1]],'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')
  #' 
  
  ######
  ##adding component to look at timeline of co-occ and index 
  p <- results_count$index_dis[1]
  
  #print(p)
  #list is sorted by freq
  length_long_tail<-length(results_count$atlascode)
  #print(length_long_tail)
  
  #run all:
  list_phe <- results_count$atlascode
  # most frequent, to run only n:
  #list_phe <- results_count$atlascode[1:101]

  
  if(MM_n_phe){
    
    
    #sql query here
    print(paste0("Extracting data for ", p))
    
    sql = glue_sql("SELECT  {p*} as index_dis, t1.atlascode, t1.person_id_deid, t1.date
             from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t1, 
            DB_COLLAB.TABLE_LKP_TMP_PHEV200_PHEDICT_SPE t3
             where t1.atlascode = t3.atlascode 
             and t1.atlascode in ({list_phe*})
             and t1.person_id_deid in 
             (select t2.person_id_deid
                from DB_COLLAB.", tablename, " t2
                INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
                ON t2.person_id_deid = s.NHS_NUMBER_DEID
                where atlascode ={p*}
                AND s.SEX IN (1,2) 
                AND s.IMD_quintile not like ('Unknown%')
                AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                GROUP BY t2.person_id_deid, t2.atlascode, s.dob) 
             group by t1.person_id_deid, t1.date, t1.atlascode", .con = con)
    
    
    df <- DBI::dbGetQuery(con, sql)
    #to find index_dis data per individual 
   
    df_index_dis_dates <- df %>% filter(atlascode==p)
    #print(nrow(df_index_dis_dates))
  

  }else if (MM_n_cov_cohorts){
    
    #query 1 covid table - get dates from covid index
    sql_cov_index =  glue_sql("SELECT  {p*} as index_dis, t2.person_id_deid, t2.earliest_most_severe
              from DB_COLLAB.", tablename, " t2
              INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
              ON t2.person_id_deid = s.NHS_NUMBER_DEID
              where t2.covid_cohort ={p*}
              AND s.SEX IN (1,2) 
              AND s.IMD_quintile not like ('Unknown%')
              AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100", .con = con)
    
    df_index_dis_dates <- DBI::dbGetQuery(con, sql_cov_index)
    
    #rearrange and edit for consistency:
    df_index_dis_dates <-  dplyr::rename(df_index_dis_dates, date=earliest_most_severe)
    df_index_dis_dates$atlascode <- ''
    df_index_dis_dates <- df_index_dis_dates %>% relocate(index_dis, atlascode, person_id_deid, date)
    
    #query 2 from standard atlascode table to get dates for atlascodes to substract:
    sql = glue_sql("SELECT  {p*} as index_dis, t1.atlascode, t1.person_id_deid, t1.date
            from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t1, 
           DB_COLLAB.TABLE_LKP_TMP_PHEV200_PHEDICT_SPE t3
            where t1.atlascode = t3.atlascode 
            and t1.atlascode in ({list_phe*})
            and t1.person_id_deid in 
            (select t2.person_id_deid
               from DB_COLLAB.", tablename, " t2
               INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
               ON t2.person_id_deid = s.NHS_NUMBER_DEID
               where t2.covid_cohort ={p*}
               AND s.SEX IN (1,2) 
               AND s.IMD_quintile not like ('Unknown%')
               AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
               GROUP BY t2.person_id_deid, t2.covid_cohort, s.dob) 
            group by t1.person_id_deid, t1.date, t1.atlascode", .con = con)
    
    
    df <- DBI::dbGetQuery(con, sql)
    
    df <- rbind(df_index_dis_dates, df)
    
  }
  
  #for all cooc
  all_cooc_t <- data.frame(matrix(nrow = 0, ncol=15))
  colnames(all_cooc_t) <- c('index_dis', 
                            'cooc', 
                            'n_index_cooc',
                            'mean_interval_cooc_to_index',
                            'sd_interval_cooc_to_index',
                            'median_interval_cooc_to_index', 
                            'IQR_interval_cooc_to_index', 
                            'prop_cooc_first', 
                            'mean_interval_index_to_cooc', 
                            'sd_interval_index_to_cooc', 
                            'median_interval_index_to_cooc', 
                            'Q1_interval_index_to_cooc',
                            'Q3_interval_index_to_cooc',
                            'prop_index_first', 
                            'prop_index_cooc_simult')

  
  for (c in list_phe){
    
    df_p_dates <- df %>% filter(atlascode==c)
    
    
    df_pair <- merge(df_index_dis_dates[, c('index_dis', 'person_id_deid', 'date')], 
                     df_p_dates[,c('person_id_deid', 'atlascode', 'date')], 
                     by = 'person_id_deid', 
                     all.y = TRUE, 
                     suffixes = c('index', 'cooc'))
    
    
    #differences in dates: to use below
    df_pair$index_minus_cooc <- (as.Date(df_pair$dateindex)) - (as.Date(df_pair$datecooc))
    
    #differences in dates: other way around to test
    df_pair$cooc_minus_index <- (as.Date(df_pair$datecooc)) - (as.Date(df_pair$dateindex)) 
    

    #temp df 
    temp_df <- data.frame(matrix(nrow = 1, ncol = 15))
    colnames(temp_df) <- colnames(all_cooc_t)
    
    temp_df$index_dis <- p
    temp_df$cooc <- c
    
    #n patients with index_cooc (to used as deno below)
    n_index_cooc <- length(unique(df_pair$person_id_deid))
    
    #save N indiv in cooc
    temp_df$n_index_cooc <- n_index_cooc 
    
    temp_df$mean_interval_cooc_to_index <- as.numeric(mean(df_pair$index_minus_cooc, na.rm=TRUE))/365.4
    temp_df$sd_interval_cooc_to_index <- as.numeric(sd(df_pair$index_minus_cooc, na.rm = TRUE))/365.4
    
    temp_df$median_interval_cooc_to_index <- as.numeric(median(df_pair$index_minus_cooc, na.rm = TRUE))/365.4
    temp_df$IQR_interval_cooc_to_index <- as.numeric(IQR(df_pair$index_minus_cooc, na.rm = TRUE))/365.4
    
    #count N patients in cohort with index_minus_diff > 0 (atlascode before index)
    df_pos_index_minus_cooc <- df_pair %>% filter(index_minus_cooc > 0)
    n_positive <- length(unique(df_pos_index_minus_cooc$person_id_deid))
    
    #calculate it as proportion from cohort  - need denominator 
    temp_df$prop_cooc_first <- (n_positive / n_index_cooc) * 100 
    
    ##############################
    #adding the reverse to test: 
    #############################
    
    temp_df$mean_interval_index_to_cooc <- as.numeric(mean(df_pair$cooc_minus_index))/365.4
    temp_df$sd_interval_index_to_cooc <- as.numeric(sd(df_pair$cooc_minus_index))/365.4
    
    temp_df$median_interval_index_to_cooc <- as.numeric(median(df_pair$cooc_minus_index))/365.4
    #temp_df$IQR_interval_index_to_cooc <- as.numeric(IQR(df_pair$cooc_minus_index, na.rm = TRUE))/365.4
    temp_df$Q1_interval_index_to_cooc <- as.numeric(quantile(df_pair$cooc_minus_index, na.rm = TRUE, probs = c(0.25)))/365.4
    temp_df$Q3_interval_index_to_cooc <- as.numeric(quantile(df_pair$cooc_minus_index, na.rm = TRUE, probs = c(0.75)))/365.4
    
    
    #count N patients in cohort with index_minus_diff > 0 (atlascode before index)
    df_pos_cooc_minus_index <- df_pair %>% filter(cooc_minus_index > 0)
    n_positive_cooc <- length(unique(df_pos_cooc_minus_index$person_id_deid))
    
    #calculate it as proportion from cohort  - need denominator 
    temp_df$prop_index_first <- (n_positive_cooc / n_index_cooc) * 100 
    
    
    ############################################################################
    #represnet when index and cooc are recorded at the same time: 
    ############################################################################
    
    #count N patients in cohort with index_minus_diff > 0 (atlascode before index)
    df_zero_cooc_minus_index <- df_pair %>% filter(cooc_minus_index == 0)
    n_simult_cooc_index <- length(unique(df_zero_cooc_minus_index$person_id_deid))
    
    #calculate it as proportion from cohort  - need denominator 
    temp_df$prop_index_cooc_simult <- (n_simult_cooc_index / n_index_cooc) * 100 
    
    all_cooc_t <- rbind(all_cooc_t, temp_df)

  
  }
  
  #subset to export: 
  all_cooc_t <- all_cooc_t %>% select(index_dis, cooc, prop_cooc_first, prop_index_cooc_simult,  prop_index_first,
                                      median_interval_index_to_cooc, 
                                      Q1_interval_index_to_cooc, Q3_interval_index_to_cooc)
  
  
  all_cooc_t$prop_cooc_first <- round(all_cooc_t$prop_cooc_first, 2)
  all_cooc_t$prop_index_cooc_simult <- round(all_cooc_t$prop_index_cooc_simult, 2)
  all_cooc_t$prop_index_first <- round(all_cooc_t$prop_index_first, 2)
  all_cooc_t$median_interval_index_to_cooc <- round(all_cooc_t$median_interval_index_to_cooc, 2)
  all_cooc_t$Q1_interval_index_to_cooc <- round(all_cooc_t$Q1_interval_index_to_cooc, 2)
  all_cooc_t$Q3_interval_index_to_cooc <- round(all_cooc_t$Q3_interval_index_to_cooc, 2)
  
  
  return(all_cooc_t)
  
}



######
#count_MM_n gives counts in 1 row per indiv
#phe_n_dis calculates aggregated saved as outputs, then requested to export
######

count_MM_n <- function(results_count, 
                       tablename, 
                       df_all_cohorts_sm){
  
  #'description:
  ##function to identify number of diseases per individual
  #count_MM_n subquery: gives the population of patients with a atlascode (disease)
  #outer query: counts the number of diseases for every individual (including the index disease) restricting to topp 100 most frequent diseases
  #restricting to the input with bonf correction - (MM_1 saves long tail)
  #unrolled_first already has events restriction 
  #t1.person_id_deid, removed from select
  
  #@param results_count - output from MM_1
  
  #'usage:
  #'count_MM_n(res_prev_MM[[1]], 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP', data_all_sm)
  
  p <- results_count$index_dis[1]
  
  
  print(p)
  
  #list is sorted by freq - but adding this anyway
  results_count <- arrange(results_count, desc(prevalence))
  
  
  if (str_out == 'cov'){
    
    length_long_tail_bonf<- length(results_count$atlascode)
    
    
  } else {
    
    length_long_tail_bonf<- (length(results_count$atlascode) - 1)
  }

  
  #if there are cooc dis:
  if (length_long_tail_bonf > 0){
    
    # most frequent
    list_phe <- results_count$atlascode[1:100]
    
    
  }else{
    
    #index -run as test and to see the diseases in these results for completeness
    list_phe <- results_count$atlascode[1]
    
  }
  
  #deno index dis: 
  df_all_cohorts_sm_tmp <- df_all_cohorts_sm %>% filter(cohort == p)
  index_dis_deno <- df_all_cohorts_sm_tmp$n_cohort
  print(index_dis_deno)
  

  if(MM_n_phe){
  # Get data
  print(paste0("Extracting data for ", p))
  
  sql = glue_sql("SELECT  {p*} as index_dis, {index_dis_deno*} as index_dis_deno, {length_long_tail_bonf*} as length_long_tail_bonf, count(distinct(t1.atlascode)) as n_dis, count(distinct(t3.speciality)) as n_spe 
             from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t1, 
             DB_COLLAB.TABLE_LKP_TMP_PHEV200_PHEDICT_ORG_SPE t3
             where t1.atlascode = t3.atlascode 
             and t3.f_disease_node = 1
             and t3.type = 1
             and t1.atlascode in ({list_phe*})
             and t1.person_id_deid in 
             (select t2.person_id_deid
                from DB_COLLAB.", tablename, " t2
                INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT s
                ON t2.person_id_deid = s.NHS_NUMBER_DEID
                where atlascode ={p*}
                AND s.SEX IN (1,2) 
                AND s.IMD_quintile not like ('Unknown%')
                AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                GROUP BY t2.person_id_deid, t2.atlascode, s.dob) 
             group by t1.person_id_deid", .con = con)
    
  }else if (MM_n_cov_cohorts){
    sql = glue_sql("SELECT  {p*} as index_dis, {index_dis_deno*} as index_dis_deno, {length_long_tail_bonf*} as length_long_tail_bonf, count(distinct(t1.atlascode)) as n_dis, count(distinct(t3.speciality)) as n_spe 
             from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t1, 
             DB_COLLAB.TABLE_LKP_TMP_PHEV200_PHEDICT_ORG_SPE t3
             where t1.atlascode = t3.atlascode 
             and t3.f_disease_node = 1
             and t3.type = 1
             and t1.atlascode in ({list_phe*})
             and t1.person_id_deid in 
             (select d.person_id_deid 
                 FROM DB_COLLAB.", tablename, " d
                 INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT s
                 ON d.person_id_deid = s.NHS_NUMBER_DEID
                 where d.covid_cohort ={p*}
                 AND s.SEX IN (1,2) 
                 AND s.IMD_quintile not like ('Unknown%')
                 AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                 GROUP BY d.person_id_deid, d.covid_cohort, s.dob)
             group by t1.person_id_deid", .con = con)
 
  }else if(MM_n_cov_hosp){
    
    
    sql = glue_sql("SELECT  {p*} as index_dis, {index_dis_deno*} as index_dis_deno, {length_long_tail_bonf*} as length_long_tail_bonf, count(distinct(t1.atlascode)) as n_dis, count(distinct(t3.speciality)) as n_spe 
             from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t1, 
             DB_COLLAB.TABLE_LKP_TMP_PHEV200_PHEDICT_ORG_SPE t3
             where t1.atlascode = t3.atlascode 
             and t3.f_disease_node = 1
             and t3.type = 1
             and t1.atlascode in ({list_phe*})
             and t1.person_id_deid in 
             (select d.person_id_deid 
                 FROM DB_COLLAB.", tablename, " d
                 INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT s
                 ON d.person_id_deid = s.NHS_NUMBER_DEID
                 where d.atlascode ={p*}
                 AND s.SEX IN (1,2) 
                 AND s.IMD_quintile not like ('Unknown%')
                 AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                 GROUP BY d.person_id_deid, d.atlascode, s.dob)
             group by t1.person_id_deid", .con = con)
    
     
  }
  
  df <- DBI::dbGetQuery(con, sql)
  
}


#summary of N dis and N spec across all individuals in each index_disease
phe_n_dis <- function(count_MM_n_out) {
  
  #'description:
  ##summary of N dis and N spec across all individuals in each index_disease
  #@param count_MM_n_out
  
  #'usage:
  #'phe_n_dis(res_MM_n_per[[x]])
  
  #create dataframe
  df_out <- data.frame(matrix(nrow = 1, ncol=11))
  colnames(df_out) <- c('index_dis', 'index_dis_deno','length_long_tail_bonf', 'median_n_dis', 'IQR_n_dis', 
                        'mean_n_dis', 'sd_n_dis',
                        'median_n_spe', 'IQR_n_spe', 
                        'mean_n_spe', 'sd_n_spe')
  
  #add index_dis from input
  df_out$index_dis <-count_MM_n_out$index_dis[1]
  
  ##index_deno and all analyses incl med
  #df_out$n_indiv_index_dis <- nrow(count_MM_n_out)
  df_out$index_dis_deno <- count_MM_n_out$index_dis_deno[1]
  
  #length_long_tail
  df_out$length_long_tail_bonf <-count_MM_n_out$length_long_tail_bonf[1]
  
  #median n diseases across patients
  df_out$median_n_dis<- median(as.numeric(count_MM_n_out$n_dis))
  
  # IQR
  df_out$IQR_n_dis <- IQR(as.numeric(count_MM_n_out$n_dis))
  
  #mean n diseases across patients 
  df_out$mean_n_dis<- mean(as.numeric(count_MM_n_out$n_dis))
  
  #st n diseases across patients 
  df_out$sd_n_dis<- sd(as.numeric(count_MM_n_out$n_dis))
  
  #median n of specialities captured across patients
  df_out$median_n_spe <- median(as.numeric(count_MM_n_out$n_spe))
  
  # IQR
  df_out$IQR_n_spe <- IQR(as.numeric(count_MM_n_out$n_spe))
  
  #mean n of specialities captured across patients
  df_out$mean_n_spe <- mean(as.numeric(count_MM_n_out$n_spe))
  
  # st n specialities acorss patients
  df_out$sd_n_spe <- sd(as.numeric(count_MM_n_out$n_spe))
  
  return(df_out)
  
}



#################################
#only one can be TRUE
MM_n_phe <- FALSE
MM_n_cov_cohorts <- FALSE
MM_n_cov_hosp <- TRUE
#################################

if(MM_n_phe){
  
  str_out <- 'phe'
  print(str_out)
  
} else if (MM_n_cov_cohorts){
  
  str_out <- 'cov'
  print(str_out) 
  
} else if (MM_n_cov_hosp){
  
  str_out <- 'cov_syndr_t3'
} 



################################################################################

res_st_prev_MM <-readRDS(paste0('results/v200/MM_1_dis_bonf_May28_allassoc_', str_out, '.rds'))

res_prev_MM <-readRDS(paste0('results/v200/MM_1_dis_prev_May28_assoc_', str_out, '.rds'))

#################################################################################

#run in small sets, then combine
#example to un one: 
#testMM_from_1b <-  MM_time_diff(res_st_prev_MM[[1]][[1]],'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')

if(MM_n_phe){
  
  print(str_out)
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
 
  #res_mm_diff <- lapply(1:3, function(x) {MM_time_diff(res_st_prev_MM[[x]][[1]],'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')})
  res_mm_diff <- mclapply(1:length(res_st_prev_MM), function(x) {MM_time_diff(res_st_prev_MM[[x]][[1]],'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')}, mc.cores = 8)
  
  saveRDS(res_mm_diff, paste0('results/v200/MM_2_n_diff_May28b_44_', str_out, '.rds'))
  
  print(paste0("END: ", Sys.Date(), " ", Sys.time() ))
  
  
} else if (MM_n_cov_cohorts){
  
  print(str_out) 
  
  #res_mm_diff <- lapply(1:length(res_st_prev_MM), function(x) {MM_time_diff(res_st_prev_MM[[x]][[1]],'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST')})
  res_mm_diff <- mclapply(1:length(res_st_prev_MM), function(x) {MM_time_diff(res_st_prev_MM[[x]][[1]],'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST')}, mc.cores = 2)
  
}



################################################################################
#From here until start second part of the script summary N diseases:
#Optional - save, explore, export preliminary or full set of results   
################################################################################


############################################################################################
#outline exmaple to export these results combined with previous MM results 
######################################################################################

#res_mm_diff <- c(MM_2_n_diff_May28b_1_phe, MM_2_n_diff_May28b_2_phe)
length(res_mm_diff_b)


#concatenate
all_mm_diff <- data.frame() 

for (i in 1: length(res_mm_diff_b)){
  
  all_mm_diff <- rbind(res_mm_diff_b[[i]], all_mm_diff)
  
}

write.csv(all_mm_diff, 'results/v200/MM_2_n_diff.csv', row.names = FALSE)

#set as plecholder but not used as results not fully aligned in pairs when exported
#df_MM_long <- readRDS('results/v200/MM_1_May28_bonf_allresults_long.rds')
#this exclude placeholders where index == cooc 
#all_mm_diff <- merge(all_mm_diff, df_MM_long, by.x = c('index_dis', 'cooc'), by.y = c('index_dis', 'cooc_dis'))

#combine in one cell related values 
all_mm_diff$index_dis_cooc <- paste0(all_mm_diff$index_dis, ',', all_mm_diff$cooc)
all_mm_diff$prop_coocf_indexf_sim <- paste0(all_mm_diff$prop_cooc_first, ',', all_mm_diff$prop_index_cooc_simult, ',', all_mm_diff$prop_index_first)
all_mm_diff$interval_Q1Q3 <- paste0(all_mm_diff$median_interval_index_to_cooc, ',', all_mm_diff$Q1_interval_index_to_cooc, ',', all_mm_diff$Q3_interval_index_to_cooc)

#prepare to export 1000 rows?
all_mm_diff_min <- all_mm_diff %>% select(index_dis_cooc, prop_coocf_indexf_sim, interval_Q1Q3)

#check duplicates: 
all_mm_diff_duplicates <- all_mm_diff_min[duplicated(all_mm_diff_min), ]
all_mm_diff_min_distinct <- distinct(all_mm_diff_min)


all_mm_diff_min_nrows  <- split(all_mm_diff_min_distinct, seq(nrow(all_mm_diff_min_distinct)) %/% 1000)


for (i in 1: length(all_mm_diff_min_nrows)){
  
  #placeholder rows so all are 1000 rows
  temp_df <- data.frame(matrix(nrow = 1000 - nrow(all_mm_diff_min_nrows[[i]]), ncol=ncol(all_mm_diff_min_nrows[[i]])))
  colnames(temp_df) <- colnames(all_mm_diff_min_nrows[[i]])
  
  if (nrow(all_mm_diff_min_nrows[[i]] < 1000)){
    
    all_mm_diff_min_nrows[[i]] <- rbind(all_mm_diff_min_nrows[[i]], temp_df)
    
  }
  
}


#save: a bit ugly - TO DO.. 
set0 <- cbind(all_mm_diff_min_nrows[[1]], all_mm_diff_min_nrows[[2]], all_mm_diff_min_nrows[[3]], 
              all_mm_diff_min_nrows[[4]], all_mm_diff_min_nrows[[5]], all_mm_diff_min_nrows[[6]],  
              all_mm_diff_min_nrows[[7]], all_mm_diff_min_nrows[[8]], all_mm_diff_min_nrows[[9]], 
              all_mm_diff_min_nrows[[10]])

write.csv(set0, 'results/v200/export/MM_2_n_diff_set1.csv', row.names = FALSE)


#rbind(MM_2_n_diff_set194, MM_2_n_diff_set195)
      

data_folder <- "results/v200/export"

# Generate the full paths: "path/to/your/folder/file_12.csv", etc.
file_list <- file.path(data_folder, paste0("MM_2_n_diff_set", 194:271, ".csv"))

# Read and combine automatically
library(data.table)
combined_results <- rbindlist(lapply(file_list, fread))
write.csv(combined_results, 'results/v200/export/MM_2_n_diff_set194_271.csv', row.names = FALSE)




#####################################################################################
#Run second part of this script: summary diseases N diseases from indiv level count
#####################################################################################

#read main results: 
#to get deno cov and counts age bands for stand prev
pathfile_cov <- paste0('results/v200/main_May28_cov.csv')
data_cov <- fread(file=pathfile_cov)
data_cov_sm <- data_cov %>% dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

pathfile_phe <- paste0('results/v200/main_May28_phe.csv')
data_phe <- fread(file=pathfile_phe)
data_phe_sm <- data_phe %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))


data_cov_nosev <- fread('results/v200/main_May28f_cov_nosev_t2.csv')
data_cov_nosev_sm <- data_cov_nosev %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

data_cov_syndrom <- fread('results/v200/main_May28f_cov_syndr_t3.csv')
data_cov_syndrom_sm <- data_cov_syndrom %>%  dplyr::select(c('cohort', 'n_cohort'), matches("^B[0-9]"))

#select one for t0, or t1,t2 or t3 - to get right denominator
#should have only one t* so each index is only once in this df: this is used to get the denominator and t is not used, only index disease
data_all_sm <- rbind(data_cov_sm, 
                     data_phe_sm, 
                     #data_cov_nosev_sm, t1 or t2
                     data_cov_syndrom_sm) #for running t3



#exmaples: 
res <- count_MM_n(res_prev_MM[[1]], 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP', data_all_sm)

#for each index disease, count the number of other diseases across indiv
#and number of specialities represented
if(MM_n_phe){
  
  #run in small sets, then combine
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  #res_MM_n_1 <- mclapply(1:length(res_prev_MM), function(x) {count_MM_n(res_prev_MM[[x]],'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP', data_all_sm)}, mc.cores = 8)
  #res_MM_n_1 <- mclapply(1:5, function(x) {count_MM_n(res_prev_MM[[x]],'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP', data_all_sm)}, mc.cores = 8)
  res_MM_n_1 <- lapply(1:3, function(x) {count_MM_n(res_prev_MM[[x]],'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP', data_all_sm)})
  print(paste0("END: ", Sys.Date(), " ", Sys.time())) 
  saveRDS(res_MM_n_per_17, paste0('results/v200/MM_2_n_May28_1_', str_out, '.rds'))
  
  
  # #combine all example:
  #res_MM_n_per_1<- readRDS(paste0('results/v200/MM_2_n_May28_1_', str_out,'.rds'))
  #res_MM_n_per_2<- readRDS(paste0('results/v200/MM_2_n_May28_2_', str_out,'.rds'))
  #res_MM_n_per_1 <- c(res_MM_n_per_1, res_MM_n_per_2) 
                    
  
} else if(MM_n_cov_cohorts){
  #res <- count_MM_n(res_prev_MM[[1]], 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST', data_all_sm)
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  res_MM_n_per <- mclapply(1:4, function(x) {count_MM_n(res_prev_MM[[x]], 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST', data_all_sm)}, mc.cores = 2)
  #res_MM_n_ma <- lapply(1:length(cov_cohorts), function(x) {count_MM_n(res_st_prev_MM[[x]][[1]], 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST', data_all_sm)})
  print(paste0("END: ", Sys.Date(), " ", Sys.time())) 
  saveRDS(res_MM_n_per, paste0('results/v200/MM_2_n_per_May28_1_', str_out, '.rds'))
  
} else if (MM_n_cov_hosp) {
  
   print(str_out)
  
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  res_MM_n_per <- mclapply(1:4, function(x) {count_MM_n(res_prev_MM[[x]], 'TABLE_PHE_COHORT_COVID_HOSP_HES_T3_FIRST', data_all_sm)}, mc.cores = 2)
  #res_MM_n_ma <- lapply(1:length(cov_cohorts), function(x) {count_MM_n(res_st_prev_MM[[x]][[1]], 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST', data_all_sm)})
  print(paste0("END: ", Sys.Date(), " ", Sys.time())) 
  saveRDS(res_MM_n_per, paste0('results/v200/MM_2_n_per_May28_1_', str_out, '.rds'))
  
  
}


#calculate agregg values (mean, median etc)
results_n <- lapply(1:length(res_MM_n_per), function(x) (phe_n_dis(res_MM_n_per[[x]])))
saveRDS(results_n,paste0('results/v200/MM_2_n_May28_', str_out, '.rds'))
output <- bind_rows(results_n)
output <- unique(output)
write.csv(output, paste0("results/v200/MM_2_n_May28_", str_out, ".csv"), row.names = FALSE)



#round count and export: 
#start with n 
cols <- 'index_dis_deno'
output$index_dis_deno <- as.numeric(output$index_dis_deno)


#then round: 
for (i in cols){
  output <- fun_mask_round(output, i)
}

split_into_1k_new(output, 6, 'MM_2_n_', '_May28_')

