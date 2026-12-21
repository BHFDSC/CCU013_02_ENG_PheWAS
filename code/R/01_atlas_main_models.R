
#this project


#clear workspace
rm(list=ls())

library('odbc')
library("DBI")
library('parallel')
library('survival')
library('data.table')
library('plyr')
library('dplyr')
library('tidyr')
library('dsrTest')


#in R Studio Server: 
setwd("path/to/atlas")

getwd()

source("00_atlas_functions.R")
source("05b_outputs_functions_lists.R")
source("00_atlas_MM_functions.R")
#########

#see functions above



run_main <- function(p, tablename){
  
  #'description:
  #'main analysis function to run per atlascode (disease)
  #'function queries databricks and save info in df
  #'then run analyses
  #'output df_res (containing relevant estimates per disease)
  
  #@param p - string (atlascode)
  #@param tablename - string (events table from databricks) 
  
  #'usage:
  #'run_main('AFH02628', 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')
  #'
  
  
  
  #ncol must be same length as length colnames
  df_res <- data.frame(matrix(nrow = 1, ncol=57))
  colnames(df_res) <- c("cohort", "sex_flag","n_cohort", "mod_follow_up",
                        "covid_cases", "covid_cases_male", "covid_cases_fem","controls", "covid_cases_percent",
                        "nevents", "beta","se", "pval", "HR","ci_left","ci_right", "median_survivaltime",
                        "HR_n_covid_controls_noout", "HR_n_covid_controls_out",
                        "HR_n_covid_case_noout", "HR_n_covid_case_out",
                        "median_survtime_covid_control_noout", "median_survtime_covid_control_out",
                        "median_survtime_covid_case_noout", "median_survtime_covid_case_out",
                        "median_survtime_covid_control_noout_Q25", "median_survtime_covid_control_out_Q25", 
                        "median_survtime_covid_case_noout_Q25", "median_survtime_covid_case_out_Q25", 
                        "median_survtime_covid_control_noout_Q75", "median_survtime_covid_control_out_Q75", 
                        "median_survtime_covid_case_noout_Q75", "median_survtime_covid_case_out_Q75",
                        "nevents_unadj_mod", "beta_unadj_mod","se_unadj_mod", 
                        "HR_unadj_mod_n_covid_controls_noout", "HR_unadj_mod_n_covid_controls_out", 
                        "HR_unadj_mod_n_covid_case_noout", "HR_unadj_mod_n_covid_case_out",
                        "median_survtime_covid_control_noout_unadj", "median_survtime_covid_control_out_unadj",
                        "median_survtime_covid_case_noout_unadj", "median_survtime_covid_case_out_unadj",
                        "median_survtime_covid_control_noout_unadj_Q25", "median_survtime_covid_control_out_unadj_Q25", 
                        "median_survtime_covid_case_noout_unadj_Q25", "median_survtime_covid_case_out_unadj_Q25", 
                        "median_survtime_covid_control_noout_unadj_Q75", "median_survtime_covid_control_out_unadj_Q75", 
                        "median_survtime_covid_case_noout_unadj_Q75", "median_survtime_covid_case_out_unadj_Q75",
                        "pval_unadj_mod", "HR_unadj_mod", "ci_left_unadj_mod","ci_right_unadj_mod", "median_survivaltime_unadj_mod"
                        )
  
  #80aprox extra column in OR models (covid, diab, copd as exposures), crude and adjusted 
  
  #colnames(df_res) <- 'atlascode'
  df_res$cohort <- p
  print(p)
  
  
  
  if (main_phe){
    
    # Get data
  print(paste0("Extracting data for atlascode ", p))
    

  sql = paste0("SELECT ph.person_id_deid, 
    MIN(ph.date) as first_date, 
    c.ethn_5,
    c.ethn_11,
    c.IMD_quintile, 
    c.sex, 
    c.covid_case, 
    c.death_date, 
    c.start_date, 
    c.end_date, 
    c.age_start_date, 
    c.dob,
    c.age_band_23_01_2020,
    c.death_flag,
    datediff(MIN(ph.date), date(dob))/365.2425 as age
    FROM DB_COLLAB.", tablename, " ph
    INNER JOIN  DB_COLLAB.TABLE_DP_SKINNY_PATIENT2020_PHE_COHORT_JOINED_1YMORT_2021_ETH c
    ON ph.person_id_deid = c.NHS_NUMBER_DEID 
    WHERE ph.atlascode ='", p,"'
    AND c.age_23_01_2020 >= 0 and c.age_23_01_2020 <= 100
    AND c.sex IN (1,2) 
    AND c.IMD_quintile not like ('Unknown%')
    GROUP BY ph.person_id_deid, 
               c.ethn_5,
               c.ethn_11,
               c.IMD_quintile, 
               c.sex, 
               c.covid_case, 
               c.death_date, 
               c.start_date, 
               c.end_date, 
               c.age_start_date, 
               c.dob,
               c.age_band_23_01_2020,
               c.death_flag
               HAVING MIN(ph.date) <= to_date('2020-01-23', 'yyyy-MM-dd') 
               AND MIN(ph.date) >= date(c.dob)")

  
  #find sex in phe_dict for this atlascode 
  
  sql_sex = paste0("SELECT sex as sex_flag
            FROM DB_COLLAB.TABLE_LKP_PHEV200_PHEDICT d 
                                    WHERE d.atlascode ='", p,"'")
  
  df_sex_flag <- DBI::dbGetQuery(con, sql_sex)
  
  df_res$sex_flag <- df_sex_flag[1,]
  
  print('done')

  } else if (main_cov_cohorts){

  sql = paste0("SELECT d.person_id_deid, 
      MIN(d.earliest_most_severe) as first_date,
      c.ethn_5,
      c.ethn_11,
      c.IMD_quintile, 
      c.sex, 
      c.covid_case, 
      c.death_date, 
      c.start_date, 
      c.end_date, 
      c.age_start_date, 
      c.dob,
      c.age_band_23_01_2020,
      c.death_flag,
      datediff(MIN(d.earliest_most_severe), date(dob))/365.2425 as age
      FROM DB_COLLAB.", tablename, " d
      INNER JOIN DB_COLLAB.TABLE_DP_SKINNY_PATIENT2020_PHE_COHORT_JOINED_1YMORT_2021_ETH c
      ON d.person_id_deid = c.NHS_NUMBER_DEID 
      WHERE d.covid_cohort ='", p,"'
      AND c.age_23_01_2020 >= 0 and c.age_23_01_2020 <= 100
      AND c.sex IN (1,2) 
      AND c.IMD_quintile not like ('Unknown%')
      GROUP BY d.person_id_deid,
                d.earliest_most_severe,
                c.ethn_5,
                c.ethn_11,
                c.IMD_quintile, 
                c.sex, 
                c.covid_case, 
                c.death_date, 
                c.start_date, 
                c.end_date, 
                c.age_start_date, 
                c.dob,
                c.age_band_23_01_2020,
                c.death_flag
                HAVING MIN(d.earliest_most_severe) <= to_date('2021-01-23', 'yyyy-MM-dd') 
                AND MIN(d.earliest_most_severe) >= date(c.dob)")

  sex_flag <- 0 
  
  df_res$sex_flag <- sex_flag 

  } else if (main_cov_hosp){
    
    sql = paste0("SELECT d.person_id_deid, 
      MIN(d.date) as first_date,
      c.ethn_5,
      c.ethn_11,
      c.IMD_quintile, 
      c.sex, 
      c.covid_case, 
      c.death_date, 
      c.start_date, 
      c.end_date, 
      c.age_start_date, 
      c.dob,
      c.age_band_23_01_2020,
      c.death_flag,
      datediff(MIN(d.date), date(dob))/365.2425 as age
      FROM DB_COLLAB.", tablename, " d
      INNER JOIN DB_COLLAB.TABLE_DP_SKINNY_PATIENT2020_PHE_COHORT_JOINED_1YMORT_2021_ETH c
      ON d.person_id_deid = c.NHS_NUMBER_DEID 
      WHERE d.atlascode ='", p,"'
      AND c.age_23_01_2020 >= 0 and c.age_23_01_2020 <= 100
      AND c.sex IN (1,2) 
      AND c.IMD_quintile not like ('Unknown%')
      GROUP BY d.person_id_deid,
                d.date,
                c.ethn_5,
                c.ethn_11,
                c.IMD_quintile, 
                c.sex, 
                c.covid_case, 
                c.death_date, 
                c.start_date, 
                c.end_date, 
                c.age_start_date, 
                c.dob,
                c.age_band_23_01_2020,
                c.death_flag
                HAVING MIN(d.date) <= to_date('2021-01-23', 'yyyy-MM-dd') 
                AND MIN(d.date) >= date(c.dob)")
    
    sex_flag <- 0 
    
    df_res$sex_flag <- sex_flag 
    
  }
  
  
  
  df <- DBI::dbGetQuery(con, sql)
  
  
  
  
  
  #record follow up in config for Models OR and HR (set up in skinny table params)
  #skinny table used in join in main query here in main_function needs to be aligned with this parameter
  df_res$mod_follow_up <- mod_follow_up
  
  
  
  
  #subset events if sex-dependent 
  if(df_res$sex_flag =='1'){
    
    
    #subset from events using sex in skinny
    df <- subset(df, (sex == '1'))
    
  }else if(df_res$sex_flag =='2'){
    
    
    #subset from events using sex in skinny
    df <- subset(df, (sex == '2'))
  }
  
  # There are no cases, skip, return empty df_res
  if (nrow(df) < 10){
    df_res$n_cohort <- length(unique(df[,'person_id_deid']))
    print(paste0("Skip due to lack of cases ", p))
    return(df_res)
  } else {
    
    
    #fill with values
    df_res$controls = nrow(subset(df,covid_case == 0))
    df_res$covid_cases = nrow(subset(df,covid_case == 1))
    
    df_res$covid_cases_male = nrow(subset(df, (covid_case == 1 & sex == 1)))
    df_res$covid_cases_fem = nrow(subset(df, (covid_case == 1 & sex == 2)))
      
    df_res$n_cohort=length(unique(df[,'person_id_deid']))
    df_res$covid_cases_percent = (df_res$covid_cases/df_res$n_cohort) * 100

    

    #other estimates
    df_res$n_males <- nrow(subset(df, sex == 1))
    df_res$n_females <-  nrow(subset(df, sex == 2))
    
    
    #mean age at study start (baseline)
    df$age_start_date <- as.numeric(df$age_start_date)
    df_res$mean_age_baseline <- mean(df$age_start_date)
    df_res$IQR_age_baseline <-IQR(df$age_start_date) 
    #median age at study start (baseline)
    df_res$median_age_baseline<- median(df$age_start_date)
      
    
    if (df_res$cohort %in% cov_cohorts){
      
      return(df_res)

    } else {

      print('preparing risk models')
      
      #prepare for analysis - exposure (numeric)
      df$covid_case <- as.numeric(df$covid_case)
      
      #prepare for analysis - covariates
      df$sex <- as.numeric(df$sex)
      

      #keep here for now - can move to table in databricks
      df$survivaltime <- as.Date(df$end_date)-as.Date(df$start_date)

      #anycause mortality - oucome if death date before end_date of any cause
      df$outcome <- ifelse(df$death_date <= df$end_date, 1, 0)
      # no outcome: 0
      df$outcome[is.na(df$outcome)]<- 0
      
      print(paste0('n unique outcomes: ', length(unique(df$outcome))))
      print(paste0('unique outcomes: ', unique(df$outcome)))
      
      #print(paste0("Running OR model for ", p))
      if (sum(df$outcome) > 10) {
        
        print('Estimate OR models with COV as exposure, and other diseases as exposures')
        # inputs: df_res, ORexp_1, covid(or not only merge a perpare df if not covid)
        print(nrow(df))
        print(nrow(df_res))
        
        # runs once per exposure we want to test- cov:   
        df_res <- fun_OR_risk_death_cov(df, df_res)
        
        # exp - T2diabe
        df_res <- fun_OR_risk_death_phe(df, df_res, phe_exp_XREMAPE119, 'AFH01573')
        
        # exp - COPD
        df_res <- fun_OR_risk_death_phe(df, df_res, phe_exp_XREMAPJ449, 'AFH03001')
        
        
      }
      
      
      #HR unadj: 
      if (sum(df$outcome) > 10){
        
          m_unadj <- coxph(formula =  Surv(survivaltime, outcome) ~  covid_case, data = df[,c('covid_case', 'outcome', 'survivaltime')])
          
          df_res$beta_unadj_mod = coef(summary(m_unadj))[1,1]
          df_res$se_unadj_mod = coef(summary(m_unadj))[1,3]
          df_res$pval_unadj_mod = coef(summary(m_unadj))[1,5]
          df_res$HR_unadj_mod = exp(df_res$beta_unadj_mod)
          df_res$ci_left_unadj_mod = exp(confint.default(m_unadj)[1,1])
          df_res$ci_right_unadj_mod = exp(confint.default(m_unadj)[1,2])
          df_res$nevents_unadj_mod = m_unadj$nevent

          df_res$median_survivaltime_unadj_mod <- median(as.numeric(df$survivaltime)/365.2425)
        
          #N people covid cases or control per model 
          df_temp_n_outcome  <- df %>% group_by(covid_case, outcome) %>% count()
          df_res$HR_unadj_mod_n_covid_controls_noout <- df_temp_n_outcome$n[1]
          df_res$HR_unadj_mod_n_covid_controls_out <- df_temp_n_outcome$n[2]
          df_res$HR_unadj_mod_n_covid_case_noout <- df_temp_n_outcome$n[3]
          df_res$HR_unadj_mod_n_covid_case_out <- df_temp_n_outcome$n[4]
          
          
          #surv time by exposure status
          df_temp <- df %>% group_by(covid_case, outcome) %>% summarise(median = median(survivaltime, na.rm = TRUE), .groups = 'drop_last')
          df_res$median_survtime_covid_control_noout_unadj <- round(as.numeric(df_temp$median[1])/365.2425, 2)
          df_res$median_survtime_covid_control_out_unadj <- round(as.numeric(df_temp$median[2])/365.2425, 2)
          df_res$median_survtime_covid_case_noout_unadj <- round(as.numeric(df_temp$median[3])/365.2425, 2)
          df_res$median_survtime_covid_case_out_unadj <- round(as.numeric(df_temp$median[4])/365.2425, 2)
          
          
          df_temp <- df %>% group_by(covid_case, outcome) %>% summarise(Q25 = unname(quantile(survivaltime))[2], .groups = 'drop_last')
          df_res$median_survtime_covid_control_noout_unadj_Q25 <- round(as.numeric(df_temp$Q25[1])/365.2425, 2)
          df_res$median_survtime_covid_control_out_unadj_Q25 <- round(as.numeric(df_temp$Q25[2])/365.2425, 2)
          df_res$median_survtime_covid_case_noout_unadj_Q25 <- round(as.numeric(df_temp$Q25[3])/365.2425, 2)
          df_res$median_survtime_covid_case_out_unadj_Q25 <- round(as.numeric(df_temp$Q25[4])/365.2425, 2)
          
          
          df_temp <- df %>% group_by(covid_case, outcome) %>% summarise(Q75 = unname(quantile(survivaltime))[4], .groups = 'drop_last')
          df_res$median_survtime_covid_control_noout_unadj_Q75 <- round(as.numeric(df_temp$Q75[1])/365.2425, 2)
          df_res$median_survtime_covid_control_out_unadj_Q75 <- round(as.numeric(df_temp$Q75[2])/365.2425, 2)
          df_res$median_survtime_covid_case_noout_unadj_Q75 <- round(as.numeric(df_temp$Q75[3])/365.2425, 2) 
          df_res$median_survtime_covid_case_out_unadj_Q75 <- round(as.numeric(df_temp$Q75[4])/365.2425, 2)
            
      }
      
      
      
      
      #create flag to see if data in any level of ethnicity or imd - for adjusted model 
      
      #keep same n events as unadjusted for consistency but restrict to min numb events after
      
      if (sum(df$outcome) > 10) {
        
        #then check if no males or females 
        if (df_res$n_males == 0 | df_res$n_females == 0){
          
          m <- coxph(formula =  Surv(survivaltime, outcome) ~  covid_case + age_start_date, data = df[,c('covid_case', 'age_start_date', 'outcome', 'survivaltime')])
          
        } else {
          
          m <- coxph(formula =  Surv(survivaltime, outcome) ~  covid_case + sex + age_start_date, data =  df[,c('covid_case', 'sex','age_start_date', 'outcome', 'survivaltime')])
          
        }
        
      } else {
        #not enough events
        df_res$nevents <-sum(df$outcome)
        return(df_res) 
      }
      
      
      if (exists("m")){

        if (dim(coef(summary(m)))[1] >= 2){
          df_res$beta = coef(summary(m))[1,1]
          df_res$se = coef(summary(m))[1,3]
          df_res$pval = coef(summary(m))[1,5]
          df_res$HR = exp(df_res$beta)
          df_res$ci_left = exp(confint.default(m)[1,1])
          df_res$ci_right = exp(confint.default(m)[1,2])
          df_res$nevents = m$nevent
          
          df_res$median_survivaltime <- median(as.numeric(df$survivaltime)/365.2425)
          
          #N people covid cases or control per model 
          df_temp_n_outcome  <- df %>% group_by(covid_case, outcome) %>% count()
          df_res$HR_n_covid_controls_noout <- df_temp_n_outcome$n[1]
          df_res$HR_n_covid_controls_out <- df_temp_n_outcome$n[2]
          df_res$HR_n_covid_case_noout <- df_temp_n_outcome$n[3]
          df_res$HR_n_covid_case_out <- df_temp_n_outcome$n[4]
          
          #surv time by exposure status
          df_temp <- df %>% group_by(covid_case, outcome) %>% summarise(median = median(survivaltime, na.rm = TRUE), .groups = 'drop_last')
          df_res$median_survtime_covid_control_noout <- round(as.numeric(df_temp$median[1])/365.2425, 2)
          df_res$median_survtime_covid_control_out <- round(as.numeric(df_temp$median[2])/365.2425, 2)
          df_res$median_survtime_covid_case_noout <- round(as.numeric(df_temp$median[3])/365.2425, 2) 
          df_res$median_survtime_covid_case_out <- round(as.numeric(df_temp$median[4])/365.2425, 2)
          
          df_temp <- df %>% group_by(covid_case, outcome) %>% summarise(Q25 = unname(quantile(survivaltime))[2], .groups = 'drop_last')
          df_res$median_survtime_covid_control_noout_Q25 <- round(as.numeric(df_temp$Q25[1])/365.2425, 2) 
          df_res$median_survtime_covid_control_out_Q25 <- round(as.numeric(df_temp$Q25[2])/365.2425, 2)
          df_res$median_survtime_covid_case_noout_Q25 <- round(as.numeric(df_temp$Q25[3])/365.2425, 2)
          df_res$median_survtime_covid_case_out_Q25 <- round(as.numeric(df_temp$Q25[4])/365.2425, 2)
          
          df_temp<- df %>% group_by(covid_case, outcome) %>% summarise(Q75 = unname(quantile(survivaltime))[4], .groups = 'drop_last')
          df_res$median_survtime_covid_control_noout_Q75 <- round(as.numeric(df_temp$Q75[1])/365.2425, 2) 
          df_res$median_survtime_covid_control_out_Q75 <- round(as.numeric(df_temp$Q75[2])/365.2425, 2)
          df_res$median_survtime_covid_case_noout_Q75 <- round(as.numeric(df_temp$Q75[3])/365.2425, 2) 
          df_res$median_survtime_covid_case_out_Q75 <- round(as.numeric(df_temp$Q75[4])/365.2425, 2)
          
          
          return(df_res)
        } 
      }
    
    } 
    
    
  }
  
  
}


## get glob and call function #################

#####################################################
#read info
#####################################################

#prep: get strata specific denominators from skinny joined table 
#sex
den_sex_all <- get_denominator_from_table('TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH', 'sex')
den_male <- filter(den_sex_all, sex==1)$n_indiv
den_female <- filter(den_sex_all, sex==2)$n_indiv

den_pop <- den_male + den_female

main_HR <- fread('results/v200/main_May28_b_phe.csv')
main_HR <-  main_HR %>% filter(!is.na(HR))

benchmark <- c( 'AFH01763', 'AFH02237', 'AFH00838',  'AFH04958', 'AFH02747', 'AFH03001','AFH04114', 'AFH02097','AFH02068','AFH03714', 'AFH01573','AFH03356', 'AFH05227',  'AFH01506', 'AFH02215', 'AFH02666')

phenotypes_HR <- main_HR$cohort
phenotypes_HR <- phenotypes_HR[!phenotypes_HR %in% benchmark]

#severity cohort as named in the events table
cov_cohorts <- c('cohort_01', 'cohort_02', 'cohort_03', 'cohort_04')
#standalone covid phenotypes as name in its respective events table
cov_pheno <- c('')


#get ids with event in each disease, to define exposure, for models below 
phe_exp_XREMAPE119 <- query_exp_OR('AFH01573', 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')
phe_exp_XREMAPJ449 <- query_exp_OR('AFH03001', 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')


#################################
#only one can be TRUE
basic_pipeline <- FALSE
main_phe <- TRUE
main_cov_cohorts <- FALSE
main_cov_hosp <- FALSE

#################################


print(paste0("Querying and running models"))
if (basic_pipeline){
  print('basic pipeline')
  results <- lapply(phenotypes, function(i) {run_atlascode_basic(i, 'phedatav5_unrolled_first_sex_dep')})
}else if (main_phe) {
  
  
  
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  
  str_out <- 'phe'
  
  #only relevant for OR and HR - set up here to save as flag 
  #this is reflected in the skinny table used in the query,
  #that should have the end dates and flags for covid infections and death aligned with intended follow up 
  mod_follow_up <- '2021-01-23'
  

  print(str_out)

  #test <- run_main('AFH02683', 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')
  results <- lapply(phenotypes_HR[1:10], function(i) {run_main(i, 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')})
  
  print(paste0("END: ", Sys.Date(), " ", Sys.time() )) 
  
  saveRDS(results, paste0('results/v200/main_May28f_2_', str_out, '.rds'))

  results <- c(main_May28f_2_phe, main_May28f_3_phe )

  output_all <-bind_rows(results)

  write.csv(output_all, paste0("results/v200/main_May28f_presplit", str_out, ".csv"), row.names = FALSE)

  
} else if (main_cov_cohorts){
  
  str_out <- 'cov'
  
  #only relevant for OR and HR - set up here as for phe 
  #severity cohorts derived with 2021-11-30 follow up 
  
  mod_follow_up <- '2021-01-23'
  
  print(str_out)
  
  results <- mclapply(cov_cohorts, function(i) {run_main(i, 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST')}, mc.cores = 3)
  #results <- lapply(cov_cohorts, function(i) {run_main(i, 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST')})

  
} else if (main_cov_hosp){
  
  str_out <- 'cov_nosev'
  
  #only relevant for OR and HR - set up here as for phe 
  #severity cohorts derived with 2021-11-30 follow up 
  
  mod_follow_up <- '2021-01-23'
  
  print(str_out)
  
  #results <- mclapply(cov_cohorts, function(i) {run_main(i, 'phe_cohort_covid_hosp_hes')}, mc.cores = 3)
  results <- lapply(cov_pheno, function(i) {run_main(i, 'phe_cohort_covid_hosp_hes')})

  
}



output_all <-bind_rows(results)
write.csv(output_all, paste0("results/v200/main_May28f_", str_out, ".csv"), row.names = FALSE)




################################################################################
#From here: Optional - save, explore, export preliminary or full set of results   
################################################################################


###############
#output pilot OR: 
###############

#read all run up to split script in two: 450 cols
main_May28f_presplitphe

#read all run after split in two: 
results_2 <- rbindlist(c(main_May28f_28_phe,
                       main_May28f_1b_phe, 
                       main_May28f_29_phe, 
                       main_May28f_30_phe,
                       main_May28f_31_phe, 
                       main_May28f_32_phe), 
                       fill = TRUE, use.names = TRUE)


newcols_to_export <- colnames(main_May28f_28_phe[[1]])

#from 1, select all columns in scirpt 2, models 
main_May28f_presplitphe_aligned <- main_May28f_presplitphe %>% select(all_of(newcols_to_export))

#export these columns: 


final <- output_all

# exclude from rounding

cols_A_cov <-  final %>% select(starts_with('covid_cases')) %>% colnames()
cols_A_cov  <- cols_A_cov[cols_A_cov != "covid_cases_percent"]
cols_A_nev <-  final %>% select(starts_with('nevents')) %>% colnames()
cols_A_n_ev <-  final %>% select(starts_with('n_')) %>% colnames()
cols_B <-  final %>% select(starts_with('OR_nexp')) %>% colnames()
cols_C <-  final %>% select(starts_with('OR_nout')) %>% colnames()
cols_D <-  final %>% select(starts_with('OR_exp')) %>% colnames()
cols_E <-  final %>% select(starts_with('controls')) %>% colnames()
cols_H <-  final %>% select(starts_with('HR_n')) %>% colnames()
cols_F <-  final %>% select(starts_with('HR_unadj_mod_n')) %>% colnames()


# 
cols <- (c(cols_A_cov, 
           cols_A_nev, 
           cols_A_n_ev,
           cols_B, 
           cols_C, 
           cols_D, 
           cols_E, 
           cols_H, 
           cols_F))

# save as numeric due to empty values in two exposures when they are phe: 
final <- final %>% 
  mutate(across(all_of(cols_B), as.numeric))

final <- final %>% 
  mutate(across(all_of(cols_C), as.numeric))

final <- final %>% 
  mutate(across(all_of(cols_D), as.numeric))



#then round: 
for (i in cols){
  final <- fun_mask_round(final, i)
}

final <- relocate(final, cohort)


#replace -10 for *
final <- final %>%
  mutate(across(starts_with(cols), ~ ifelse(.x == -10, "*", as.character(.x))))

print(final)

write.csv(final, paste0("results/v200/main_May28f_pilot_export_3b_", str_out, ".csv"), row.names = FALSE)

###############
#merge - outputs
###############

f <- list.files("results/v200/")

f_list <- f[grep("main_May28e", f)]

#output 2 (20 on)
f_list <- f_list

all_f <- data.frame()


#subset from f_list the remaining outputs (e.g. to export pilot, or merge cov and phe )
#for (i in f_list[1:3]){
for (i in f_list){
  print(i)
  temp_i <- read.csv(paste0( "path/to/atlas/results/v200/", i))
  all_f <- rbind(all_f, temp_i)
  
}

#all_f_test <- head(all_f, 1)
all_f <- unique(all_f)

write.csv(all_f, "results/v200/main_May28d_phe_cov.csv", row.names = FALSE)



####################
#prepare to export d:
####################
##


all_f <- all_f %>% filter(n_cohort >= 10)


all_f <- distinct(all_f)


duplicates <- all_f %>%
  group_by(cohort) %>%
  filter(n() > 1) %>%
  ungroup()



all_f <-
  all_f %>% 
  group_by(cohort) %>% 
  filter(row_number()==1)



View(all_f[c("cohort", "covid_cases", "covid_cases_male", "covid_cases_fem","controls", "covid_cases_percent",
         "nevents", "beta","se", "pval", "HR","ci_left","ci_right", "median_survivaltime",
         "HR_n_covid_controls_noout", "HR_n_covid_controls_out",
         "HR_n_covid_case_noout", "HR_n_covid_case_out",
         "median_survtime_covid_control_noout", "median_survtime_covid_control_out",
         "median_survtime_covid_case_noout", "median_survtime_covid_case_out",
         "median_survtime_covid_control_noout_Q25", "median_survtime_covid_control_out_Q25", 
         "median_survtime_covid_case_noout_Q25", "median_survtime_covid_case_out_Q25", 
         "median_survtime_covid_control_noout_Q75", "median_survtime_covid_control_out_Q75", 
         "median_survtime_covid_case_noout_Q75", "median_survtime_covid_case_out_Q75",
         "nevents_unadj_mod", "beta_unadj_mod","se_unadj_mod", 
         "HR_unadj_mod_n_covid_controls_noout", "HR_unadj_mod_n_covid_controls_out", 
         "HR_unadj_mod_n_covid_case_noout", "HR_unadj_mod_n_covid_case_out",
         "median_survtime_covid_control_noout_unadj", "median_survtime_covid_control_out_unadj",
         "median_survtime_covid_case_noout_unadj", "median_survtime_covid_case_out_unadj",
         "median_survtime_covid_control_noout_unadj_Q25", "median_survtime_covid_control_out_unadj_Q25", 
         "median_survtime_covid_case_noout_unadj_Q25", "median_survtime_covid_case_out_unadj_Q25", 
         "median_survtime_covid_control_noout_unadj_Q75", "median_survtime_covid_control_out_unadj_Q75", 
         "median_survtime_covid_case_noout_unadj_Q75", "median_survtime_covid_case_out_unadj_Q75",
         "pval_unadj_mod", "HR_unadj_mod", "ci_left_unadj_mod","ci_right_unadj_mod", "median_survivaltime_unadj_mod")])


all_f_sm <- all_f %>% select("cohort", "covid_cases_percent",
                 "HR",
                 "median_survtime_covid_case_noout",
                 "median_survtime_covid_case_noout_Q25",
                 "median_survtime_covid_case_noout_Q75",
                 "median_survtime_covid_case_out",
                 "median_survtime_covid_case_out_Q25", 
                 "median_survtime_covid_case_out_Q75",
                 "median_survtime_covid_control_noout", 
                 "median_survtime_covid_control_noout_Q25",
                 "median_survtime_covid_control_noout_Q75",
                 "median_survtime_covid_control_out",
                 "median_survtime_covid_control_out_Q25", 
                 "median_survtime_covid_control_out_Q75",
                 "median_survtime_covid_case_noout_unadj",
                 "median_survtime_covid_case_noout_unadj_Q25",
                 "median_survtime_covid_case_noout_unadj_Q75",
                 "median_survtime_covid_case_out_unadj",
                 "median_survtime_covid_case_out_unadj_Q25",
                 "median_survtime_covid_case_out_unadj_Q75",
                 "median_survtime_covid_control_noout_unadj", 
                 "median_survtime_covid_control_noout_unadj_Q25",
                 "median_survtime_covid_control_noout_unadj_Q75",
                 "median_survtime_covid_control_out_unadj",
                 "median_survtime_covid_control_out_unadj_Q25", 
                 "median_survtime_covid_control_out_unadj_Q75", 
                 "HR_unadj_mod")




write.csv(all_f_sm, "results/v200/export/main_May28d_phe_export.csv", row.names = FALSE)


####################
#prepare to export:
####################


all_f <- all_f %>% filter(n_cohort >= 10)

# #cols with counts to pass through the function

#start with n 
cols_n <-  all_f %>% select(starts_with('n')) %>% colnames()

#start with B (age bands)
cols_B <-  all_f %>% select(starts_with('OR_')) %>% colnames()
cols_F <-  all_f %>% select(starts_with('F')) %>% colnames()
cols_o <-  all_f %>% select(starts_with('ob')) %>% colnames()
cols_c <-  all_f %>% select(starts_with('con')) %>% colnames()
cols_co <-  all_f %>% select(starts_with('cov')) %>% colnames()

cols <- c(cols_n, cols_B, cols_F, cols_o, cols_c, cols_co)

#exclude- no counts
excl <- c("beta", "beta_unadj_mod", "covid_cases_percent")

cols <- cols[!cols %in% excl]


all_f$nevents_unadj_mod <- as.numeric(all_f$nevents_unadj_mod)


#then round: 
for (i in cols){
  all_f <- fun_mask_round(all_f, i)
}

#set all cols - except cohort- to NA if n < 10
all_f <- all_f %>% mutate(across(.cols=!starts_with('cohort'), ~ifelse(n_cohort_m_r >= 10,., NA )))


#export all dis updates: 
all_f_sm <- all_f %>% select(c('cohort', 'n_cohort_m_r', 
                               starts_with('F'),
                               'median_length_from_first_record', 'mean_length_from_first_record', 
                        'HR',  'beta', 'se', 'pval', 'ci_left', 'ci_right', 'median_survivaltime',
                        'HR_unadj_mod',
                        'median_survivaltime_unadj_mod',
                        'nevents_m_r',
                        'covid_cases_percent'))


all_f_sm$cohort_n_cohort <- paste0(all_f_sm$cohort, ',', all_f_sm$n_cohort_m_r, ',')
all_f_sm$cohort<- NULL
all_f_sm$n_cohort_m_r<- NULL
all_f_sm$covid_cases_percent_nevents <- paste0(round(all_f_sm$covid_cases_percent, 4), ',', all_f_sm$nevents_m_r)
all_f_sm$covid_cases_percent <- NULL 
all_f_sm$nevents_m_r <- NULL 
all_f_sm$HR_ci_left_ci_right <- paste0(round(all_f_sm$ci_left, 4), ',', round(all_f_sm$ci_right, 4))
all_f_sm$ci_left <- NULL
all_f_sm$ci_right <- NULL
all_f_sm$beta_se <- paste0(round(all_f_sm$beta, 4), ',', round(all_f_sm$se, 4))
all_f_sm$beta <- NULL
all_f_sm$se <- NULL
all_f_sm$median_survivaltime_adj_unadj  <- paste0(round(all_f_sm$median_survivaltime,4), ',', round(all_f_sm$median_survivaltime_unadj_mod, 4))
all_f_sm$median_survivaltime <- NULL
all_f_sm$median_survivaltime_unadj_mod <- NULL
all_f_sm$mean_median_length_from_first_record <- paste0(round(all_f_sm$mean_length_from_first_record,4), ',', round(all_f_sm$median_length_from_first_record, 4))
all_f_sm$mean_length_from_first_record <- NULL
all_f_sm$median_length_from_first_record <- NULL

#export small set as pilot list or all except those -examples: 

all_f_sm <- all_f_sm %>% relocate(cohort_n_cohort, covid_cases_percent_nevents)

# split: saves files in results/export (see path in function split_into_1k) 
split_into_1k_new(all_f_sm, 6, 'main', '_May28b_')



#########################################################
##export main -c - survival time in covid cases 
##########################################################

all_f <- all_f %>% filter(n_cohort >= 10)

# #cols with counts to pass through the function

#start with n 
all_f_s <-  all_f %>% select(cohort, HR, pval,
                            median_survivaltime_covid_case,
                            median_survivaltime_covid_control,
                            HR_unadj_mod,pval_unadj_mod,
                            median_survivaltime_covid_case_unadj,
                            median_survivaltime_covid_control_unadj)


write.csv(all_f_s, row.names = FALSE, "results/v200/export/main_May28c_phe.csv")

