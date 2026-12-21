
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
  df_res <- data.frame(matrix(nrow = 1, ncol=208))
  colnames(df_res) <- c("cohort", "sex_flag","n_cohort", "mod_follow_up",
                        "F0_9_male","F0_9_female", "F10_19_male", "F10_19_female", "F20_29_male", "F20_29_female", "F30_39_male", "F30_39_female", 
                        "F40_49_male", "F40_49_female", "F50_59_male", "F50_59_female", "F60_69_male", "F60_69_female", "F70_79_male", "F70_79_female", 
                        "F80_89_male", "F80_89_female", "F90p_male", "F90p_female",
                        "B0_9_male","B0_9_female", "B10_19_male", "B10_19_female", "B20_29_male", "B20_29_female", "B30_39_male", "B30_39_female", 
                        "B40_49_male", "B40_49_female", "B50_59_male", "B50_59_female", "B60_69_male", "B60_69_female", "B70_79_male", "B70_79_female", 
                        "B80_89_male", "B80_89_female", "B90p_male", "B90p_female",
                        "prev_pop", "ci_left_prev_pop", "ci_right_prev_pop", 
                        "mean_age","Q25", "Q75", "median_age",
                        "IQR_age", "age_under1month_perc", "age_under1_perc", "age_between1019_perc","age_under18_perc",
                        "mean_age_baseline", "IQR_age_baseline", "median_age_baseline",
                        "mean_length_from_first_record", "sd_length_from_first_record", "median_length_from_first_record", "IQR_length_from_first_record",
                        "n_females", 'female_percent', "prev_fem", "ci_left_prev_fem", "ci_right_prev_fem", "mean_age_f",
                        "n_males", "male_percent", "prev_male", "ci_left_prev_male", "ci_right_prev_male","mean_age_m",
                        "prev_sex_ratio", "ci_left_prev_sex_ratio", "ci_right_prev_sex_ratio", 
                        "n_5_asi_ab", "prev_5_asi_ab","ci_left_prev_5_asi_ab","ci_right_prev_5_asi_ab",
                        "n_5_bla_bb", "prev_5_bla_bb","ci_left_prev_5_bla_bb","ci_right_prev_5_bla_bb",
                        "n_5_mix",  "prev_5_mix","ci_left_prev_5_mix","ci_right_prev_5_mix",
                        "n_5_oth_eth", "prev_5_oth_eth", "ci_left_prev_5_oth_eth", "ci_right_prev_5_oth_eth",
                        "n_5_unkn",  "prev_5_unkn","ci_left_prev_5_unkn", "ci_right_prev_5_unkn", 
                        "n_5_whi",  "prev_5_whi","ci_left_prev_5_whi","ci_right_prev_5_whi",
                        "prev_ethn_ratio_5_asi_ab_whi", "ci_left_prev_ethn_ratio_5_asi_ab_whi","ci_right_prev_ethn_ratio_5_asi_ab_whi", 
                        "prev_ethn_ratio_5_bla_bb_whi", "ci_left_prev_ethn_ratio_5_bla_bb_whi","ci_right_prev_ethn_ratio_5_bla_bb_whi",
                        "n_11_bangl", "prev_11_bangl","ci_left_prev_11_bangl","ci_right_prev_11_bangl",
                        "n_11_bla_af", "prev_11_bla_af","ci_left_prev_11_bla_af","ci_right_prev_11_bla_af",
                        "n_11_bla_ca", "prev_11_bla_ca","ci_left_prev_11_bla_ca","ci_right_prev_11_bla_ca",
                        "n_11_chi",  "prev_11_chi","ci_left_prev_11_chi","ci_right_prev_11_chi",
                        "n_11_ind",  "prev_11_ind","ci_left_prev_11_ind","ci_right_prev_11_ind",
                        "n_11_mix",  "prev_11_mix","ci_left_prev_11_mix","ci_right_prev_11_mix",
                        "n_11_pak",  "prev_11_pak","ci_left_prev_11_pak","ci_right_prev_11_pak",
                        "n_11_oth_asi", "prev_11_oth_asi", "ci_left_prev_11_oth_asi", "ci_right_prev_11_oth_asi",
                        "n_11_oth_bl", "prev_11_oth_bl", "ci_left_prev_11_oth_bl", "ci_right_prev_11_oth_bl",
                        "n_11_oth_eth", "prev_11_oth_eth", "ci_left_prev_11_oth_eth", "ci_right_prev_11_oth_eth",
                        "n_11_unkn",  "prev_11_unkn","ci_left_prev_11_unkn", "ci_right_prev_11_unkn", 
                        "n_11_whi",  "prev_11_whi","ci_left_prev_11_whi","ci_right_prev_11_whi",
                        "prev_ethn_ratio_11_bangl_whi", "ci_left_prev_ethn_ratio_11_bangl_whi","ci_right_prev_ethn_ratio_11_bangl_whi", 
                        "prev_ethn_ratio_11_chi_whi", "ci_left_prev_ethn_ratio_11_chi_whi","ci_right_prev_ethn_ratio_11_chi_whi",
                        "prev_ethn_ratio_11_ind_whi", "ci_left_prev_ethn_ratio_11_ind_whi","ci_right_prev_ethn_ratio_11_ind_whi",
                        "prev_ethn_ratio_11_pak_whi", "ci_left_prev_ethn_ratio_11_pak_whi","ci_right_prev_ethn_ratio_11_pak_whi",
                        "prev_ethn_ratio_11_bla_af_whi", "ci_left_prev_ethn_ratio_11_bla_af_whi","ci_right_prev_ethn_ratio_11_bla_af_whi",
                        "prev_ethn_ratio_11_bla_ca_whi", "ci_left_prev_ethn_ratio_11_bla_ca_whi","ci_right_prev_ethn_ratio_11_bla_ca_whi",
                        "n_imd1", "prev_imd1", "ci_left_prev_imd1", "ci_right_prev_imd1", 
                        "n_imd2", "prev_imd2", "ci_left_prev_imd2", "ci_right_prev_imd2",
                        "n_imd3","prev_imd3","ci_left_prev_imd3", "ci_right_prev_imd3",
                        "n_imd4","prev_imd4","ci_left_prev_imd4", "ci_right_prev_imd4",
                        "n_imd5","prev_imd5","ci_left_prev_imd5","ci_right_prev_imd5",
                        "prev_imd_ratio", "ci_left_prev_imd_ratio", "ci_right_prev_imd_ratio",
                        "covid_cases", "covid_cases_male", "covid_cases_fem", "covid_cases_percent",
                        "obs_deaths_1y",
                        "SMR_prev_hosp", "ci_left_SMR_prev_hosp", "ci_right_SMR_prev_hosp", 
                        "abs_mort_1y", "ci_left_abs_mort_1y", "ci_right_abs_mort_1y")
  
  #45 extra columns related to stand prevalence added below (all end *_stand)
  
  df_res$cohort <- p
  print(p)
  
  # create df_res for results
  
  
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
      INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH c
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
                HAVING MIN(d.date) <= to_date('2021-11-30', 'yyyy-MM-dd') 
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
    
    
    #counts at first event: 
    #this adds counts per band to df_res 
    df_res <- fun_n_cohort_age_sex_bands_first_date(df, 
                                                    counts, 
                                                    df_res)
    
    
    
    
    #fill with values - table input should have q row per patient - otherwise this needs to be edited
    df_res$covid_cases = nrow(subset(df,covid_case == 1))
    
    df_res$covid_cases_male = nrow(subset(df, (covid_case == 1 & sex == 1)))
    df_res$covid_cases_fem = nrow(subset(df, (covid_case == 1 & sex == 2)))
      
    df_res$n_cohort=length(unique(df[,'person_id_deid']))
    df_res$covid_cases_percent = (df_res$covid_cases/df_res$n_cohort) * 100

    prev_scale <- 10^6
    

    ##All in prev_pop regardless of sex_flag
    deno_prev_pop <- den_pop


    #calculate general prevalence (using sex_flag and denos)
    df_res <- fun_prev_pop(df_res, 
                              deno_prev_pop, 
                              prev_scale)
    
    
   
    
    # #calculate standprevalence
    df_res <- fun_stand_prev_pop(df,
                                    counts,
                                    esp_10y,
                                    df_res,
                                    prev_scale)
    
    #other estimates
    df_res$n_males <- nrow(subset(df, sex == 1))
    df_res$n_females <-  nrow(subset(df, sex == 2))
    
    df_res$female_percent <- (df_res$n_females/df_res$n_cohort) * 100
    df_res$male_percent <- (df_res$n_males/df_res$n_cohort) * 100
    
    df_res$mean_age = mean(df$age)
    
    df_res$mean_age_m = mean(df$age[df$sex==1])
    df_res$mean_age_f = mean(df$age[df$sex==2])
    
    df_res$median_age = median(df$age)
    df_res$IQR_age = IQR(df$age)
    df_res$age_under18_perc = (length(which(df$age <= 18))/df_res$n_cohort)*100
    df_res$age_between1019_perc = (length(which(df$age <= 19 & df$age >= 10))/df_res$n_cohort)*100
    df_res$age_under1_perc = (length(which(df$age <=  1))/df_res$n_cohort)*100
    df_res$age_under1month_perc = (length(which(df$age <=  0.084))/df_res$n_cohort)*100
    
    #mean age at study start (baseline)
    df$age_start_date <- as.numeric(df$age_start_date)
    df_res$mean_age_baseline <- mean(df$age_start_date)
    df_res$IQR_age_baseline <-IQR(df$age_start_date) 
    #median age at study start (baseline)
    df_res$median_age_baseline<- median(df$age_start_date)
      
    #
    df_res$Q25 <- unname(quantile(df$age))[2]
    df_res$Q75 <- unname(quantile(df$age))[4]
    
    #age_diff
    df_res$mean_length_from_first_record <- mean(df$age_start_date - df$age)
    df_res$sd_length_from_first_record <- sd(df$age_start_date - df$age, na.rm = TRUE)
    
    df_res$median_length_from_first_record <- median(df$age_start_date - df$age)
    df_res$IQR_length_from_first_record <- IQR(df$age_start_date - df$age, na.rm = TRUE)
    
    
    #prev in females or males 
    df_res$prev_fem <- (df_res$n_females/den_female) * prev_scale
    df_res$prev_male <- (df_res$n_males/den_male) * prev_scale
    
    
    #CI
    ci_prev_fem <- ci_prop(df_res$prev_fem, prev_scale, den_female)
    df_res$ci_left_prev_fem <- ci_prev_fem[1]
    df_res$ci_right_prev_fem <- ci_prev_fem[2]
    
    ci_prev_male <- ci_prop(df_res$prev_male, prev_scale, den_male)
    df_res$ci_left_prev_male <- ci_prev_male[1]
    df_res$ci_right_prev_male <- ci_prev_male[2]
    
    
    #prev sex ratio
    df_res$prev_sex_ratio <- (df_res$prev_fem/df_res$prev_male)
    
    ci_prev_sex_ratio <- ci_prev_ratio(df_res$prev_sex_ratio, 
                                          df_res$n_females, den_female, 
                                          df_res$n_males, den_male)
    
    df_res$ci_left_prev_sex_ratio <- ci_prev_sex_ratio[1]
    df_res$ci_right_prev_sex_ratio <- ci_prev_sex_ratio[2]
    
    
    
    #stand_prev_sex_ratio
    df_res <- fun_stand_prev_pop_strata(df,
                                           "sex",
                                           strata = c('1','2'),
                                           counts_sex,
                                           esp10y,
                                           df_res,
                                           prev_scale)
    
    ######imd
    #IMD: 
    #counts in atlascode pop. 
    #1 most deprived
    df_res$n_imd1 <- nrow(subset(df, IMD_quintile == '1'))
    df_res$n_imd2 <- nrow(subset(df, IMD_quintile == '2'))
    df_res$n_imd3 <- nrow(subset(df, IMD_quintile == '3'))
    df_res$n_imd4 <- nrow(subset(df, IMD_quintile == '4'))
    df_res$n_imd5 <- nrow(subset(df, IMD_quintile == '5'))
    
    
    #call function to calculate prev per imd quintile, and the prev ratio
    df_res <- fun_prev_imd(df_res, 
                              den_imd1 = den_imd1, 
                              den_imd2 = den_imd2, 
                              den_imd3 = den_imd3, 
                              den_imd4 = den_imd4, 
                              den_imd5 = den_imd5, 
                              prev_scale)
    
    
    # #stand_prev_per_strata: IMD
    df_res <- fun_stand_prev_pop_strata(df,
                                           "IMD_quintile",
                                           strata = c('1','2','3','4','5'),
                                           counts_IMD_quintile,
                                           esp10y,
                                           df_res,
                                           prev_scale)

    
    ######ethnicity
    #count in atlascode pop

    
    #5
    df_res$n_5_asi_ab <- nrow(subset(df, ethn_5 == 'asi_ab'))
    df_res$n_5_bla_bb <- nrow(subset(df, ethn_5 == 'bla_bb'))
    df_res$n_5_mix <- nrow(subset(df, ethn_5 == 'mix'))
    df_res$n_5_oth_eth <- nrow(subset(df, ethn_5 == 'oth_eth'))
    df_res$n_5_unkn <- nrow(subset(df, ethn_5 == 'unkn'))
    df_res$n_5_whi <- nrow(subset(df, ethn_5 == 'whi'))
    
    #11
    df_res$n_11_bangl <- nrow(subset(df, ethn_11 == 'bangl'))
    df_res$n_11_bla_af <- nrow(subset(df, ethn_11 == 'bla_af'))
    df_res$n_11_bla_ca <- nrow(subset(df, ethn_11 == 'bla_ca'))
    df_res$n_11_chi <- nrow(subset(df, ethn_11 == 'chi'))
    df_res$n_11_ind <- nrow(subset(df, ethn_11 == 'ind'))
    df_res$n_11_mix <- nrow(subset(df, ethn_11 == 'mix'))
    df_res$n_11_pak <- nrow(subset(df, ethn_11 == 'pak'))
    df_res$n_11_oth_asi <- nrow(subset(df, ethn_11 == 'oth_asi'))
    df_res$n_11_oth_bl <- nrow(subset(df, ethn_11 == 'oth_bl'))
    df_res$n_11_oth_eth <- nrow(subset(df, ethn_11 == 'oth_eth'))
    df_res$n_11_unkn <- nrow(subset(df, ethn_11 == 'unkn'))
    df_res$n_11_whi <- nrow(subset(df, ethn_11 == 'whi'))
    
    
    #function to calculate prev etc    
    
    #######
    
    #5- unadjusted: 
    df_res <- fun_prev_eth(df_res, c(den_5_asi_ab, den_5_bla_bb, den_5_mix, den_5_oth_eth, den_5_unkn, den_5_whi), 'ethn_5', prev_scale)


    #5 - stand:
    df_res <- fun_stand_prev_pop_strata(df,
                                        "ethn_5",
                                        strata = c('whi','bla_bb', 'asi_ab'), 
                                        counts_ethn_5,
                                        esp10y,
                                        df_res,
                                        prev_scale)
    #####################
    #11 unadjusted:

    df_res <- fun_prev_eth(df_res,
                          c(den_11_bangl, den_11_bla_af, den_11_bla_ca, 
                            den_11_chi, den_11_ind,
                           den_11_mix, den_11_pak, den_11_oth_asi, 
                           den_11_oth_bla,
                           den_11_oth_eth, den_11_unkn, den_11_whi),
                           'ethn_11',
                           prev_scale)
    
    #11 - stand:
    df_res <- fun_stand_prev_pop_strata(df,
                                        "ethn_11",
                                        strata = c('whi','bangl', 'chi', 'ind', 'pak', 'bla_af', 'bla_ca'), 
                                        counts_ethn_11,
                                        esp10y,
                                        df_res,
                                        prev_scale)
    
    
    #calculate SMR 
    SMRoutput<- get_SMR(df_genpop, df, df_res$sex_flag)
    
    df_res$SMR_prev <- round(SMRoutput[1], 4)
    df_res$ci_left_SMR_prev <- round(SMRoutput[2], 4)
    df_res$ci_right_SMR_prev <- round(SMRoutput[3], 4)
    df_res$obs_deaths_1y <- round(SMRoutput[4], 4)
    
    
    #calculate SMR_prev_hosp (relative to N and deaths of individuals in hospital anytime)
    SMRoutput_hosp<- get_SMR(df_genpop_hosp, df, df_res$sex_flag)
    
    df_res$SMR_prev_hosp <- round(SMRoutput_hosp[1], 4)
    df_res$ci_left_SMR_prev_hosp <- round(SMRoutput_hosp[2], 4)
    df_res$ci_right_SMR_prev_hosp <- round(SMRoutput_hosp[3], 4)
    #df_res$obs_deaths_1y_hosp <- SMRoutput_hosp[4]
    
    
    #1 year absolute mortality
    #n deaths/ N patients
    df_res$abs_mort_1y <- round((df_res$obs_deaths_1y/df_res$n_cohort) * 100, 4)
    #ci
    ci_prev_abs_mort_1y <- ci_prop(df_res$abs_mort_1y, 100, df_res$n_cohort)
    df_res$ci_left_abs_mort_1y <- round(ci_prev_abs_mort_1y[1], 4)
    df_res$ci_right_abs_mort_1y <- round(ci_prev_abs_mort_1y[2], 4)
        
    print(paste0('abs mortality:' , df_res$abs_mort_1y))
    
    print(paste0('SMR:' , df_res$SMR_prev))
    
    print(paste0('SMR_hosp:' , df_res$SMR_prev_hosp))
    
    return(df_res)
 
     
   }
  
  
}


## get glob and call function #################


#####################################################
#get strata spec denos - for crude strat prev
#####################################################

#prep: get strata specific denominators from skinny joined table 
#sex
den_sex_all <- get_denominator_from_table('TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH', 'sex')
den_male <- filter(den_sex_all, sex==1)$n_indiv
den_female <- filter(den_sex_all, sex==2)$n_indiv

den_pop <- den_male + den_female

# #ethnicity: 

#ethnicity  - 5 groups: 
den_ethn_all_5 <- get_denominator_from_table('TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH', 'ethn_5')

den_5_asi_ab <- filter(den_ethn_all_5, ethn_5 =='asi_ab')$n_indiv
den_5_bla_bb <- filter(den_ethn_all_5, ethn_5 =='bla_bb')$n_indiv
den_5_mix <- filter(den_ethn_all_5, ethn_5 =='mix')$n_indiv
den_5_oth_eth <- filter(den_ethn_all_5, ethn_5 =='oth_eth')$n_indiv
den_5_unkn <- filter(den_ethn_all_5, ethn_5 =='unkn')$n_indiv
den_5_whi <- filter(den_ethn_all_5, ethn_5 =='whi')$n_indiv

#ethnicity - 11 groups: 
den_ethn_all_11 <- get_denominator_from_table('TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH', 'ethn_11')

den_11_bangl <- filter(den_ethn_all_11, ethn_11=='bangl')$n_indiv
den_11_bla_af <- filter(den_ethn_all_11, ethn_11=='bla_af')$n_indiv
den_11_bla_ca <- filter(den_ethn_all_11, ethn_11=='bla_ca')$n_indiv
den_11_chi <- filter(den_ethn_all_11, ethn_11=='chi')$n_indiv
den_11_ind <- filter(den_ethn_all_11, ethn_11=='ind')$n_indiv
den_11_mix <- filter(den_ethn_all_11, ethn_11=='mix')$n_indiv
den_11_pak <- filter(den_ethn_all_11, ethn_11=='pak')$n_indiv
den_11_oth_asi <- filter(den_ethn_all_11, ethn_11=='oth_asi')$n_indiv
den_11_oth_bl <- filter(den_ethn_all_11, ethn_11=='oth_bl')$n_indiv
den_11_oth_eth <- filter(den_ethn_all_11, ethn_11=='oth_eth')$n_indiv
den_11_unkn <- filter(den_ethn_all_11, ethn_11=='unkn')$n_indiv
den_11_whi <- filter(den_ethn_all_11, ethn_11=='whi')$n_indiv

#imd: 
den_imd_all <- get_denominator_from_table('TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH', 'IMD_quintile')

den_imd1 <- filter(den_imd_all, IMD_quintile=='1')$n_indiv
den_imd2 <- filter(den_imd_all, IMD_quintile=='2')$n_indiv
den_imd3 <- filter(den_imd_all, IMD_quintile=='3')$n_indiv
den_imd4 <- filter(den_imd_all, IMD_quintile=='4')$n_indiv
den_imd5 <- filter(den_imd_all, IMD_quintile=='5')$n_indiv

print(paste0("Strata specific and general denominators identified"))


##########################################################################
#get table with N counts and N deaths by strata - for SMR
##########################################################################

#this needs to be done only once. 
#Then it is combined with ndeaths in each atlascode in the function get_SMR 
counts <- dbGetQuery(con, "SELECT * FROM DB_COLLAB.TABLE_N_COUNT_GENPOP_STRATAS")
deaths <- dbGetQuery(con, "SELECT * FROM DB_COLLAB.TABLE_DEATH_COUNT_GENPOP_STRATAS")

counts <- dplyr::arrange(counts, age_band_23_01_2020, sex)
deaths <- dplyr::arrange(deaths, age_band_23_01_2020, sex)

df_genpop <- merge(counts, deaths, by = c('age_band_23_01_2020', 'sex'))
df_genpop <- dplyr::rename(df_genpop,n_strata_genpop=n_indiv.x, n_deaths_genpop=n_indiv.y)

#this is used in get_SMR 
#with the ndeaths in the atlascode (from query)
df_genpop$rate_genpop <- (df_genpop$n_deaths/df_genpop$n_strata) 

print(paste0("Counts in general population for SMR"))

######
#same for counts restricted to population who have been in hospital  
#Then it is combined with ndeaths in each atlascode in the function get_SMR 
counts_hosp <- dbGetQuery(con, "SELECT * FROM DB_COLLAB.TABLE_N_COUNT_GENPOP_STRATAS_HOSP")
deaths_hosp <- dbGetQuery(con, "SELECT * FROM DB_COLLAB.TABLE_DEATH_COUNT_GENPOP_STRATAS_HOSP")

counts_hosp <- dplyr::arrange(counts_hosp, age_band_23_01_2020, sex)
deaths_hosp <- dplyr::arrange(deaths_hosp, age_band_23_01_2020, sex)

df_genpop_hosp <- merge(counts_hosp, deaths_hosp, by = c('age_band_23_01_2020', 'sex'))
df_genpop_hosp <- dplyr::rename(df_genpop_hosp,n_strata_genpop=n_indiv.x, n_deaths_genpop=n_indiv.y)

#used in get_SMR 
#with the ndeaths in the atlascode (from query)
df_genpop_hosp$rate_genpop <- (df_genpop_hosp$n_deaths/df_genpop_hosp$n_strata) 

print(paste0("Counts in general population for SMR - hosp only"))


#####################################################
#read standpop - for stand prev (gen and stratified)
#####################################################

esp_10y <- dbGetQuery(con, "SELECT * FROM DB_COLLAB.TABLE_LKP_ESP18Y")
esp_10y <- arrange(esp_10y, AgeGroup, Sex)
esp_10y$ESP <- as.numeric(esp_10y$ESP)
esp_10y$ESP_w <- (esp_10y$ESP/sum(esp_10y$ESP))

##############################################################
# age and sex specif denom for standard prev 
##############################################################

#imd 
counts_IMD_quintile <- data.frame()
for (i in 1:5){
  #print (i)
  df_temp <- get_age_sex_bands_deno_from_table('TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH', 'IMD_quintile', i ) 
  df_temp$IMD_quintile <- i
  counts_IMD_quintile <- rbind(counts_IMD_quintile, df_temp)
}

#ethn_5
counts_ethn_5 <- data.frame()
for (i in c('whi', 'bla_bb', 'asi_ab', 'mix', 'oth_eth', 'unkn')){
  #print (i)
  df_temp <- get_age_sex_bands_deno_from_table('TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH', 'ethn_5', i ) 
  df_temp$ethn_5 <- i
  counts_ethn_5 <- rbind(counts_ethn_5, df_temp)
}


#ethn_11
counts_ethn_11 <- data.frame()
for (i in c('whi',  'bla_af', 'bla_ca', 'bangl', 'chi', 'ind', 'pak', 'mix', 'oth_asi', 'oth_bl', 'oth_eth', 'unkn')){
  #print (i)
  df_temp <- get_age_sex_bands_deno_from_table('TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH', 'ethn_11', i ) 
  df_temp$ethn_11 <- i
  counts_ethn_11 <- rbind(counts_ethn_11, df_temp)
}



##count sex and age band per strata, for stand prevalence 
#sex
#rearrange so 
counts_sex <- data.frame()
for (i in 1:2){
  #print (i)
  df_temp <- get_age_sex_bands_deno_from_table('TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH', 'sex', i ) 
  #df_temp$sex <- i
  counts_sex <- rbind(counts_sex, df_temp)
  #extra steps in this case to build up table with 20 rows as in imd, ethn
  #see fun_stand_prev_ph_pop_strata - for sex and also consistency with the rest 
  
}

counts_sex <- counts_sex %>% arrange(age_band_23_01_2020, sex)
counts_sex$sex_dummy <- 1
  
counts_sex_2 <- counts_sex
counts_sex_2$sex_dummy <- 2
counts_sex <- rbind(counts_sex, counts_sex_2)



##########################################################
#get atlascodes:
##########################################################

#find atlascodes in event table
phenotypes <- get_nodes_atlascodes_from_table('TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')

print(paste0("Got ", length(phenotypes), " phenotypes"))
  
#exclude XROOT - should not go through analysis (gets full catalogue)
phe_exclude <- 'XROOT'
phenotypes <- phenotypes[!phenotypes %in% phe_exclude]

#severity cohort as named in the events table
cov_cohorts <- c('cohort_01', 'cohort_02', 'cohort_03', 'cohort_04')

#test query covid: to run at t2
sql = ("SELECT distinct(atlascode) from DB_COLLAB.TABLE_PHE_COHORT_COVID_HOSP_HES_T3_FIRST")
df_cov_syndromes <- DBI::dbGetQuery(con, sql)

cov_pheno <- df_cov_syndromes$atlascode


#################################
#only one can be TRUE
basic_pipeline <- FALSE
main_phe <- FALSE
main_cov_cohorts <- FALSE
main_cov_hosp <- TRUE

#################################


print(paste0("Querying and running models"))
if (basic_pipeline){
  print('basic pipeline')
  #results <- mclapply(phenotypes, function(i) {run_atlascode_basic(i, 'phedatav5_unrolled_first_sex_dep')})
  results <- lapply(phenotypes, function(i) {run_atlascode_basic(i, 'phedatav5_unrolled_first_sex_dep')})
}else if (main_phe) {
  
  
  
  print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
  
  str_out <- 'phe'
  
  #parameter only relevant for OR and HR - set up here to save as flag 
  #this is reflected in the skinny table used in the query,
  #that should have the end dates and flags for covid infections and death aligned with intended follow up 
  mod_follow_up <- '2021-01-23'
  

  print(str_out)

  
  results <- lapply(phenotypes_HR[1:10], function(i) {run_main(i, 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')})
  
  print(paste0("END: ", Sys.Date(), " ", Sys.time() )) 
  
  saveRDS(results, paste0('results/v200/main_May28g_28_', str_out, '.rds'))
  
  
} else if (main_cov_cohorts){
  
  str_out <- 'cov'
  
  #parameter only relevant for OR and HR - set up here as for phe 
  #severity cohorts derived with 2021-11-30 follow up 
  
  mod_follow_up <- '2021-01-23'
  
  print(str_out)
  
  results <- mclapply(cov_cohorts, function(i) {run_main(i, 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST')}, mc.cores = 3)
  #results <- lapply(cov_cohorts, function(i) {run_main(i, 'TABLE_PHE_COHORT_MOST_SEVERE_COVID_COHORT_EARLIEST')})

  
} else if (main_cov_hosp){
  
  
  #t3: rare covid inflamm phenotypes
  str_out <- 'cov_syndr_t3'
  mod_follow_up <- '2021-11-30'
  #adapt time in query above part of main

  print(str_out)
  
  #results <- mclapply(cov_cohorts, function(i) {run_main(i, 'phe_cohort_covid_hosp_hes')}, mc.cores = 3)
  results <- lapply(cov_pheno, function(i) {run_main(i, 'TABLE_PHE_COHORT_COVID_HOSP_HES_T3_FIRST')})

  
}



output_all <-bind_rows(results)
write.csv(output_all, paste0("results/v200/main_May28f_", str_out, ".csv"), row.names = FALSE)


################################################################################
#From here: Optional - save, explore, export preliminary or full set of results   
################################################################################


####################
#prepare to export d:
####################

main_May28f_cov_nosev_t1$timepoint <- 't1'
main_May28f_cov_nosev_t1$timepoint_date <- '2020-08-01'
main_May28f_cov_nosev_t2$timepoint <- 't2'
main_May28f_cov_nosev_t2$timepoint_date <- '2021-05-01'


all_f <- rbind(main_May28f_cov_nosev_t1, main_May28f_cov_nosev_t2)


####################
#prepare to export d:t3
####################

all_f <- output_all
all_f <- all_f %>% filter(n_cohort >= 10)

all_f$covid_cases <- NULL
all_f$covid_cases_fem <- NULL 
all_f$covid_cases_male <- NULL 
all_f$covid_cases_percent <- NULL 

all_f <- distinct(all_f)


duplicates <- all_f %>%
  group_by(cohort) %>%
  filter(n() > 1) %>%
  ungroup()


#add timepoint info: 
all_f$timepoint <- 't3'
all_f$timepoint_date <- '2021-11-30'

####################
#prepare to export
####################

all_f <- all_f %>% filter(n_cohort >= 10)

# #cols with counts to pass through the function

#start with n 
cols_n <-  all_f %>% select(starts_with('n')) %>% colnames()

#start with B (age bands)
cols_B <-  all_f %>% select(starts_with('B')) %>% colnames()
cols_F <-  all_f %>% select(starts_with('F')) %>% colnames()
cols_o <-  all_f %>% select(starts_with('ob')) %>% colnames()
cols_c <-  all_f %>% select(starts_with('con')) %>% colnames()
cols_co <-  all_f %>% select(starts_with('cov')) %>% colnames()

cols <- c(cols_n, cols_B, cols_F, cols_o, cols_c, cols_co)

#exclude- no counts
excl <- c("beta", "beta_unadj_mod", "covid_cases_percent", "female_percent")

cols <- cols[!cols %in% excl]

#then round: 
for (i in cols){
  all_f <- fun_mask_round(all_f, i)
}


View(all_f)


all_f <- relocate(all_f, cohort, n_cohort_m_r, timepoint, timepoint_date)
#set all cols - except cohort- to NA if n < 10

write.csv(all_f, "results/v200/export/main_May28f_cov_no_sev_t3_export_expandphenos.csv", row.names = FALSE)
