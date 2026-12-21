


#clear workspace
rm(list=ls())

library("DBI")
library('parallel')
library('survival')
library('data.table')
library('dplyr')
library('tidyr')



#in R Studio Server: 
setwd("path/to/atlas")

getwd()

#con 

source("00_atlas_MM_functions.R")
source("05b_outputs_functions_lists.R")
########
#functions used here:

#n cases and n unique admissions before baseline - grouped by atlascode 
n_n_baseline <- ("SELECT * 
          from DB_COLLAB.TABLE_TMP_PHEDATA_ADMI_BASE c")

df_n_n_baseline <- DBI::dbGetQuery(con, n_n_baseline)

#########################
#n days per admission 
n_days_dur <- ("select *
             from DB_COLLAB.TABLE_PHEDATAV200_ADMI_MEDIAN_DURATION_BEFORE_BASELINE")

df_n_days_dur <- DBI::dbGetQuery(con, n_days_dur)

#combine in one table: 
df_n_n_baseline <- merge(df_n_n_baseline, df_n_days_dur, by = 'atlascode')

#select nodes: 
nodes <- get_nodes_atlascodes_from_table('TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')
  

df_n_cast  <- df_n_n_baseline %>% filter(atlascode %in% nodes)


cols <- c('n_patients_before_baseline', 'n_admissions_before_baseline')
  
  
df_n_cast$n_patients_before_baseline<- as.numeric(df_n_cast$n_patients_before_baseline)
df_n_cast$n_admissions_before_baseline<- as.numeric(df_n_cast$n_admissions_before_baseline)


for (i in cols){
  print(i)
  df_n_cast <- fun_mask_round(df_n_cast, i)
}

write.csv(df_n_cast, 'results/v200/table1/n_hosp_nodes.csv', row.names = FALSE)
