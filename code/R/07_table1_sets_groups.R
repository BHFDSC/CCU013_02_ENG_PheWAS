
#clear workspace
rm(list=ls())

#install.packages("table1")
library("DBI")
library('parallel')
library('data.table')
library('plyr')
library('dplyr')
library('tidyr')
library('table1')

#in R Studio Server: 
setwd("path/to/atlas")

getwd()

source("05b_outputs_functions_lists.R")
source("00_atlas_functions.R")


cols <- c('N_indiv')

query_sets <- ("select s.group_identifier, 
               count(distinct(p.person_id_deid)) as N_indiv
               from  DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP p 
               inner join DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH  c
               on p.person_id_deid = c.NHS_NUMBER_DEID
               inner join DB_COLLAB.TABLE_LKP_SETS_GROUPS s
               on p.atlascode = s.atlascode
               where c.age_23_01_2020 >= 0 and c.age_23_01_2020 <= 100
               and c.sex IN (1, 2)
               and c.IMD_quintile not like ('Unknown') 
               group by s.group_identifier
               order by n_indiv desc")

df_sets<- DBI::dbGetQuery(con, query_sets)

#round: 
df_sets$N_indiv<- as.numeric(df_sets$N_indiv)


for (i in cols){
  print(i)
  df_sets <- fun_mask_round(df_sets, i)
}


write.csv(df_sets, 'results/v200/table1/table1_sets_groups.csv', row.names = FALSE)

