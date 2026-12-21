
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
library('glue')
library('stringr')

#in R Studio Server: 
setwd("path/to/atlas")

getwd()

source("05b_outputs_functions_lists.R")
source("00_atlas_functions.R")
source("00_atlas_MM_functions.R")


#this script has queries to count N people in combination of sets in 2 ways: 

#1:people with co-occurring sets (supersets and other sets)

#2: intersection of 2 sets (organ vs determinants)


#test: 
# query to see sets and table most up to date:
# check table: 
sql = paste0("SELECT * 
     FROM DB_COLLAB.TABLE_LKP_SETS_COMPREHENSIVE_SUPERSETS_V4 d
    limit 5")

sets_check <- DBI::dbGetQuery(con, sql)

#each set and its type:
sql = paste0("SELECT distinct(group_identifier), d.set_type
      FROM DB_COLLAB.TABLE_LKP_SETS_COMPREHENSIVE_SUPERSETS_V4 d")

sets_unique <- DBI::dbGetQuery(con, sql)

#count unique sets
sql = paste0("SELECT count(distinct(group_identifier)), count(distinct(set_type)) 
      FROM DB_COLLAB.TABLE_LKP_SETS_COMPREHENSIVE_SUPERSETS_V4 d")

sets_n <- DBI::dbGetQuery(con, sql)


###########################################################################################
##query to count number of people with atlascodes in co-occuring sets (given as input)
##########################################################################################

pairs_of_sets_cooc <- function(g1, g2){
  
  #'description:
  #'function that obtain the number of people in both sets given as input
  #'sets should exist and defined as such in the table used inside the function
  
  #'param g1 string
  #'param g2 string
  
  #'usage:
  #'pairs_of_sets_cooc('UK_COVID_SHIELDED_03_2020_SINGLES', 'SUPERSET_GENETIC')
  
  query_cooc_sets = glue_sql("SELECT count(distinct(t1.person_id_deid)) as N_indiv, {g1*} as s1, {g2*} as s2
                 from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t1,
                 DB_COLLAB.TABLE_LKP_SETS_COMPREHENSIVE_SUPERSETS_V4 t3
                 where t1.atlascode = t3.atlascode 
                 and t3.group_identifier = {g2*} 
                 and t1.person_id_deid in 
                 (select t2.person_id_deid
                  from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t2
                  INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
                  ON t2.person_id_deid = s.NHS_NUMBER_DEID
                  inner join DB_COLLAB.TABLE_LKP_SETS_COMPREHENSIVE_SUPERSETS_V4 s2
                  on t2.atlascode = s2.atlascode
                  where s.SEX IN (1,2) 
                  AND s.IMD_quintile not like ('Unknown%')
                  AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                  and s2.group_identifier =  {g1*}  
                  GROUP BY t2.person_id_deid, t2.atlascode, s.dob
                  )", .con = con)
  
  
  df_sets<- DBI::dbGetQuery(con, query_cooc_sets)
  
  return(df_sets)
  
  
}

#test1 <- pairs_of_sets_cooc('SUPERSET_MUSCL', 'SUPERSET_MUSCL')
#test <- pairs_of_sets_cooc('SUPERSET_MUSCL', 'SUPERSET_GENETIC')

##create all possible pairs of sets in lkp table 
#create dataframe with all pairs in the group of sets/supersets we want to test
supersets <- c('SUPERSET_INFLAMMATION', 'SUPERSET_DIGESTIVE',
               'DET_STRUCTURAL', 'SUPERSET_MUSCL', 
               'SUPERSET_CVD', 'SUPERSET_INFECTION',
               'ORGAN_BRAIN_MENTAL', 'SUPERSET_NERVOUS', 
               'NEOPLASM_NON_MALIG', 'SUPERSET_CANCER',
               'SUPERSET_GENETIC')


# define combinations of 2
df_all_pairs_supersets <- expand_grid(supersets, supersets)
colnames(df_all_pairs_supersets) <- c("s1", "s2")


#expand with pairs of both the same - equals to people in that set:- done for testing purposes and completeness 
df_all_pairs_supersets_same <- data.frame(matrix(nrow = length(supersets), ncol=2))
colnames(df_all_pairs_supersets_same) <- c("s1", "s2")

df_all_pairs_supersets_same$s1 <- supersets
df_all_pairs_supersets_same$s2 <- supersets

df_all_pairs_supersets <- rbind(df_all_pairs_supersets, df_all_pairs_supersets_same)

#create datafrme for outputs: 
df_all_pairs_supersets_counts <- data.frame()

for (i in 1:nrow(df_all_pairs_supersets)){
  s1 <- df_all_pairs_supersets$s1[i]
  s2 <- df_all_pairs_supersets$s2[i]
  
  print(c(s1, s2))
  
  temp_out <- pairs_of_sets_cooc(s1, s2)
  
  df_all_pairs_supersets_counts <- rbind(df_all_pairs_supersets_counts, temp_out)
  
}


########################
#coo-occ sets when one set is data driven:
########################
pairs_of_sets_cooc_data_driven <- function(g1, g2_data_driven, g2_set_phe){
  
  #'description:
  #'function to obtain the number of people in both sets given as input, when one set is defined data driven
  #'one set should exist and defined as such in the table used inside the function
  #'the data driven set is defined separately 
  
  #'param g1 string
  #'param g2_data_driven string
  #'param g2_set_phe string (list of atlascodes in the data driven set)
  
  #'usage:
  #'pairs_of_sets_cooc_data_driven('SUPERSET_GENETIC', 'RARE_DISEASES_DATA_DRIVEN',
  #'                               df_rare_data_driven$atlascode )
  
  query_cooc_sets = glue_sql("SELECT count(distinct(t1.person_id_deid)) as N_indiv, {g1*} as s1, {g2_data_driven*} as s2
                  from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t1 
                  where t1.atlascode in ({g2_set_phe*}) 
                  and t1.person_id_deid in 
                  (select t2.person_id_deid
                   from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t2
                   INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
                   ON t2.person_id_deid = s.NHS_NUMBER_DEID
                   inner join DB_COLLAB.TABLE_LKP_SETS_COMPREHENSIVE_SUPERSETS_V4 s2
                   on t2.atlascode = s2.atlascode
                   where s.SEX IN (1,2) 
                   AND s.IMD_quintile not like ('Unknown%')
                   AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                   and s2.group_identifier = {g1*}  
                   GROUP BY t2.person_id_deid, t2.atlascode, s.dob
                   )", .con = con)
  
  #single set: 
  #query_cooc_sets = glue_sql("select count(distinct(t2.person_id_deid))
  #                from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t2
  #                INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
  #                ON t2.person_id_deid = s.NHS_NUMBER_DEID
  #                inner join DB_COLLAB.TABLE_LKP_SETS_COMPREHENSIVE_SUPERSETS_V4 s2
  #                on t2.atlascode = s2.atlascode
  #                where s.SEX IN (1,2) 
  #                AND s.IMD_quintile not like ('Unknown%')
  #                AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
  #                and s2.group_identifier = {g1*}  
  #                GROUP BY t2.person_id_deid, t2.atlascode, s.dob", .con = con)
  
  
  df_sets<- DBI::dbGetQuery(con, query_cooc_sets)
  
  return(df_sets)
  
  
}



########################
#coo-occ sets when two sets are data driven:
########################
pairs_of_sets_cooc_two_data_driven <- function(g1_data_driven, g1_set_phe, g2_data_driven, g2_set_phe){
  
  
  #'description:
  #'function to obtain the number of people in both sets given as input, when two sets are defined in a data driven way
  #'the data driven sets are defined separately prior to their use in this function 
  
  #'param g1_data_driven - string
  #'param g1_set_phe - string 
  #'param g2_data_driven - string
  #'param g2_set_phe - string
  
  #'usage: pairs_of_sets_cooc_two_data_driven('RARE_DISEASES_DATA_DRIVEN', df_rare_data_driven$atlascode,
  #'                                          'RARE_DISEASES_DATA_DRIVEN', df_rare_data_driven$atlascode)

  
  query_cooc_sets = glue_sql("SELECT count(distinct(t1.person_id_deid)) as N_indiv, {g1_data_driven*} as s1, {g2_data_driven*} as s2
                  from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t1 
                  where t1.atlascode in ({g2_set_phe*}) 
                  and t1.person_id_deid in 
                  (select t2.person_id_deid
                   from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t2
                   INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
                   ON t2.person_id_deid = s.NHS_NUMBER_DEID
                   inner join DB_COLLAB.TABLE_LKP_SETS_COMPREHENSIVE_SUPERSETS_V4 s2
                   on t2.atlascode = s2.atlascode
                   where s.SEX IN (1,2) 
                   AND s.IMD_quintile not like ('Unknown%')
                   AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                   and s2.atlascode in ({g1_set_phe*})  
                   GROUP BY t2.person_id_deid, t2.atlascode, s.dob
                   )", .con = con)
  
  
  
  df_sets<- DBI::dbGetQuery(con, query_cooc_sets)
  
  return(df_sets)
  
  
}

########################
#creating datadriven sets: 
########################

#diseases freq < 500 per Mill-using results
main_res <- read.csv("results/v200/main_May28_phe.csv")

#subset atlascodes nodes and all n
phenotypes_nodes_dis <- get_nodes_atlascodes_from_table('TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')
phe_nodes <- phenotypes_nodes_dis[phenotypes_nodes_dis %in% main_res$cohort]

#select res nodes for these reagrdless of their n
main_res_nodes <- main_res %>% filter(cohort %in% phe_nodes)

#select diseases with pop_freq > 500 per Mill (N > 28475)
main_res_nodes_rare <- main_res_nodes %>% filter(n_cohort <= 28475)


#create set in same format as the others
df_rare_data_driven <- data.frame(matrix(nrow = nrow(main_res_nodes_rare), ncol=4))
colnames(df_rare_data_driven) <- c('atlascode', 'set_identifier', 'group_identifier', 'set_type')

df_rare_data_driven$set_identifier <- 'RARE_DISEASES_DATA_DRIVEN'
df_rare_data_driven$group_identifier <- 'RARE_DISEASES_DATA_DRIVEN'
df_rare_data_driven$set_type <- 'data_driven'
df_rare_data_driven$atlascode <- main_res_nodes_rare$cohort




#create pairs using data_driven_set to then rbind results below!
superset_pairs_data_driven <-  CJ(supersets, 'RARE_DISEASES_DATA_DRIVEN',  unique = TRUE)
superset_pairs_data_driven <- rename(superset_pairs_data_driven, 's1'= supersets, 's2' = V2)

df_all_pairs_supersets_data_driven <- data.frame(matrix(nrow = nrow(superset_pairs_data_driven), ncol=2))
colnames(df_all_pairs_supersets_data_driven) <- c("s1", "s2")

df_all_pairs_supersets_data_driven$s1 <- superset_pairs_data_driven$s1
df_all_pairs_supersets_data_driven$s2 <- superset_pairs_data_driven$s2

#create datafrme for outputs: 
df_all_pairs_supersets_data_driven_counts <- data.frame()

for (i in 1:nrow(df_all_pairs_supersets_data_driven)){
  s1 <- df_all_pairs_supersets_data_driven$s1[i]
  s2 <- df_all_pairs_supersets_data_driven$s2[i]
  
  print(c(s1, s2))
  
  temp_out <- pairs_of_sets_cooc_data_driven(s1, 'RARE_DISEASES_DATA_DRIVEN', df_rare_data_driven$atlascode )
  
  df_all_pairs_supersets_data_driven_counts <- rbind(df_all_pairs_supersets_data_driven_counts, temp_out)
  
  
}


#sets wo are datadriven: 
cooc_rare_same_data_driven <- pairs_of_sets_cooc_two_data_driven('RARE_DISEASES_DATA_DRIVEN', df_rare_data_driven$atlascode, 'RARE_DISEASES_DATA_DRIVEN', df_rare_data_driven$atlascode)

#append coo-cocc sets and coocsets datadriven: 
df_all_pairs_supersets_counts_all<- rbind(df_all_pairs_supersets_data_driven_counts, df_all_pairs_supersets_counts)
df_all_pairs_supersets_counts_all<- rbind(df_all_pairs_supersets_counts_all, cooc_rare_same_data_driven)

df_all_pairs_supersets_counts_all$pair_type <- 'cooccurring_sets'

#round and save 
df_all_pairs_supersets_counts_all$N_indiv <- as.numeric(df_all_pairs_supersets_counts_all$N_indiv)


cols <- c('N_indiv')

for (i in cols){
  print(i)
  df_all_pairs_supersets_counts_all <- fun_mask_round(df_all_pairs_supersets_counts_all, i)
}


#arrange
df_all_pairs_supersets_counts_all <- arrange(df_all_pairs_supersets_counts_all, desc(N_indiv_m_r))

write.csv(df_all_pairs_supersets_counts_all, 'results/v200/table1/table1_sets_supersets_cooccurring_v4_all.csv', row.names = FALSE)


################################################################################################
#count unique people in atlascodes that are in both sets (in the intersection between two sets), using input sets 
##doing a self-join to check 2 sets 
################################################################################################

pairs_of_sets_intersections <- function(g1, g2){
  
  #'description: function to obtain number of people observed in diseases in the intersection of two sets given as input
  #
  
  #'param g1 string
  #'param g2 string
  
  
  #'usage: pairs_of_sets_intersections_test('INFECTION_OTHER', 'ORGAN_SYSTEMIC')

  query_sets = paste0("select '", g1,"' as s1, 
                '", g2,"' as s2,
               count(distinct(p.person_id_deid)) as N_indiv, 
               count(distinct(s.atlascode)) as N_dis
               from  DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP p 
               inner join DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH  c
               on p.person_id_deid = c.NHS_NUMBER_DEID
               inner join DB_COLLAB.TABLE_LKP_SETS_COMPREHENSIVE_SUPERSETS_V4 s
               on p.atlascode = s.atlascode
               inner join DB_COLLAB.TABLE_LKP_SETS_COMPREHENSIVE_SUPERSETS_V4 s2
               on s.atlascode = s2.atlascode
               where c.age_23_01_2020 >= 0 and c.age_23_01_2020 <= 100
               and c.sex IN (1, 2)
               and c.IMD_quintile not like ('Unknown')
               and s.group_identifier = '", g1,"' 
               and s2.group_identifier = '", g2,"'
               ")
  
  df_sets<- DBI::dbGetQuery(con, query_sets)
  

}

################################
#organs and determinants
################################
organs <-sets_unique %>% filter(str_starts(group_identifier, 'ORGAN_'))
n_organ_sets <- length(unique(organs$group_identifier))

determinants  <-sets_unique %>% filter(set_type == 'Determinants')
n_determinants_sets <- length(unique(determinants$group_identifier))

#create df with sets pairs:
df_all_pairs_sets_o_d <- data.frame(matrix(nrow = n_organ_sets*n_determinants_sets, ncol=2))
colnames(df_all_pairs_sets_o_d) <- c("s1", "s2")
#df_all_pairs_sets_o_d$s1 <-organs$group_identifier    
#df_all_pairs_sets_o_d


#combine each organ set with all determinatn set and create all possible combinations between organs and determinants: 
df_all_pairs_sets_o_d <- CJ(organs$group_identifier, determinants$group_identifier, unique = TRUE)
df_all_pairs_sets_o_d<- rename(df_all_pairs_sets_o_d,  's1' = V1, 's2' = V2)


#to parallel easier:
run_pairs_of_sets_intersections <- function(i, df_all_pairs_sets_o_d){
  
  s1 <- df_all_pairs_sets_o_d$s1[i]
  s2 <- df_all_pairs_sets_o_d$s2[i]
  
  #print(s1)
  #print(s2)
  
  temp_out <- pairs_of_sets_intersections(s1, s2)
  
  
}


print(paste0("START: ", Sys.Date(), " ", Sys.time() ))
all_pairs_intersect_counts <-mclapply(1:nrow(df_all_pairs_sets_o_d), function(i) {run_pairs_of_sets_intersections(i, df_all_pairs_sets_o_d)}, mc.cores = 6)
df_all_pairs_intersect_counts <-bind_rows(all_pairs_intersect_counts)
print(paste0("end: ", Sys.Date(), " ", Sys.time() ))

#round:
df_all_pairs_intersect_counts$N_indiv <- as.numeric(df_all_pairs_intersect_counts$N_indiv)


cols <- c('N_indiv')

for (i in cols){
  print(i)
  df_all_pairs_intersect_counts <- fun_mask_round(df_all_pairs_intersect_counts, i)
}



df_all_pairs_intersect_counts <- arrange(df_all_pairs_intersect_counts, desc(N_indiv_m_r))

#remove this to export as needs rounding
#df_all_pairs_intersect_counts$N_dis <- NULL

df_all_pairs_intersect_counts$pair_type <- 'intersection'

write.csv(df_all_pairs_intersect_counts, 'results/v200/table1/table1_sets_pairs_intersections_v4.csv', row.names = FALSE)


