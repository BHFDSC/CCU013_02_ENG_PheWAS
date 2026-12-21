
###########functions in MM 

#get atlascodes (nodes) for MM analysis
# input: table that contain atlascode column (e.g. table with events)
get_nodes_atlascodes_from_table <- function(tablename){
  
  sql = paste0("
SELECT DISTINCT(p.atlascode)
FROM DB_COLLAB.", tablename, " p, DB_COLLAB.TABLE_LKP_PHEV200_PHEDICT l 
WHERE l.atlascode = p.atlascode 
and l.f_disease_node = 1
and l.type = 1
")
  
  phenotypes <- DBI::dbGetQuery(con, sql)
  phenotypes <- phenotypes$atlascode
  return(phenotypes)
}

count_MM <- function(p, tablename){
  
  #'description:
  #subquery: gives the population of patients with an index disease
  #outer query: counts unique patients from those per atlascode (these are the co-occurring diseases) 
  #unrolled_first already has time restrictions
  
  #@param p -string
  #@param tablename -string
  
  #'usage:
  #'count_MM('X938_4_1', 'TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP')
  #' 
  
  if (MM_phe){
    
    print(paste0("Extracting data for ", p))
    
    sql = paste0("SELECT '", p,"' as index_dis, count(distinct(t1.person_id_deid)) as n_indiv, t1.atlascode 
                 from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t1, 
                 DB_COLLAB.TABLE_LKP_PHEV200_PHEDICT t3
                 where t1.atlascode = t3.atlascode 
                 and t3.type = 1
                 and t3.f_disease_node = 1
                 and t1.person_id_deid in 
                 (select t2.person_id_deid
                  from DB_COLLAB.", tablename, " t2
                  INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
                  ON t2.person_id_deid = s.NHS_NUMBER_DEID
                  where atlascode ='", p,"'
                  AND s.SEX IN (1,2) 
                  AND s.IMD_quintile not like ('Unknown%')
                  AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                  GROUP BY t2.person_id_deid, t2.atlascode, s.dob) 
                 group by t1.atlascode")
    
    
  } else if(MM_cov_cohorts){
    
    sql = paste0("SELECT '", p,"' as index_dis, count(distinct(t1.person_id_deid)) as n_indiv, t1.atlascode 
                 from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t1, 
                 DB_COLLAB.TABLE_LKP_PHEV200_PHEDICT t3
                 where t1.atlascode = t3.atlascode 
                 and t3.type = 1
                 and t3.f_disease_node = 1
                 and t1.person_id_deid in 
                (select d.person_id_deid 
                 FROM DB_COLLAB.", tablename, " d
                 INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
                 ON d.person_id_deid = s.NHS_NUMBER_DEID
                 where d.covid_cohort ='", p,"'
                 AND s.SEX IN (1,2) 
                 AND s.IMD_quintile not like ('Unknown%')
                 AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                 GROUP BY d.person_id_deid, d.covid_cohort, s.dob)
                group by t1.atlascode") 
    
  } else if(MM_cov_hosp){
    
    sql = paste0("SELECT '", p,"' as index_dis, count(distinct(t1.person_id_deid)) as n_indiv, t1.atlascode 
                 from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP t1, 
                 DB_COLLAB.TABLE_LKP_PHEV200_PHEDICT t3
                 where t1.atlascode = t3.atlascode 
                 and t3.type = 1
                 and t3.f_disease_node = 1
                 and t1.person_id_deid in 
                (select d.person_id_deid 
                 FROM DB_COLLAB.", tablename, " d
                 INNER JOIN DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH s
                 ON d.person_id_deid = s.NHS_NUMBER_DEID
                 where d.atlascode ='", p,"'
                 AND s.SEX IN (1,2) 
                 AND s.IMD_quintile not like ('Unknown%')
                 AND s.age_23_01_2020 >= 0 and s.age_23_01_2020 <= 100
                 GROUP BY d.person_id_deid, d.atlascode, s.dob)
                group by t1.atlascode") 
  
  }
    
  df <- DBI::dbGetQuery(con, sql)
  
}

phe_comorb_sort <- function(count_MM_out) {
  
  #'description:
  # sort co-occurring diseases and only keeps pairs with 10 or more people
  
  #@param df (output from count_MM)
  
  #'usage:
  #'phe_comorb_sort(res_MM_ma[[x]])
  
  index_dis<- count_MM_out$index_dis[1]
  
  count_MM_out$n_indiv<- as.numeric(count_MM_out$n_indiv)
  count_MM_out<- count_MM_out[order(-count_MM_out$n_indiv),]
  
  #####if not restricted it will return long tail: 

  count_MM_out_sorted <- count_MM_out
  #########
  
  # list will have na if it gets top 50 and there are less than 50 atlascodes (co-occ diseases) available - 
  # exclude these rows with na if select only a small set (e.g. 50 above old example)
  count_MM_out_sorted <- count_MM_out_sorted[complete.cases(count_MM_out_sorted), ]
  
  #DROP XROOT - just in case 
  count_MM_out_sorted <- count_MM_out_sorted %>% filter(atlascode != 'XROOT')
  
  #restrict to comorbidities with at least 10 cases
  count_MM_out_sorted <- count_MM_out_sorted %>% filter(n_indiv >=10)
  
  #for cov syndromes that do not exist in t0 gable for cooc dis  
  if (nrow(count_MM_out_sorted) == 0){
   
     count_MM_out_sorted <- count_MM_out_sorted %>% add_row(index_dis = index_dis, atlascode = index_dis, n_indiv = 0)  
  }
  
  return(count_MM_out_sorted)
  
}
