
# MAGIC %md
# MAGIC ###creates table from joining skinny tables and covid19 population - to use in analysis in R
# MAGIC **note:  covid19 infections and outcome 23-01-2020 - 23-01-2021  (1 year period in reg models)**


# MAGIC %md
# MAGIC 2021-01-23 considered as end of follow up, update this value accordingly if follow up is extended
# MAGIC
# MAGIC death_flag: outcome within first year of study 23-01-2020 to 23-01-2021 (for SMR), period considered for the general population and the study population. To modify this period, amend the date related to this flag

# COMMAND ----------

skinny_phe_cohort_1ymort = spark.sql("""
SELECT 
  p.NHS_NUMBER_DEID, 
  p.CATEGORISED_ETHNICITY, 
  p.DATE_OF_BIRTH as dob,
  p.SEX as sex,
  p.AGE_AT_COHORT_START as age_23_01_2020,
  c.date_first_event, 
  c.type_first_event,
  t.IMD_quintile,
  CASE
        WHEN CATEGORISED_ETHNICITY = 'White'                              THEN 'White'
        WHEN CATEGORISED_ETHNICITY = 'Asian or Asian British'             THEN 'Asian'
        WHEN CATEGORISED_ETHNICITY = 'Black or Black British'             THEN 'Black'
        WHEN (CATEGORISED_ETHNICITY = 'Mixed'  OR CATEGORISED_ETHNICITY LIKE 'Other%') THEN 'Other'
        ELSE 'Unknown'
      END
      AS ethnicity,
  CASE
        WHEN AGE_AT_COHORT_START >= 0 AND AGE_AT_COHORT_START < 10 THEN '0-9'
        WHEN AGE_AT_COHORT_START >= 10 AND AGE_AT_COHORT_START < 20 THEN '10-19'
        WHEN AGE_AT_COHORT_START >= 20 AND AGE_AT_COHORT_START < 30 THEN '20-29'
        WHEN AGE_AT_COHORT_START >= 30 AND AGE_AT_COHORT_START < 40 THEN '30-39'
        WHEN AGE_AT_COHORT_START >= 40 AND AGE_AT_COHORT_START < 50 THEN '40-49'
        WHEN AGE_AT_COHORT_START >= 50 AND AGE_AT_COHORT_START < 60 THEN '50-59'
        WHEN AGE_AT_COHORT_START >= 60 AND AGE_AT_COHORT_START < 70 THEN '60-69'
        WHEN AGE_AT_COHORT_START >= 70 AND AGE_AT_COHORT_START < 80 THEN '70-79'
        WHEN AGE_AT_COHORT_START >= 80 AND AGE_AT_COHORT_START < 90 THEN '80-89'
        WHEN AGE_AT_COHORT_START >= 90 AND AGE_AT_COHORT_START <= 100 THEN '90+'
      END
      AS age_band_23_01_2020,
  if(p.NHS_NUMBER_DEID = c.person_id_deid, 1, 0) as covid_case,
  if(p.NHS_NUMBER_DEID = c.person_id_deid, c.date_death, p.DATE_OF_DEATH) as death_date,   
  if(p.NHS_NUMBER_DEID = c.person_id_deid, c.date_first_event, '2020-01-23') as start_date,
  if(p.NHS_NUMBER_DEID = c.person_id_deid, c.age, p.AGE_AT_COHORT_START) as age_start_date,
  Least(
  if(p.NHS_NUMBER_DEID = c.person_id_deid, c.date_death, p.DATE_OF_DEATH), 
  if(p.NHS_NUMBER_DEID = c.person_id_deid, DATE_ADD(c.date_first_event, 366), to_date('2021-01-23', 'yyyy-MM-dd')), 
  to_date('2021-01-23', 'yyyy-MM-dd')) as end_date, 
  if(datediff(to_date('2021-01-23', 'yyyy-MM-dd'), if(p.NHS_NUMBER_DEID = c.person_id_deid, c.date_death, p.DATE_OF_DEATH)) >= 0, 1, 0) as death_flag
FROM 
  DB_COLLAB.TABLE_DP_SKINNY_PATIENT_23_01_2020 p
LEFT JOIN 
  DB_COLLAB.TABLE_PHE_COHORT_23012021 c
ON 
  p.NHS_NUMBER_DEID = c.person_id_deid
LEFT JOIN
  DB_COLLAB.TABLE_PAPER_TABLE_ONE_56MILLION_DENOMINATOR t
ON 
  p.NHS_NUMBER_DEID = t.person_id_deid
  """)
display(skinny_phe_cohort_1ymort)

# COMMAND ----------

skinny_phe_cohort_1ymort.write.mode("overwrite").option(
    "overwriteSchema", "true"
).saveAsTable("DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_2021")


# MAGIC %md
# MAGIC **Add column ethnicity in 5 or 11 groups**


skinny_new_eth = spark.sql("""select s.*, e.ethnicity_11_group, e.ethnicity_5_group,
CASE
        WHEN e.ethnicity_5_group = 'Asian or Asian British' THEN 'asi_ab'
        WHEN e.ethnicity_5_group = 'Black or Black British' THEN 'bla_bb'
        WHEN e.ethnicity_5_group = 'White' THEN 'whi'
        WHEN e.ethnicity_5_group = 'Mixed' THEN 'mix'
        WHEN e.ethnicity_5_group = 'Other Ethnic Group' THEN 'oth_eth'
        WHEN e.ethnicity_5_group = 'Unknown' THEN 'unkn'
      END
      AS ethn_5,
CASE
        WHEN e.ethnicity_11_group = 'Bangladeshi' THEN 'bangl'
        WHEN e.ethnicity_11_group = 'Black African' THEN 'bla_af'
        WHEN e.ethnicity_11_group = 'Black Caribbean' THEN 'bla_ca'
        WHEN e.ethnicity_11_group = 'Chinese' THEN 'chi'
        WHEN e.ethnicity_11_group = 'Indian' THEN 'ind'
        WHEN e.ethnicity_11_group = 'Pakistani' THEN 'pak'
        WHEN e.ethnicity_11_group = 'Mixed' THEN 'mix'
        WHEN e.ethnicity_11_group = 'Other Asian' THEN 'oth_asi'
        WHEN e.ethnicity_11_group = 'Other Black' THEN 'oth_bl'
        WHEN e.ethnicity_11_group = 'Other Ethnic Group' THEN 'oth_eth'
        WHEN e.ethnicity_11_group = 'Unknown' THEN 'unkn'
        WHEN e.ethnicity_11_group = 'White' THEN 'whi'
      END
      AS ethn_11
from DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_2021 s
left join DB_COLLAB.TABLE_ETHNICITY_GRANULAR_PRODDATE e
on s.NHS_NUMBER_DEID = e.NHS_NUMBER_DEID """)


# COMMAND ----------

skinny_new_eth.write.mode("overwrite").option("overwriteSchema", "true").saveAsTable(
    "DB_COLLAB.TABLE_DP_SKINNY_PATIENT2020_PHE_COHORT_JOINED_1YMORT_2021_ETH"
)
