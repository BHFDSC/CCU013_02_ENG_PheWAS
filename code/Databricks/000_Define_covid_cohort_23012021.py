# Databricks notebook source

# MAGIC %md
# MAGIC ### covid19 cohort - in regression models

TABLE_PHE_COHORT = spark.sql("""
SELECT 
    person_id_deid,
    date_first as date_first_event,
    first_event as type_first_event,
    date_death,
    death,
    death_covid,
    datediff(date_death, date_first) as ndaysdeath,
    dob,
    age,
    sex,
    ethnic_group,
    IMD_quintile as IMD,
    CASE
        WHEN ethnic_group = 'White'                              THEN 'White'
        WHEN ethnic_group = 'Asian or Asian British'             THEN 'Asian'
        WHEN ethnic_group = 'Black or Black British'             THEN 'Black'
        WHEN (ethnic_group = 'Mixed'  OR ethnic_group = 'Other' OR ethnic_group = 'Chinese') THEN 'Other'
        ELSE 'Unknown'
      END
      AS ethnicity,
    CASE
      WHEN age >= 0  AND age < 18 THEN '0-18'
      WHEN age >= 18 AND age <= 29 THEN '18-29'
      WHEN age >= 30 AND age <= 49 THEN '30-49'
      WHEN age >= 50 AND age <= 69 THEN '50-69'
      ELSE '70plus'
    END age_group,
    CASE
      WHEN date_death IS NOT NULL AND death_covid = 1 THEN 1
      WHEN date_death IS NOT NULL AND death_covid = 0 AND DATEDIFF(date_death, date_first) <= 28 then 2
      ELSE 0
    END outcome
  FROM 
    DB_COLLAB.TABLE_COVID_EVENTS_DEMOGRAPHICS d
where date_first <= to_date('2021-01-23')
and date_death IS NULL OR date_death <= to_date('2021-01-23')
""")
display(TABLE_PHE_COHORT)


TABLE_PHE_COHORT.write.mode("overwrite").option("overwriteSchema", "true").saveAsTable(
    "DB_COLLAB.TABLE_PHE_COHORT_23012021"
)
