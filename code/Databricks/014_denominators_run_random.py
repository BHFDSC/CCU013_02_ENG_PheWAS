# Databricks notebook source
# MAGIC %md
# MAGIC **Sample the 56 M denominator and count:**
# MAGIC
# MAGIC - observed diseases with at leaset 10 cases in all ages and ages above 18yo (minimun n cases = 10) in all samples
# MAGIC
# MAGIC - observed diseases with at least 100 cases in all ages and all samples
# MAGIC
# MAGIC - observed diseases with at leaset 1000 cases in all ages in all samples
# MAGIC
# MAGIC - observed diseases with at least 10 deaths in all ages and ages above 18yo (minimum n deaths = 10) in all samples
# MAGIC
# MAGIC - observed diseases with at least 100 deaths in all ages and all samples
# MAGIC
# MAGIC - observed diseases with at least 1000 deaths in all ages in all samples

# MAGIC %md
# MAGIC **Set temporal view of all NHS_eids in cohort:**

# COMMAND ----------

spark.sql(f"""CREATE OR REPLACE TEMP VIEW all_ids AS 
           select distinct(NHS_NUMBER_DEID), c.age_23_01_2020, c.death_flag
           from DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH c
           where c.age_23_01_2020 >= 0 and c.age_23_01_2020 <= 100 
           and c.sex in (1,2)
           and c.IMD_quintile not LIKE ('Unknown')""")


# COMMAND ----------

spark.sql(f"""CREATE OR REPLACE TEMP VIEW all_ids_18plus AS  
        select distinct(NHS_NUMBER_DEID), c.age_23_01_2020, c.death_flag
        from DB_COLLAB.TABLE_SKINNY_PHE_COHORT_1YRMORT_ETH c
        where c.age_23_01_2020 >= 18 and c.age_23_01_2020 <= 100 
        and c.sex in (1,2)
        and c.IMD_quintile not LIKE ('Unknown') """)


# MAGIC %md
# MAGIC **Set temporal view of all relevant diseases (nodes)**

# COMMAND ----------

spark.sql(f"""
          CREATE OR REPLACE TEMP VIEW disease_nodes AS
          select distinct(atlascode) 
          from DB_COLLAB.TABLE_LKP_PHEV200_PHEDICT
        where f_disease_node = 1""")


# MAGIC %md
# MAGIC **Create table with IDs randomly sampled for diff denominators**

# COMMAND ----------


def fun_sample_pop(sample_size=500000):

    query = f"""
  select p.NHS_NUMBER_DEID as NHS_NUMBER_DEID, 
  p.age_23_01_2020 as age_23_01_2020,
  p.death_flag as death_flag,
  {sample_size} as denominator_size
  from all_ids p
  inner join (select * from all_ids order by rand() limit {sample_size}) as s 
  on p.NHS_NUMBER_DEID = s.NHS_NUMBER_DEID
  """

    df_out = spark.sql(query)

    return df_out


# COMMAND ----------


def fun_sample_pop_18plus(sample_size=500000):

    query = f"""
    select p.NHS_NUMBER_DEID as NHS_NUMBER_DEID, 
    p.age_23_01_2020 as age_23_01_2020,
    p.death_flag as death_flag,
    {sample_size} as denominator_size
    from all_ids_18plus p
    inner join (select * from all_ids_18plus order by rand() limit {sample_size}) as s 
    on p.NHS_NUMBER_DEID = s.NHS_NUMBER_DEID
    """
    df_out = spark.sql(query)

    return df_out


# COMMAND ----------

df_out1 = fun_sample_pop(sample_size=100)


# COMMAND ----------

df_out1_18plus = fun_sample_pop_18plus(sample_size=100)


# COMMAND ----------

denominator_samples = [
    500000,
    1000000,
    5000000,
    10000000,
    15000000,
    20000000,
    25000000,
    30000000,
    35000000,
    40000000,
    45000000,
    50000000,
    56949933,
]

# COMMAND ----------

from functools import reduce

out_denos_df = reduce(
    lambda x, y: x.union(y),
    [fun_sample_pop(sample_size=s) for s in denominator_samples],
)


# COMMAND ----------

out_denos_df.write.mode("overwrite").option("overwriteschema", "true").saveAsTable(
    "DB_COLLAB.TABLE_RANDOM_DENOMINATORS"
)

# COMMAND ----------

# MAGIC %md
# MAGIC NEW: Add new samples only 3500000, 7000000, 14000000, 28000000

# COMMAND ----------

new_deno_samples = [3500000, 7000000, 14000000, 28000000]

# COMMAND ----------

new_deno_samples

# COMMAND ----------

from functools import reduce

out_new_deno_df = reduce(
    lambda x, y: x.union(y), [fun_sample_pop(sample_size=s) for s in new_deno_samples]
)

# COMMAND ----------

# MAGIC %md
# MAGIC NOTE: to add more samples, pull the total samples now in TABLE_RANDOM_DENOMINATORS_COMB and append new (this is to preserve current samples)

# COMMAND ----------

long_df_deno = spark.sql(f"""select * from DB_COLLAB.TABLE_RANDOM_DENOMINATORS""")

# COMMAND ----------

deno_all_comb = long_df_deno.union(out_new_deno_df)

# COMMAND ----------

deno_all_comb.write.mode("overwrite").option("overwriteschema", "true").saveAsTable(
    "DB_COLLAB.TABLE_RANDOM_DENOMINATORS_COMB"
)

# COMMAND ----------

# MAGIC %md
# MAGIC For 18plus:

# COMMAND ----------

from functools import reduce

out_df_denos_18plus = reduce(
    lambda x, y: x.union(y),
    [fun_sample_pop_18plus(sample_size=s) for s in denominator_samples],
)

# COMMAND ----------

out_df_denos_18plus.write.mode("overwrite").option(
    "overwriteschema", "true"
).saveAsTable("DB_COLLAB.TABLE_RANDOM_DENOMINATORS_18PLUS")

# COMMAND ----------

# MAGIC %md
# MAGIC **Long tail**
# MAGIC
# MAGIC Function to count N diseases in each sample with at lease 10 people
# MAGIC
# MAGIC Returns diseases and N people per sample
# MAGIC
# MAGIC It creates the table TABLE_DENO_N_DISEASE_CASES and TABLE_DENO_N_DISEASE_CASES_18PLUS
# MAGIC
# MAGIC This has all diseases and N cases identified in every sample
# MAGIC
# MAGIC In R:
# MAGIC
# MAGIC -Count N disease per sample (to summarise sample)
# MAGIC
# MAGIC -diseases and counts for long tail in samples
# MAGIC

# COMMAND ----------

# MAGIC %md
# MAGIC Expanding with similar function that counts N diseases in each sample with at least 1000 cases
# MAGIC
# MAGIC -Returns diseases and number of people per sample
# MAGIC
# MAGIC -It creates the table denominator_n_disease_cases1000

# COMMAND ----------


def fun_sample_pop_n_disease_cases(sample_size=500000):

    query = f"""
    select distinct(p.atlascode) as atlascode, 
    count(distinct(p.person_id_deid)) as n_indiv, 
    {sample_size} as denominator_size
    from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP  p 
    inner join disease_nodes d
    on p.atlascode = d.atlascode
    inner join (select * from DB_COLLAB.TABLE_RANDOM_DENOMINATORS_COMB where denominator_size =  {sample_size}) as s 
    on p.person_id_deid = s.NHS_NUMBER_DEID
    group by p.atlascode
    having count(distinct(p.person_id_deid)) > 9 
    """

    df_out = spark.sql(query)

    return df_out


# COMMAND ----------


def fun_sample_pop_n_disease_cases_18plus(sample_size=500000):

    query = f"""
    select distinct(p.atlascode) as atlascode, 
    count(distinct(p.person_id_deid)) as n_indiv,
    {sample_size} as denominator_size
    from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP  p 
    inner join disease_nodes d
    on p.atlascode = d.atlascode
    inner join (select * from DB_COLLAB.TABLE_RANDOM_DENOMINATORS_18PLUS where denominator_size = {sample_size}) as s 
    on p.person_id_deid = s.NHS_NUMBER_DEID
    group by p.atlascode
    having count(distinct(p.person_id_deid)) > 9
    """
    df_out = spark.sql(query)

    return df_out


# COMMAND ----------


def fun_sample_pop_n_disease_cases_1000(sample_size=500000):

    query = f"""
    select distinct(p.atlascode) as atlascode, 
    count(distinct(p.person_id_deid)) as n_indiv,   
    {sample_size} as denominator_size
    from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP  p 
    inner join disease_nodes d
    on p.atlascode = d.atlascode        
    inner join (select * from DB_COLLAB.TABLE_RANDOM_DENOMINATORS where denominator_size =  {sample_size}) as s 
    on p.person_id_deid = s.NHS_NUMBER_DEID
    group by p.atlascode
    having count(distinct(p.person_id_deid)) > 999    
    """

    df_out = spark.sql(query)

    return df_out


# COMMAND ----------


def fun_sample_pop_n_disease_cases_100(sample_size=500000):

    query = f"""
    select distinct(p.atlascode) as atlascode, 
    count(distinct(p.person_id_deid)) as n_indiv,   
    {sample_size} as denominator_size
    from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP  p 
    inner join disease_nodes d
    on p.atlascode = d.atlascode        
    inner join (select * from DB_COLLAB.TABLE_RANDOM_DENOMINATORS where denominator_size =  {sample_size}) as s 
    on p.person_id_deid = s.NHS_NUMBER_DEID
    group by p.atlascode
    having count(distinct(p.person_id_deid)) > 99    
    """
    df_out = spark.sql(query)

    return df_out


# COMMAND ----------

# MAGIC %md
# MAGIC this creates a list with interval of 500k
# MAGIC
# MAGIC denominator_samples  = list(range(500000,
# MAGIC                                   57500000,
# MAGIC                                    500000))

# COMMAND ----------

denominator_samples[0]

# COMMAND ----------

exampl100 = fun_sample_pop_n_disease_cases_100(sample_size=denominator_samples[1])

# COMMAND ----------

out_0 = fun_sample_pop_n_disease_cases(sample_size=denominator_samples[0])

# MAGIC %md
# MAGIC **run all**:

# COMMAND ----------

all_denominator_samples = denominator_samples + new_deno_samples

# COMMAND ----------

all_denominator_samples

# COMMAND ----------

from functools import reduce

out_df = reduce(
    lambda x, y: x.union(y),
    [fun_sample_pop_n_disease_cases(sample_size=s) for s in all_denominator_samples],
)

# COMMAND ----------

from pyspark.sql.functions import countDistinct

out_df.select(countDistinct("denominator_size")).show()

# COMMAND ----------

out_df.write.mode("overwrite").option("overwriteSchema", "true").saveAsTable(
    "DB_COLLAB.TABLE_DENO_N_DISEASE_CASES"
)


# COMMAND ----------

# MAGIC %md
# MAGIC **Older than 18:**

# COMMAND ----------

from functools import reduce

out_denos_df_18plus = reduce(
    lambda x, y: x.union(y),
    [fun_sample_pop_n_disease_cases_18plus(sample_size=s) for s in denominator_samples],
)

# COMMAND ----------

out_denos_df_18plus.write.mode("overwrite").option(
    "overwriteSchema", "true"
).saveAsTable("DB_COLLAB.TABLE_DENO_N_DISEASE_CASES_18PLUS")


# COMMAND ----------

# MAGIC %md
# MAGIC **Diseases with n cases > 99**

# COMMAND ----------

from functools import reduce

out_df_denos_100 = reduce(
    lambda x, y: x.union(y),
    [fun_sample_pop_n_disease_cases_100(sample_size=s) for s in denominator_samples],
)
out_df_denos_100.write.mode("overwrite").option("overwriteSchema", "true").saveAsTable(
    "DB_COLLAB.TABLE_DENO_N_DISEASE_CASES_100"
)

# COMMAND ----------

# MAGIC %md
# MAGIC **Diseases with n cases > 999**

# COMMAND ----------

from functools import reduce

out_df_denos_1000 = reduce(
    lambda x, y: x.union(y),
    [fun_sample_pop_n_disease_cases_1000(sample_size=s) for s in denominator_samples],
)

# COMMAND ----------

out_df_denos_1000.write.mode("overwrite").option("overwriteSchema", "true").saveAsTable(
    "DB_COLLAB.TABLE_DENO_N_DISEASE_CASES_1000"
)

# COMMAND ----------

denominator_samples[0]

# COMMAND ----------

ex1 = fun_sample_pop_n_disease_cases_1000(sample_size=denominator_samples[0])

# COMMAND ----------

display(ex1)


# COMMAND ----------

# MAGIC %md
# MAGIC **output 1:** Number diseaess in at least 10 people for each sample size:  (create output in R)

# COMMAND ----------

# MAGIC %md
# MAGIC
# MAGIC **Deaths:**
# MAGIC - count N diseases with at least 10 deaths per sample in one year (23-01-2020 to 23-01-2021) in all ages at baseline
# MAGIC
# MAGIC Note using death_flag, consistent with SMR and abs_mort and has deaths in one year.
# MAGIC
# MAGIC HR also has follow up up to 23-01-2021
# MAGIC

# COMMAND ----------

# MAGIC %md
# MAGIC adding function to count N diseases with N deaths > 999

# COMMAND ----------

sample_size = 500000

# COMMAND ----------


def fun_sample_pop_n_disease_deaths(sample_size=500000):

    query = f"""
  select distinct(p.atlascode) as atlascode, 
  count(distinct(p.person_id_deid)) as n_deaths, 
  {sample_size} as denominator_size 
  from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP p
  inner join disease_nodes d
  on p.atlascode = d.atlascode 
  inner join (select * from DB_COLLAB.TABLE_RANDOM_DENOMINATORS where denominator_size = {sample_size}) as s
  on p.person_id_deid = s.NHS_NUMBER_DEID
  where s.death_flag = 1
  group by p.atlascode
  having count(distinct(p.person_id_deid)) > 9
  """

    out_n_dis_death = spark.sql(query)

    return out_n_dis_death


# COMMAND ----------


def fun_sample_pop_n_disease_deaths_1000(sample_size=500000):

    query = f"""
    select
    distinct(p.atlascode) as atlascode, 
    count(distinct(p.person_id_deid)) as n_deaths,  
    {sample_size} as denominator_size 
    from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP p
    inner join disease_nodes d
    on p.atlascode = d.atlascode 
    inner join (select * from DB_COLLAB.TABLE_RANDOM_DENOMINATORS where denominator_size = {sample_size}) as s
    on p.person_id_deid = s.NHS_NUMBER_DEID
    where s.death_flag = 1  
    group by p.atlascode
    having count(distinct(p.person_id_deid)) > 999
    """

    out_n_dis_death = spark.sql(query)

    return out_n_dis_death


# COMMAND ----------


def fun_sample_pop_n_disease_deaths_100(sample_size=500000):

    query = f"""
    select
    distinct(p.atlascode) as atlascode, 
    count(distinct(p.person_id_deid)) as n_deaths,
    {sample_size} as denominator_size 
    from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP p
    inner join disease_nodes d
    on p.atlascode = d.atlascode 
    inner join (select * from DB_COLLAB.TABLE_RANDOM_DENOMINATORS where denominator_size = {sample_size}) as s
    on p.person_id_deid = s.NHS_NUMBER_DEID
    where s.death_flag = 1
    group by p.atlascode
    having count(distinct(p.person_id_deid)) > 99
    """

    out_n_dis_death = spark.sql(query)

    return out_n_dis_death


# COMMAND ----------


def fun_sample_pop_n_disease_deaths_18plus(sample_size=500000):

    query = f"""
    select
    distinct(p.atlascode) as atlascode, 
    count(distinct(p.person_id_deid)) as n_deaths,
    {sample_size} as denominator_size 
    from DB_COLLAB.TABLE_PHEDATAV200_UNROLLED_FIRST_SEX_DEP p
    inner join disease_nodes d
    on p.atlascode = d.atlascode 
    inner join (select * from DB_COLLAB.TABLE_RANDOM_DENOMINATORS_18PLUS where denominator_size = {sample_size}) as s
    on p.person_id_deid = s.NHS_NUMBER_DEID
    where s.death_flag = 1
    group by p.atlascode
    having count(distinct(p.person_id_deid)) > 9

    """

    out_n_dis_death = spark.sql(query)

    return out_n_dis_death


# COMMAND ----------

from functools import reduce

out_df_death = reduce(
    lambda x, y: x.union(y),
    [fun_sample_pop_n_disease_deaths(sample_size=s) for s in denominator_samples],
)


# COMMAND ----------

out_df_death.write.mode("overwrite").saveAsTable(
    "DB_COLLAB.TABLE_DENO_N_DISEASE_DEATHS"
)

# COMMAND ----------

from functools import reduce

out_df_death_18plus = reduce(
    lambda x, y: x.union(y),
    [
        fun_sample_pop_n_disease_deaths_18plus(sample_size=s)
        for s in denominator_samples
    ],
)

# COMMAND ----------

out_df_death_18plus.write.mode("overwrite").saveAsTable(
    "DB_COLLAB.TABLE_DENO_N_DISEASE_DEATHS_18PLUS"
)

# COMMAND ----------

denominator_samples

# COMMAND ----------

# MAGIC %md
# MAGIC **Disease with n deaths > 99**:

# COMMAND ----------

from functools import reduce

out_df_death_100 = reduce(
    lambda x, y: x.union(y),
    [fun_sample_pop_n_disease_deaths_100(sample_size=s) for s in denominator_samples],
)
out_df_death_100.write.mode("overwrite").saveAsTable(
    "DB_COLLAB.TABLE_DENO_N_DISEASE_DEATHS_100"
)

# COMMAND ----------

from functools import reduce

out_deaths_1000 = reduce(
    lambda x, y: x.union(y),
    [fun_sample_pop_n_disease_deaths_1000(sample_size=s) for s in denominator_samples],
)

# COMMAND ----------

out_deaths_1000.write.mode("overwrite").saveAsTable(
    "DB_COLLAB.TABLE_DENO_N_DISEASE_DEATHS_1000"
)
