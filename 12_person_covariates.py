# 12: person-level covariates for the 11,788 persons in the lrWGS cohort (age, sex, predicted ancestry). Person-level output stays on the Workbench; only masked aggregates are printed.
import os,sys,glob; HERE=os.path.dirname(os.path.abspath(__file__))+"/"; sys.path.insert(0,HERE); from config import OUT
import numpy as np,pandas as pd
from google.cloud import bigquery
DS=os.path.expanduser("~/workspace/vwb-aou-datasets-controlled-v9/"); H=os.path.expanduser("~")
pers=[int(l.strip()) for l in open(H+"/trgt_parsed/persons.txt")]
c=bigquery.Client(project=os.environ["GOOGLE_CLOUD_PROJECT"]); cdr=os.environ["WORKSPACE_CDR"]
dm=c.query("SELECT person_id,year_of_birth,sex_at_birth_concept_id FROM %s.person WHERE person_id IN UNNEST(@ids)"%cdr,job_config=bigquery.QueryJobConfig(query_parameters=[bigquery.ArrayQueryParameter("ids","INT64",pers)])).to_dataframe()
anc=pd.read_csv(glob.glob(DS+"v9/wgs/short_read/snpindel/aux/ancestry/ancestry_preds.tsv")[0],sep=chr(9)); anc["person"]=anc.research_id.astype(int)
B=pd.DataFrame({"person":pers}).merge(dm.rename(columns={"person_id":"person"}),on="person",how="left").merge(anc[["person","ancestry_pred"]],on="person",how="left")
B["age"]=2026-B.year_of_birth; B["male"]=(B.sex_at_birth_concept_id==45880669).astype(float).where(B.sex_at_birth_concept_id.isin([45880669,45878463]),np.nan)
B["anc"]=B.ancestry_pred.where(B.ancestry_pred.isin(["eur","afr","amr","eas","sas"]),"other")
B.to_csv(OUT+"fig1/person_covariates.csv",index=False)
print("persons",len(B),"| with age %d, sex %d, ancestry label %d"%(B.age.notna().sum(),B.male.notna().sum(),B.ancestry_pred.notna().sum()))
for k,v in B.anc.value_counts().items(): print("%-6s %s | age median %.0f | male share %.2f"%(k,(str(v) if v>20 else "<=20"),B.age[B.anc==k].median(),B.male[B.anc==k].mean()))
print("done")