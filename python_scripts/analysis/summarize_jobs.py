import pandas as pd
import numpy as np
import os
import sys

### FIRST what do you want to call the most recent analysis? 
thisanalysis = sys.argv[1]

### what directories do we need to check? (see below for names)
mods = sys.argv[1:] # nab everying after the first trailing argument

# #### Consolidate all of the results from the most recent analysis into one summary df
### Name the directories we're analyzing today
listnamesdict = {}
listnamesdict["basic"] = ['covariateslife', 'covariatesyear', 'covariates6month', 'covariatesmonth', 'covariatesrecency'] 
listnamesdict["stripped"] = ["life_stripped", "year_stripped", "sixmonth_stripped", "month_stripped", "recency_stripped",]
listnamesdict["interxn"] = ['covariateslife_stress', 'covariatesyear_stress', 'covariates6month_stress', 'covariatesmonth_stress', 'covariatesrecency_stress', 
           'covariateslife_asi', 'covariatesyear_asi', 'covariates6month_asi', 'covariatesmonth_asi', 'covariatesrecency_asi', 
           'covariateslife_dose', 'covariates_recency_dose', 'covariateslife_recency', 'covariateslife_recency_dose', 
           'covariateslife_psychosisinterxn', 'covariatesyear_psychosisinterxn', 'covariates6month_psychosisinterxn', 'covariatesmonth_psychosisinterxn', 
           'covariatesrecency_psychosisinterxn', 'covariateslife_stress_psychosisinterxn', 'covariatesyear_stress_psychosisinterxn', 'covariates6month_stress_psychosisinterxn',
            'covariatesmonth_stress_psychosisinterxn', 'covariatesrecency_stress_psychosisinterxn', 'covariateslife_asi_psychosisinterxn', 'covariatesyear_asi_psychosisinterxn',
             'covariates6month_asi_psychosisinterxn', 'covariatesmonth_asi_psychosisinterxn', 'covariatesrecency_asi_psychosisinterxn', 'covariateslife_dose_psychosisinterxn', 
             'covariates_recency_dose_psychosisinterxn']

listnamesdict["uni"] = ['life_univariate', 'year_univariate', 'sixmonth_univariate', 'month_univariate', 'recency_univariate','lifedose_univariate']

listnamesdict["combo"] = ['covariates_combo_psychosisinterxn']

prelassos = listnamesdict["basic"] + listnamesdict["interxn"] + listnamesdict["uni"]

listnamesdict["lassos"] = [f"{cov}_{vartype}" for cov in prelassos for vartype in ['cognitive','perceptual','clinical']]


vars = []
for name in mods:
    vars += listnamesdict[name]

#### Go through all paths (EXCEPT binomial_norm since I think that's useless) and collect into a big o dataframe. 
goodfs = []
baddfs = []
failedpaths = []
errors = []

for setting in ["gaussian_norm","student_t","ordinal","binomial_hierarchial"]:
    for x in vars:
        try:
            for y in [file for file in os.listdir(f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/{setting}/{x}/results/summary_dfs") if '.csv' in file]:
                path = f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/{setting}/{x}/results/summary_dfs/{y}"
                results = pd.read_csv(path)
                results['dv']= os.path.splitext(y)[0]
                if len(results[(results["Rhat"]<0.9) | (results["Rhat"]>1.1)])>0:
                    baddfs.append(results)
                    failedpaths.append(path)
                else:
                    goodfs.append(results)
        except Exception as e:
            errors.append(e)

finaldfs = pd.concat(goodfs)
os.makedirs(f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/job_summaries", exist_ok=True)
os.makedirs(f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/job_summaries", exist_ok=True)

finaldfs.to_csv(f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/job_summaries/existingresults_{thisanalysis}.csv",index=False)
baddfs = pd.concat(baddfs)
baddfs.to_csv(f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/job_summaries/failedanalyses_{thisanalysis}.csv",index=False)

print("\nErrors with the following:\n")
for error in errors:
    print(error)

