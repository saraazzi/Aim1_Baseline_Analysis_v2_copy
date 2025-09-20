########### Import libraries & the types of models
import pandas as pd
import numpy as np
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.weightstats import ttest_ind
import matplotlib.pyplot as plt
import seaborn as sns
import scipy.stats as stats
from scipy.stats import shapiro
from scipy.stats import normaltest
from sklearn.linear_model import TheilSenRegressor
import json
import gzip
import base64
import csv
from io import BytesIO
from scipy.io import loadmat, savemat
from scipy.io import loadmat, savemat
from datetime import timedelta
from datetime import datetime
from scipy.stats import mannwhitneyu
from math import sqrt
import pingouin as pg

from datetime import datetime, timedelta


import re
import os
import glob

########### Model types
listnamesdict = {}
listnamesdict["basic"] = ['covariateslife', 'covariatesyear', 'covariates6month', 'covariatesmonth', 'covariatesrecency'] 
listnamesdict["stripped"] = ['life_stripped', 'sixmonth_stripped', 'month_stripped', 'recency_stripped'] 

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


























### First, what mediators and models are we looking at?
thisanalysis = "prelim5"
mediators = ["ach_nu_normalized","total_ch_trials_normalized","vch_nu_normalized","total_vch_trials_normalized"]
models = ["basic","stripped","uni"]

























# #### Consolidate all of the results from the most recent analysis into one summary df
import warnings
warnings.filterwarnings('ignore', category=FutureWarning, message='.*Setting an item of incompatible dtype.*')

models_to_check = []
for name in models:
    models_to_check += listnamesdict[name]

#### Go through all paths (EXCEPT binomial_norm since I think that's useless) and collect into a big o dataframe. 
goodfs = []
baddfs = []
failedpaths = []
errors = []



# Precompute all file paths first
all_files = []
for mediator in mediators:
    for model in models_to_check:
        if 'year' not in model and 'dose' not in model:
            dir_path = f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/mediation_analyses/{mediator}/{model}/results/summary_dfs"
            if os.path.exists(dir_path):
                files = [f for f in os.listdir(dir_path) if '.csv' in f and 'draws' not in f]
                for file in files:
                    all_files.append((mediator, model, file))

# Then iterate through the precomputed list
for mediator, model, dv in all_files:
        
    path = f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/mediation_analyses/{mediator}/{model}/results/summary_dfs/{dv}"
    results = pd.read_csv(path)
    results["var"] = results["var"].astype(str)
    dv = dv[:-22]
    print(f"dv: {dv}")
    if 'dv' not in results.columns:
        results['dv']= os.path.splitext(dv)[0]
    if 'cov' not in results.columns:
        results['cov'] = model
    if len(results[(results["Rhat"]<0.9) | (results["Rhat"]>1.1)])>0:
        baddfs.append(results)
        failedpaths.append(path)
    
    # If the Rhat is good, then drop the rows we don't care about and merge with results from posterior draws object
    else:
        # Get only effects we care about 
        spvar_in_suffix = [x for x in results['var'].unique() if 'psyched' in x or "psych_days" in x][0]
        dv_nounderscores = dv.replace("_","")
        spvar = spvar_in_suffix[((len(dv_nounderscores)+1)):]

        
        spvar_nounderscore = spvar.replace("_","")
        mediator_nounderscores = mediator.replace("_","")

        mediator_effect = f"{dv_nounderscores}_{mediator}"
        mediator_effect_alt = f"b_{dv_nounderscores}_{mediator}"

        direct_effect = f"{dv_nounderscores}_{spvar}"
        direct_effect_alt = f"b_{dv_nounderscores}_{spvar}"

        indirect_effect = f"{mediator_nounderscores}_{spvar}"
        indirect_effect_alt = f"b_{mediator_nounderscores}_{spvar}"

        summary_names = [mediator_effect, direct_effect, indirect_effect]

        results = results[results["var"].isin(summary_names)]

        # Rename for the love of christ
        results = results.replace(to_replace={mediator_effect:mediator,direct_effect:spvar,indirect_effect:f"{spvar}:{mediator}"},regex=True)

        # Add a row for the mediated effect 
        mediated_row = pd.DataFrame({
        'Estimate': np.nan,
        'Est.Error': np.nan,
        'l-95% CI': np.nan,
        'u-95% CI': np.nan,
        'Rhat': np.nan,
        'Bulk_ESS': np.nan,
        'Tail_ESS': np.nan,
        'var': "mediated_effect",
        'dv': dv,
        'covariates': model,
        'mediator': mediator,
        'num_divergents': np.nan,
        'N': results['N'].tolist()[0],
        'cov': model
        },index=[0])

        results = pd.concat([results, mediated_row], ignore_index=True)

        results = results.set_index('var',drop=False)

        # Get posterior draws
        posteriors = pd.read_csv(f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/mediation_analyses/{mediator}/{model}/results/summary_dfs/{dv}_posterior_draws.csv")
        posterior_names = [mediator_effect_alt, direct_effect_alt, indirect_effect_alt]
        effectcols = [x for x in posteriors.columns if x in posterior_names]
        posteriors = posteriors[effectcols]

        # Rename posterior columns
        posteriors.rename(columns={mediator_effect_alt:mediator,direct_effect_alt:spvar,indirect_effect_alt:f"{spvar}:{mediator}"},inplace=True)

        # Calculate the mediated effect by multiplying mediator ~ sp effect by dv ~ mediator effect
        posteriors[f"mediated_effect"] = posteriors[spvar]*posteriors[f"{spvar}:{mediator}"]

        # Calculate the prob_above_0 and prob_below_0 and add them into the results df
        results['prob_above_0'] = results.index.map(lambda indexname: (posteriors[indexname]>0).mean())
        results['prob_below_0'] = results.index.map(lambda indexname: (posteriors[indexname]<0).mean())

        # For just mediated_effect -- get the upper and lower 95% CI cutoffs from the posterior distribution (posteriors[f"mediated_effect"])
        mediated_effect_ci_lower = np.percentile(posteriors["mediated_effect"], 2.5)
        mediated_effect_ci_upper = np.percentile(posteriors["mediated_effect"], 97.5)
        mediated_effect_estimate = np.mean(posteriors["mediated_effect"])
        results.loc[results['var'] == 'mediated_effect', 'Estimate'] = mediated_effect_estimate
        results.loc[results['var'] == 'mediated_effect', 'l-95% CI'] = mediated_effect_ci_lower
        results.loc[results['var'] == 'mediated_effect', 'u-95% CI'] = mediated_effect_ci_upper

        # All done! 
        goodfs.append(results)

        # except Exception as e:
        #     print(f"Failed to do {dv} cuz {e}")

if len(goodfs)>0:
    print("concatenating good dfs!")
    finaldfs = pd.concat(goodfs)
    os.makedirs(f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/mediation_analyses/job_summaries", exist_ok=True)
    finaldfs.to_csv(f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/mediation_analyses/job_summaries/existingresults_{thisanalysis}.csv",index=False)

if len(baddfs)>0:
    print("get them bad dfs")
    baddfs = pd.concat(baddfs)
    baddfs.to_csv(f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/mediation_analyses/job_summaries/failedanalyses_{thisanalysis}.csv",index=False)
else:
    print("OMG no bad DFs <3")

print("display the link")
from IPython.display import FileLink
display(FileLink(f"../job_summaries/existingresults_{thisanalysis}.csv"))
print(f"or you can just transfer the whole thing over")
print(f"scp -r msg74@transfer-mccleary.ycrc.yale.edu:/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/mediation_analyses/job_summaries /Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/preliminary/mediation_analyses")