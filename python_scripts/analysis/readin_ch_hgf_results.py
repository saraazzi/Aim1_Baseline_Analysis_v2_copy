### Set paths for data and results
resultspath = "../../results/hgf_ch/2level"
datapath = "../../data/final"

def load_most_recent_csv(path,prefix):
    files = os.listdir(path)
    # get list of full path of files in the directory
    filepaths = [os.path.join(path, file) for file in files if file.endswith('.csv') and file.startswith(prefix) and "LABELS" not in file]
    # sort the list of files based on last modification time
    filepaths.sort(key=os.path.getmtime,reverse=True)
    # First item is the most recent
    return filepaths[0]

if 'ch_master' not in globals():
    ch_master = pd.read_csv(load_most_recent_csv(datapath,'ch_master_'))

########################
### For each modality, loop through the per-participant CSVs and 1) sort into acceptable and unacceptable rhats, 2) merge medians into main df, 3) merge state results into long df, 4) calculate various median states and merge into main df, and FINALLY 5) get medians per each block (30 trials) and merge into main df
########################

### First, concatenate all the results into rhat, median, and state dataframes so we can do vectorized shit after -- and fix names

# Dictionary for preferred column names
goodnames = {'parameters["action_precision"]':'beta',
 'parameters["prior_posterior_weight"]':'nu',
 'parameters[("xprob", "volatility")]':'omega',
 'timestep':'trial',
 'xbin__posterior_mean':'xbin',
 'xbin__value_prediction_error':'xbin_pe',
 'xprob__posterior_mean':'xprob',
 'xprob__posterior_precision':'xprob_pp',
 'xprob__precision_prediction_error':'xprob_pe',
 'xprob__value_prediction_error':'xprob_pe'}

# Function that concatenates participant CSVs and renames columns/converts rec id to int
def compile_ch_hgf_csvs(resultpath,modality_list,suffix):
    mod_dfs = []
    for modality in modality_list:
        result_path = resultpath + '/' + modality

        dfs = [pd.read_csv(os.path.join(result_path, x)) for x in os.listdir(result_path) if x.endswith(f"{suffix}.csv")]

        thisdf = pd.concat(dfs, ignore_index=True)

        # Add modality back if it wasn't already there
        if 'modality' not in thisdf.columns:
            thisdf['modality'] = modality

        mod_dfs.append(thisdf)

    fulldf = pd.concat(mod_dfs, ignore_index=True)

    # Rename columns like we like
    if 'subj_id' in fulldf.columns:
        fulldf['record_id'] = fulldf['subj_id']
        fulldf = fulldf.drop(columns=['subj_id'])
    elif 'ID' in fulldf.columns:
        fulldf['record_id'] = fulldf['ID']
        fulldf = fulldf.drop(columns=['ID'])
    elif 'record_id' in fulldf.columns:
        pass
    else:
        print(f"YO THERE IS NO RECORD COLUMN")
    
    if 'record_id' in fulldf.columns:
        fulldf['record_id'] = fulldf['record_id'].astype(int)

    fulldf.rename(columns=goodnames, inplace=True)

    return fulldf

# Get our rhats, medians, and state trajectories
rhats = compile_ch_hgf_csvs(resultspath, ['ach','vch'], '_rhats')
medians = compile_ch_hgf_csvs(resultspath, ['ach','vch'], '_medians')
states = compile_ch_hgf_csvs(resultspath, ['ach','vch'], '_trajectories')



### Sort rhats by accpetable vs. unacceptable and then mark any parameters w/bad rhats as nan 
for modality in ['ach','vch']:
    rhatdf = rhats[rhats['modality'] == modality].copy()
    thisresultpath = f"{resultspath}/{modality}"

    for param in ['beta', 'nu', 'omega']:
        nan_peeps = rhatdf[(rhatdf[f'{param}'] > 1.1) | (rhatdf[f'{param}'] < 0.9)]['record_id'].unique()
        if len(nan_peeps) > 0:
            print(f"Setting {param} to NaN for {len(nan_peeps)} participants with bad rhats")
            medians.loc[(medians['record_id'].isin(nan_peeps)) * (medians['modality'] == modality), f'{param}'] = np.nan

            # Export the bad rhats to a CSV for later review
            rhatdf[rhatdf['record_id'].isin(nan_peeps)].to_csv(f"{thisresultpath}/bad_rhats_{param}.csv", index=False)

            # Export the good rhats to a CSV in case we ever need
            rhatdf[~(rhatdf['record_id'].isin(nan_peeps))].to_csv(f"{thisresultpath}/good_rhats_{param}.csv", index=False)
        else:
            # Export the whole thing as good rhats
            rhats.to_csv(f"{thisresultpath}/good_rhats_{param}.csv", index=False)

### Merge medians into main df
for modality in ['ach','vch']:
    thismedians = medians[medians['modality'] == modality].copy()
    thismedians = thismedians.drop(columns=['modality'])

    # Add modality to name
    for col in [x for x in thismedians.columns if 'record_id' not in x]:
        thismedians = thismedians.rename(columns={col: f"{modality}_{col}"})
        

    # Merge medians into main df
    thismedians["record_id"] = thismedians["record_id"].astype(int)
    df = df.merge(thismedians, on='record_id', how='left')


### Process trajectories, merge w/long df, calculate point estimates for main df, and get hgf df for each block
# Make sure trial is 1 thru 360
states['trial'] = states['trial'].astype(int)
if states['trial'].min() <1 & states['trial'].max() <360:
    print("Adding 1 to trial cuz it's 0 indexed")
    states['trial'] = states['trial'] + 1
elif states['trial'].max() ==360:
    pass
else:
    print(f"YO THERE IS A PROBLEM WITH THE TRIAL NUMBERS IN STATES: \nMin:{states['trial'].min()} to Max:{states['trial'].max()}")

# Add block
states['block'] = np.where(
    states['modality'] == 'ach',
    ((states['trial'] - 1) // 15).astype(int) + 1,
    ((states['trial'] - 1) // 30).astype(int) + 1
)

# Calculate pwPEs for states
def calculate_pwpe(data):
    """
    Calculate precision-weighted prediction error for a group according to Eqn. 40
    from https://arxiv.org/pdf/2305.10937

    The equation is: ψ(k)_a,b = ˆπ(k)_a / π(k)_b * δ(k)_a

    Where:
    - Node a = xbin (binary node)
    - Node b = xprob (probability node)

    Therefore:
    - ˆπ(k)_a is the prediction precision from node a (xbin)
    - π(k)_b is the precision of node b (xprob)
    - δ(k)_a is the prediction error from node a (xbin)
    """
    # Correct assignment with xbin as node a and xprob as node b
    precision_a = data['xbin__prediction_precision']
    precision_b = data['xprob__prediction_precision']
    prediction_error_a = data['xbin_pe']

    # Calculate pwPE according to the equation
    data["pwPE"] = (precision_a / precision_b) * prediction_error_a

    return data

states = calculate_pwpe(states)

# Remove outrageously high pwPE scores (greater than 5 from 0) -- replace with np.nan
states.loc[states['pwPE'] > 5, 'pwPE'] = np.nan
states.loc[states['pwPE'] < -5, 'pwPE'] = np.nan


## Merge with long df, OPTIONALLY add in important vars for analysis from main df, and export
ch_master = ch_master.merge(states, on=['record_id', 'trial', 'block', 'modality'], how='left')

addvars = False
if addvars ==True:
    # add in variables from main df
    allcovs = ['race_v2','atypicals_life','chat_vh_tot','motivation_2.0','ses_employ_3level','highest_education_3level_final','mj_6month','psych_spectrum_v2','stimulants_6month','motivation_3.0','age_v2','raven_total','motivation_4.0','sex_v2','chat_ah_tot','alc_6month','psycheduse_life_nomic','atypicals_6month','psycheduse_6month_nomic','psycheduse_month_nomic','atypicals_month','alc_month','mj_month','stimulants_month','psych_dayslastuse_nomicro','stress_vas','stress_vas:psycheduse_life_nomic','psycheduse_6month_nomic:stress_vas','stress_vas:psycheduse_month_nomic','stress_vas:psych_dayslastuse_nomicro','asi_tot','psycheduse_life_nomic:asi_tot','psycheduse_6month_nomic:asi_tot','asi_tot:psycheduse_month_nomic','psych_dayslastuse_nomicro:asi_tot','life_exposure_nomic','psyched_lastuse_dose','psych_dayslastuse_nomicro:psycheduse_life_nomic','psych_spectrum_v2:psycheduse_life_nomic','chat_vh_tot:psycheduse_life_nomic','chat_ah_tot:psycheduse_life_nomic','psych_spectrum_v2:psycheduse_6month_nomic','chat_vh_tot:psycheduse_6month_nomic','psycheduse_6month_nomic:chat_ah_tot','psycheduse_6month_nomic:psych_spectrum_v2','psycheduse_6month_nomic:chat_vh_tot','psych_spectrum_v2:psycheduse_month_nomic','chat_vh_tot:psycheduse_month_nomic','chat_ah_tot:psycheduse_month_nomic','psycheduse_month_nomic:psych_spectrum_v2','psycheduse_month_nomic:chat_ah_tot','psych_spectrum_v2:psych_dayslastuse_nomicro','chat_vh_tot:psych_dayslastuse_nomicro','psych_dayslastuse_nomicro:chat_ah_tot','psycheduse_life_nomic:chat_vh_tot','psych_spectrum_v2:stress_vas:psycheduse_month_nomic','stress_vas:chat_vh_tot:psycheduse_month_nomic','chat_ah_tot:stress_vas:psycheduse_month_nomic','psych_dayslastuse_nomicro:chat_vh_tot','chat_ah_tot:psych_dayslastuse_nomicro','psych_spectrum_v2:asi_tot:psycheduse_month_nomic','chat_vh_tot:asi_tot:psycheduse_month_nomic','chat_ah_tot:asi_tot:psycheduse_month_nomic','psych_spectrum_v2:life_exposure_nomic','chat_vh_tot:life_exposure_nomic','life_exposure_nomic:chat_ah_tot']
    dvcols = ['hits_75','total_ch_trials','total_vch_trials','vch_hits_75','aaq_tot_bl','absorption_tot_bl','ach_belief_change','ach_belief_median','ach_beta','ach_nu','ach_nu_log','ach_omega','ach_pwPE_median','ach_threshold','asi_tot','caps_audition','caps_avh','caps_distorted','caps_distress','caps_flooding','caps_frequency','caps_intensity','caps_intrusiveness','caps_nonshared','caps_size','caps_smell','caps_tactile','caps_talking','caps_taste','caps_temporal_lobe','caps_thought_hear','caps_total','caps_unknown_source','caps_vision','correct_errors','etas_bottomup','etas_topdown','ffmq_total_bl','lose_stay_percent','lose_switch_percent','lshs_total','pdi_conviction','pdi_distress','pdi_frequency','pdi_total','perseverative_errors','perseverative_errors_log','phq9_tot','regressive_errors','regressive_errors_log','vch_belief_change','vch_belief_median','vch_beta','vch_nu','vch_nu_log','vch_omega','vch_pwPE_median','vch_threshold','win_stay_percent','win_switch_percent']
    covcols = [x for x in allcovs if x in df.columns]
    dvcols = [x for x in dvcols if x in df.columns]
    all_cols = covcols + dvcols + ['record_id']

    ch_master['record_id'] = ch_master['record_id'].astype(int)
    df['record_id'] = df['record_id'].astype(int)

    ch_master_merged = ch_master.merge(df[all_cols],on='record_id',how='left')
    if len(ch_master_merged) == len(ch_master):
        ch_master = ch_master_merged.copy()
        ch_master.to_csv(f"{datapath}/ch_master_withstates_{datetime.today().strftime('%m-%d-%Y')}.csv", index=False)
    else:
        print("MAX! Merge operation failed! check the code!")
else:
    print(f"Max addvars is False -- change to true if you wanna merge analysis dv columns into ch_master over here instead of in AnalyzeResults")


# Create pwPE columns that select for specific trial types to use in brms (rows not meeting the condition default to nan)
# All negatives need to be positive for lognormal fam in BRMS
for modality in ['ach', 'vch']:
    ch_master[f'{modality}_pwPE_negative'] = (ch_master['pwPE'].where((ch_master['pwPE'] < 0) & (ch_master['modality'] == modality))) * -1
    ch_master[f'{modality}_pwPE_positive'] = ch_master['pwPE'].where((ch_master['pwPE'] > 0) & (ch_master['modality'] == modality))
    ch_master[f'{modality}_pwPE_negative_0'] = (ch_master[f'{modality}_pwPE_negative'].where((ch_master['condition'] < 1) & (ch_master['modality'] == modality)))
    ch_master[f'{modality}_pwPE_positive_0'] = ch_master[f'{modality}_pwPE_positive'].where((ch_master['condition'] < 1) & (ch_master['modality'] == modality))
    ch_master[f'{modality}_pwPE_negative_75'] = (ch_master[f'{modality}_pwPE_negative'].where((ch_master['condition'] > 74) & (ch_master['modality'] == modality)))
    ch_master[f'{modality}_pwPE_positive_75'] = ch_master[f'{modality}_pwPE_positive'].where((ch_master['condition'] > 74) & (ch_master['modality'] == modality))
    ch_master[f'{modality}_pwPE_negative_present'] = ch_master[f'{modality}_pwPE_negative'].where((ch_master['condition'] > 0) & (ch_master['modality'] == modality))
    ch_master[f'{modality}_pwPE_positive_present'] = ch_master[f'{modality}_pwPE_positive'].where((ch_master['condition'] > 0) & (ch_master['modality'] == modality))

    # Create xprob columns for specific trial types
    ch_master[f'{modality}_xprob_0'] = ch_master['xprob'].where((ch_master['condition'] < 1) & (ch_master['modality'] == modality))
    ch_master[f'{modality}_xprob_75'] = ch_master['xprob'].where((ch_master['condition'] > 74) & (ch_master['modality'] == modality))
    ch_master[f'{modality}_xprob_present'] = ch_master['xprob'].where((ch_master['condition'] > 0) & (ch_master['modality'] == modality))



ch_master['pwPE_vch'] = ch_master['pwPE'].where(ch_master['modality'] == 'vch')

ch_master.to_csv(f"{datapath}/ch_master_withstates_{datetime.today().strftime('%m-%d-%Y')}.csv", index=False)


# Get medians for each modality and merge with wide df, and get medians per block and save as separate "hgf" df
long_cols = ['trial','block']

for modality in states['modality'].unique():
    # Filter for the current modality
    state_df_mod = states[states['modality'] == modality].copy().drop(columns=['modality'])
    for col in state_df_mod.columns:
        if col in long_cols or col in ['record_id']:
            continue
        # Rename columns to include modality
        state_df_mod = state_df_mod.rename(columns={col: f"{modality}_{col}"})

    # Medians across all trials
    state_medians = state_df_mod.groupby('record_id').median().reset_index()
    state_medians = state_medians.drop(columns=long_cols)
    state_medians["record_id"] = state_medians["record_id"].astype(int)
    for col in state_medians.columns:
        if col in long_cols or col in ['record_id']:
            continue
        # Rename columns to include median
        state_medians = state_medians.rename(columns={col: f"{col}_median"})
    df = df.merge(state_medians, on='record_id', how='left')

    # Medians for each block (concatenate horizontally for wide df and vertically for the hgf specific df)
    blockmedians_new = []
    blockmedians_merge = []
    for block in state_df_mod['block'].unique():
        block_df = state_df_mod[state_df_mod['block'] == block]
        block_df = block_df.groupby('record_id').median().reset_index()

        # For the long df keep the column names as they are
        blockmedians_new.append(block_df)

        # Rename for wide df 
        block_df = block_df.drop(columns=long_cols)
        block_df = block_df.rename(columns=lambda x: f"{x}_block_{block}" if x not in long_cols and x not in ['record_id'] else x)
        blockmedians_merge.append(block_df)

    # Concatenate the block medians for the long df and export
    blockmedians_new = pd.concat(blockmedians_new, ignore_index=True)
    blockmedians_new.to_csv(f"{resultspath}/{modality}_hgf_byblock.csv", index=False)

    # Concatenate horizontally the block medians for the wide df and merge
    blockmedians_merge = pd.concat(blockmedians_merge, axis=1)
    blockmedians_merge = blockmedians_merge.loc[:,~blockmedians_merge.columns.duplicated()]
    blockmedians_merge["record_id"] = blockmedians_merge["record_id"].astype(int)
    df = df.merge(blockmedians_merge, on='record_id', how='left')


#### Add a log scale version of nu if we have done the matlab analysis:
for nu_column in [nucol for nucol in df.columns if '_nu' in nucol and 'number' not in nucol]:
    df.loc[df[nu_column].notna(),nu_column] = df.loc[df[nu_column].notna(),nu_column].astype(float)
    df.loc[df[nu_column].notna(),f"{nu_column}_log"] = np.log1p(df.loc[df[nu_column].notna(),nu_column])

### Get change scores for x2 and x3 for ach and vch if we have done the matlab analysis
for task in ["ach","vch"]:
    for var in ['xprob','belief']:
        if f"{task}_{var}_block_12" in df.columns:
            df[f"{task}_{var}_change"] = df[f"{task}_{var}_block_12"] - df[f"{task}_{var}_block_1"]
        else:
            print(f"\nMax! We did not calculate {task}_{var}_change because the column {task}_{var}_block_12 does not exist. ")


# ######### Optional -- check to make sure that our pwPE cutoffs make sense
# def distribution(dataframe,variable):

#     # plot = sns.histplot(data=dataframe,x=variable,kde=True)
#     plot = sns.kdeplot(data=dataframe,x=variable,fill=True,alpha=0.4)
#     plt.show()
# generous = 3
# strict = 1
# ach_master = ch_master[ch_master['modality']=='ach'].copy()

# ach_master_clipped = ach_master[(ach_master['pwPE']<generous) & (ach_master['pwPE']>-generous)]

# ach_master_vclipped = ach_master[(ach_master['pwPE']<strict) & (ach_master['pwPE']>-strict)]


# distribution(ach_master, "pwPE")

# distribution(ach_master_clipped, "pwPE")
# print((len(ach_master_clipped)/len(ach_master))*100)

# distribution(ach_master_vclipped, "pwPE")
# print((len(ach_master_vclipped)/len(ach_master))*100)


# ###
# generous = 5
# strict = 3
# vch_master = ch_master[ch_master['modality']=='vch'].copy()

# vch_master_clipped = vch_master[(vch_master['pwPE']<generous) & (vch_master['pwPE']>-generous)]

# vch_master_vclipped = vch_master[(vch_master['pwPE']<strict) & (vch_master['pwPE']>-strict)]


# distribution(vch_master, "pwPE")

# distribution(vch_master_clipped, "pwPE")
# print((len(vch_master_clipped)/len(vch_master))*100)

# distribution(vch_master_vclipped, "pwPE")
# print((len(vch_master_vclipped)/len(vch_master))*100)