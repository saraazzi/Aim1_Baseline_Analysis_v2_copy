#This is a document for running an ANOVA and then an LME for the baseline and then Repeated measures projects
#Analysis planning document: https://docs.google.com/document/d/1DdjFIQ_G50kBpBfFeKOB0ZWW1RZppAd-GL2rxskGhHY/edit 

#############################################################################################################################################################
# %%
#Import libraries
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
import seaborn as sns
import scipy.stats as stats
from scipy.stats import shapiro
from scipy.stats import normaltest
from sklearn.linear_model import TheilSenRegressor
from statsmodels.stats.anova import AnovaRM
from scipy.stats import friedmanchisquare
import statsmodels.regression.mixed_linear_model as smr
import matplotlib as plt




#############################################################################################################################################################
# %% Loading the data in and do some quick basic cleaning
###Load the randomization decoder excel file as a dataframe
dfdecode = pd.read_excel('./Data/RptRandomizationDecoder_transformed_intNotString.xlsx')
dfbaseline = pd.read_csv('./Data/RawRedCap/PsychedelicsAim1Onli_DATA_2024-01-26_1412.csv', na_values=['NA']) #still need to specify which columns to include

###Load the baseline data from REDCap

####Read raw RedCap data into pandas dataframe; remove participants who didn't complete randomization on consent form
df = pd.read_csv('./Data/RawRedCap/PsychedelicsAim1Repe_DATA_2024-01-23_1328.csv', na_values=['NA']) #still need to specify which columns to include
# Drop task_data_complete and _hyp, _acu, _pers columns
cols_to_drop = [col for col in df.columns if col.startswith('task_data') and col.endswith('_complete')]
df = df.drop(cols_to_drop, axis=1)
cols_to_drop = [col for col in df.columns if col.startswith('task_data') and col.endswith('_hyp')]
df = df.drop(cols_to_drop, axis=1)
cols_to_drop = [col for col in df.columns if col.startswith('task_data') and col.endswith('_acu')]
df = df.drop(cols_to_drop, axis=1)
cols_to_drop = [col for col in df.columns if col.startswith('task_data') and col.endswith('_sub')]
df = df.drop(cols_to_drop, axis=1)
cols_to_drop = [col for col in df.columns if col.startswith('task_data') and col.endswith('_pers')]
df = df.drop(cols_to_drop, axis=1)
QualifyingTasks = [col for col in df.columns if 'qualifying' in col]
df = df.drop(QualifyingTasks, axis=1)

#Drop rows with missing data we are certain we want
df = df.dropna(subset=['random_rpt']) #ensures they were randomized

#change prl version name to 2,3,4,5 to match ach and vch
df = df.rename(columns={'task_data_prltask4': 'task_data_prltask5'})
df = df.rename(columns={'task_data_prltask3': 'task_data_prltask4'})
df = df.rename(columns={'task_data_prltask2': 'task_data_prltask3'})
df = df.rename(columns={'task_data_prltask1': 'task_data_prltask2'})


###Change the task names to reflect timepoint rather than version
tasks = ['task_data_ach_task_short_psychedelic', 'task_data_vch_short_psychedelic_', 'task_data_prl']
timepoints = [2, 3, 4, 5]

for task in tasks:
    for timepoint in timepoints:
        df[f'{task}_{timepoint}'] = None  # Initialize new columns with None

#Map version numbers to timepoints and assign values
for index, row in df.iterrows():
    random_rpt = row['random_rpt']
    for col in df.columns:
        if col.startswith('task_data') and col[-1].isdigit():  # Check if the column is a task_data column and ends with a digit
            version_number = int(col[-1])  # Get the version number from the column name
            timepoint = dfdecode.loc[dfdecode['random_rpt'] == random_rpt, version_number].values[0]  # Find the corresponding timepoint in dfdecode
            new_col_name = f"{col[:-1]}{timepoint}"  # Construct the new column name by replacing the version number with the timepoint
            df.at[index, new_col_name] = row[col]  # Assign the original value to the new column

# #Add in Baseline data ONCE YOU HAVE MATCHING RECORD IDs!!!!
# df = df.merge(dfbaseline[['record_id','task_data_ach_task_short_baseline']],on='record_id',how='left')

#Create list of participants who did hyperacute AFTER the others
df_hyp_2nd = df[df['hyp_2nd_chance'] == 1]
ppl_doing_hyp_2nd = df_hyp_2nd['record_id'].unique()
ppl_doing_hyp_2nd_list = ppl_doing_hyp_2nd.tolist()
print(ppl_doing_hyp_2nd_list)

#Create list of participants who did acute instead of hyperacute first
filtered_df = df[df['hypdone_yn_acu'] == '0']
Acu_first_participants = flitered_df['record_id'].unique().tolist()
print(Acu_first_participants)

#convert to an excel file to be analyzed using the matlab script
df.to_excel('./Data/ProcessedRedCap/RepeatedMeasuresDataProcessedNumbers.xlsx', index=False, engine='openpyxl')

####Read in the output from the Matlab analysis here
# %%
#Read into pandas dataframe once analyzed in matlab
df = pd.read_csv('./Data/Post_TaskAnalysisData/RepeatedMeasuresPracticeAnalyzed2_25-Jan-2024.csv')

#############################################################################################################################################################

#############################################################################################################################################################
# %%Remove folks who fail task

#############################################################################################################################################################
#########Hypothesis Testing

####Linear Mixed Effects Models
##VCH
# %%Nu
#Make long (because we want to do repeated measures ANOVA)
TaskName = 'vch_short_psychedelic_'
DV = 'nu'
NewValue = 'vch'
df_long = pd.melt(df, id_vars=['record_id','days_sincehyp_sub','days_since_acu_sub','days_sincehyp_pers','days_since_acu_pers', 'timelastuse_sub', 'timelastuse_pers'], value_vars=[f'{TaskName}2_{DV}', f'{TaskName}3_{DV}', f'{TaskName}4_{DV}', f'{TaskName}5_{DV}'],
                  var_name='Timepoint', value_name=f'{NewValue}_{DV}') 
#Add other columns to id_vars if we want to include variables to covary with

#If we want to try renaming the suffixes of the tasks with more sensible timepoint names
df_long = df_long.replace(f'{TaskName}2_{DV}', 'Acute')
df_long = df_long.replace(f'{TaskName}3_{DV}', '24 Hours')
df_long = df_long.replace(f'{TaskName}4_{DV}', '1-2 Weeks')
df_long = df_long.replace(f'{TaskName}5_{DV}', '1-6 Months')

#Add column with days from taking psychedelic for continuous analysis
df_long['DaysFromPsychedelic'] = 'NaN'
for index, row in df_long.iterrows():
    if row['Timepoint'] == 'Acute':
        df_long.at[index, 'DaysFromPsychedelic'] = 0
    if row['Timepoint'] == '24 Hours':
        df_long.at[index, 'DaysFromPsychedelic'] = 1
    if row['Timepoint'] == '1-2 Weeks':
        if row['days_sincehyp_sub'] != 'Nan':
             df_long.at[index,'DaysFromPsychedelic'] =  row['days_sincehyp_sub']
        else:
             df_long.at[index,'DaysFromPsychedelic'] = (row['days_since_acu_sub'] + 1)
    if row['Timepoint'] == '1-6 Months':
        if row['days_sincehyp_sub'] != 'Nan':
             df_long.at[index,'DaysFromPsychedelic'] = row['days_sincehyp_pers']
        else:
             df_long.at[index,'DaysFromPsychedelic'] = (row['days_since_acu_pers'] + 1)
    if row['Timepoint'] == 'Baseline':
        df_long.at[index,'DaysFromPsychedelic'] = row['psych_dayslastuse']

df_long['DaysFromPsychSelfReport'] = 'NaN'
for index, row in df_long.iterrows():
    if row['Timepoint'] == 'Acute':
        df_long.at[index, 'DaysFromPsychSelfReport'] = 0
    if row['Timepoint'] == '24 Hours':
        df_long.at[index, 'DaysFromPsychSelfReport'] = 1
    if row['Timepoint'] == '1-2 Weeks':
        df_long.at[index,'DaysFromPsychSelfReport'] =  row['timelastuse_sub']
    if row['Timepoint'] == '1-6 Months':
        df_long.at[index,'DaysFromPsychSelfReport'] = row['timelastuse_pers']
    if row['Timepoint'] == 'Baseline':
        df_long.at[index,'DaysFromPsychSelfReport'] = row['psych_dayslastuse']

#add columns to get total ffmq scores
timepoint_ffmq = 'hyp'
def add_ffmq_column(row):
    return (row[f'ffmq_1_{timepoint_ffmq}']+row[f'ffmq_2_{timepoint_ffmq}']+row[f'ffmq_3_{timepoint_ffmq}']+row[f'ffmq_4_{timepoint_ffmq}']+row[f'ffmq_5_{timepoint_ffmq}']+row[f'ffmq_6_{timepoint_ffmq}']+row[f'ffmq_7_{timepoint_ffmq}']+row[f'ffmq_8_{timepoint_ffmq}']+row[f'ffmq_9_{timepoint_ffmq}']+row[f'ffmq_10_{timepoint_ffmq}']+row[f'ffmq_11_{timepoint_ffmq}']+row[f'ffmq_12_{timepoint_ffmq}']+row[f'ffmq_13_{timepoint_ffmq}']+row[f'ffmq_14_{timepoint_ffmq}']+row[f'ffmq_15_{timepoint_ffmq}'])
df[f'ffmq_total_{timepoint_ffmq}'] = df.apply(add_ffmq_column, axis=1)
timepoint_ffmq = 'acu'
df[f'ffmq_total_{timepoint_ffmq}'] = df.apply(add_ffmq_column, axis=1)
timepoint_ffmq = 'sub'
df[f'ffmq_total_{timepoint_ffmq}'] = df.apply(add_ffmq_column, axis=1)
timepoint_ffmq = 'pers'
df[f'ffmq_total_{timepoint_ffmq}'] = df.apply(add_ffmq_column, axis=1)

        
# %% Assess Normality  of Dependent Variable
#Histogram
df_long[f'{NewValue}_{DV}'].hist()
plt.title(Histogram of f'{NewValue}_{DV}')
plt.show()
#Shapiro-Wilks test of normality
stat, p = shapiro(df_long[f'{NewValue}_{DV}'])
print('Statistics=%.3f, p=%.3f' % (stat, p))
# Interpret
alpha = 0.05
if p > alpha:
    print('normal' (f'{NewValue}_{DV}'))
else:
    print('Non-normal' (f'{NewValue}_{DV}'))

# %% Run Mixed Effects Model. Timepoint = categorical. If assumptions not met, will need to use Generalized Estimating Equation
df_long_nu = df_long.dropna(subset=[f'{NewValue}_{DV}']) #have to drop na rows for model to work
model = smr.MixedLM.from_formula(f"{NewValue}_{DV} ~ C(Timepoint)", data=df_long_nu, groups="record_id",missing='none')
result = model.fit()
print(result.summary())

#Assess  homoscedastity of residuals; homoscedasticity (equal variance of resids at all levels of predictor) must be present
fitted_values = result.fittedvalues
plt.scatter(fitted_values, )
plt.xlabel('Fitted values')
plt.ylabel('Residuals')
plt.title('Residuals vs Fitted Values (homoscedsticity testing)')
plt.axhline(y=0, color='gray', linestyle='--')
plt.show()

#Assess normality of residuals; must be normal
residuals = result.resid
# Q-Q plot
sm.qqplot(residuals, line='s')
plt.title("Q-Q Plot of Residuals -- assess normality")
plt.show()
# Histogram
plt.hist(residuals, bins=30)
plt.title("Histogram of Residuals -- assess normlaity")
plt.show()
#Shapiro-Wilks Test
stat, p = shapiro(residuals)
print('Statistics=%.3f, p=%.3f' % (stat, p))
# Interpret
if p > alpha:
    print('residual normal')
else:
    print('residual Non-normal')

#Assess normality of random effects distribution
random_effects = result.random_effects
plt.hist([random_effects[i][0] for i in random_effects], bins=30)
plt.title("Histogram of Random Effects")
plt.show()

#### Timepoint = Continuous. 
# %% Mixed Effects Model
df_long_nu = df_long_nu.dropna(subset='DaysFromPsychedelic') #have to drop entire rows w/Na values; missing = 'na' only drops observations in 1 column
model = smr.MixedLM.from_formula(f"{NewValue}_{DV} ~ DaysFromPsychedelic", data=df_long_nu, groups="record_id",missing='none')
result = model.fit()
print(result.summary())

#Assess  homoscedastity of residuals; homoscedasticity (equal variance of resids at all levels of predictor) must be present
fitted_values = result.fittedvalues
plt.scatter(fitted_values, residuals)
plt.xlabel('Fitted values')
plt.ylabel('Residuals')
plt.title('Residuals vs Fitted Values (homoscedsticity testing)')
plt.axhline(y=0, color='gray', linestyle='--')
plt.show()

#Assess normality of residuals; must be normal
residuals = result.resid
# Q-Q plot
sm.qqplot(residuals, line='s')
plt.title("Q-Q Plot of Residuals -- assess normality")
plt.show()
# Histogram
plt.hist(residuals, bins=30)
plt.title("Histogram of Residuals -- assess normlaity")
plt.show()
#Shapiro-Wilks Test
stat, p = shapiro(residuals)
print('Statistics=%.3f, p=%.3f' % (stat, p))
# Interpret
if p > alpha:
    print('residual normal')
else:
    print('residual Non-normal')

#Assess normality of random effects distribution
random_effects = result.random_effects
plt.hist([random_effects[i][0] for i in random_effects], bins=30)
plt.title("Histogram of Random Effects")
plt.show()





#############################################################################################################################################################
####blah blah
##blah
# %%blah


######Graveyard Code######################################################################

# # %% Run the repeated measures ANOVA -- DOESNT WORK FOR US BECAUSE REQUIRES PERFECTLY BALANCED DATA (ie same # observations for each subject)
# RManova = AnovaRM(df_long, depvar=f'{NewValue}_{DV}', subject='record_id', within=['Timepoint'])
# res = RManova.fit()
# # Print the ANOVA table
# print(res.summary())

# # %% Run the repeated measures ANOVA
# RManova = AnovaRM(df_long, depvar=f'{NewValue}_{DV}', subject='record_id', within=['Timepoint'])
# res = RManova.fit()
# # Print the ANOVA table
# print(res.summary())

# #change version number to 1-4
# df = df.rename(columns={'task_data_ach_task_short_psychedelic2':'task_data_ach_task_short_psychedelic1'})
# df = df.rename(columns={'task_data_ach_task_short_psychedelic3': 'task_data_ach_task_short_psychedelic2'})
# df = df.rename(columns={'task_data_ach_task_short_psychedelic4': 'task_data_ach_task_short_psychedelic3'})
# df = df.rename(columns={'task_data_ach_task_short_psychedelic5': 'task_data_ach_task_short_psychedelic4'})

# df = df.rename(columns={'task_data_vch_short_psychedelic_2': 'task_data_vch_short_psychedelic_1'})
# df = df.rename(columns={'task_data_vch_short_psychedelic_3': 'task_data_vch_short_psychedelic_2'})
# df = df.rename(columns={'task_data_vch_short_psychedelic_4': 'task_data_vch_short_psychedelic_3'})
# df = df.rename(columns={'task_data_vch_short_psychedelic_5': 'task_data_vch_short_psychedelic_4'})


#df_long['Timepoint'] = df_long['OG variable'].apply(lambda x: x.split('_')[-4])


# # %%Run LME for Repeated Measures Data
# #Basic structure for LME
# model_formula = 'parameter ~ DaysSincePsychedelicUse + drug1 + drug2'
# mixed_lm = smf.mixedlm(model_formula, df, groups=df['subject_id']) #group is the random effect
# mixed_lm_result = mixed_lm.fit()
# #Viewing LME result
# print(mixed_lm_result.summary())


#usecols=['record_id','psyceduse_lastmonth_nomicro','psyceduse_6month_nomicro','psyceduse_year_nomicro','psyceduse_lastmonth','psyceduse_6month','psyceduse_year','psycheduse_life_nomic','psycheduse_life','psych_dayslastuse_nomicro','','','','','',''], index_col='record_id') #still need to specify which columns to include

# #First, add 'v' to all task names to distinguish them from new timepoint columns
# rename_dict = {col: col.replace('task_data_ach_task_short_psychedelic2', 'task_data_ach_task_short_psychedelic1') 
#                for col in df.columns 
#                if col.startswith('task_data_ach_task_short_psychedelic')}
# df = df.rename(columns=rename_dict)

# rename_dict2 = {col: col.replace('task_data_vch_short_psychedelic_', 'task_data_vch_short_psychedelic_v') 
#                for col in df.columns 
#                if col.startswith('task_data_vch_short_psychedelic')}
# df = df.rename(columns=rename_dict2)

# rename_dict3 = {col: col.replace('task_data_prltask', 'task_data_prltaskv') 
#                for col in df.columns 
#                if col.startswith('task_data_prltask')}
# df = df.rename(columns=rename_dict3)

# #First, use dfdecode to create a mapping of version to timepoint
# mapping = {}
# for i in range(1, 25):
#     mapping[i] = dfdecode[dfdecode['random_rpt'] == i].iloc[0].to_dict()

# #function using the version-to-timepoint mapping to 
# def map_version_to_timepoint(row, task_name):
#     rpt = row['random_rpt']
#     for timepoint in range(1, 5):
#         version = mapping[rpt].get(f'{task_name}_v{timepoint}', None)
#         if version is not None:
#             row[f'{task_name}_timepoint{timepoint}'] = row[f'{task_name}v{version}']
#     return row

# #apply mapping for each tasl
# task_prefixes = [
#     'task_data_ach_task_short_psychedelic', 
#     'task_data_vch_short_psychedelic_', 
#     'task_data_prl'
# ]

# tasks = [col for col in df.columns if any(col.startswith(prefix) for prefix in task_prefixes)]
# for task in tasks:
#    base_task_name = task[:-2]
#    df = df.apply(lambda row: map_version_to_timepoint(row, base_task_name), axis=1)



# %%
