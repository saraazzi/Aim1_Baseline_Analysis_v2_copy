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




#############################################################################################################################################################
# %%
#Read raw RedCap data into pandas dataframe; remove participants who didn't complete Drug Survey or any tasks
df = pd.read_csv('./Data/RawRedCap/PsychedelicsAim1Onli_DATA_2024-01-26_1412.csv', na_values=['NA']) #still need to specify which columns to include
#Drop rows with missing data we are certain we want
df = df.dropna(subset=['psycheduse_6month_nomic','task_data_vch_short_psychedelic_bl']) #ensures they finished surveyPerceptionSubstanceuse and did the first task
# Drop task_data_complete columns
task_complete = [col for col in df.columns if col.startswith('task_data') and col.endswith('_complete')]
df = df.drop(task_complete, axis=1)
# Drop qualifying tasks
QualifyingTasks = [col for col in df.columns if 'qualifying' in col]
df = df.drop(QualifyingTasks, axis=1)

#convert to an excel file to be analyzed using the matlab script
df.to_excel('./Data/ProcessedRedCap/BaselineDataTrimmed.xlsx', index=False, engine='openpyxl')



# %%
#Read into pandas dataframe once analyzed in matlab
df = pd.read_csv('./Data/Post_TaskAnalysisData/BaselinePracticeAnalyzed_26-Jan-2024.csv')

# %% Further modifications

#STOP!!!!! Still need to decide whether the cutoffs for lifetime amounts below is reasonable
#Append a column for people with heavy psychedelic use vs. low psychedelic use
def add_dichot_column_life(row):
    var = 'psycheduse_life_nomic'
    if row[f'{var}'] >= 50:
        return 'very high'
    if 20 <= row[f'{var}'] < 50:
        return 'high'
    if 10 <= row[f'{var}'] < 20:
        return 'medium'
    if 1 <= row[f'{var}'] < 10:
        return 'low'
    if row[f'{var}'] < 1:
        return 'naiive'
    
    
df['HighvLowUse_Life'] = df.apply(add_dichot_column_life, axis=1)

#Append a column for people using vs. not using in past YEAR
def add_dichot_column_year(row):
    var = 'psycheduse_year_nomic'
    if row[f'{var}'] > 1:
        return 'yes'
    if row[f'{var}'] < 1:
        return 'no'
    
df['psychedelicuse_yn_year'] = df.apply(add_dichot_column_year, axis=1)

#Append a column for people with heavy vs. low psychedelic use in the past 6 MONTHS
def add_dichot_column_6month(row):
    var = 'psycheduse_6month_nomic'
    if row[f'{var}'] > 1:
        return 'yes'
    if row[f'{var}'] < 1:
        return 'no'
    
df['psychedelicuse_yn_6month'] = df.apply(add_dichot_column_6month, axis=1)

#Append a column for people with heavy vs. low psychedelic use in the past MONTH
def add_dichot_column_month(row):
    var = 'psycheduse_month_nomic'
    if row[f'{var}'] > 1:
        return 'yes'
    if row[f'{var}'] < 1:
        return 'no'
    
df['psychedelicuse_yn_month'] = df.apply(add_dichot_column_month, axis=1)

#append a column for total ffmq score
def add_ffmq_column(row):
    timepoint = 'bl'
    return (row[f'ffmq_1_{timepoint}']+row[f'ffmq_2_{timepoint}']+row[f'ffmq_3_{timepoint}']+row[f'ffmq_4_{timepoint}']+row[f'ffmq_5_{timepoint}']+row[f'ffmq_6_{timepoint}']+row[f'ffmq_7_{timepoint}']+row[f'ffmq_8_{timepoint}']+row[f'ffmq_9_{timepoint}']+row[f'ffmq_10_{timepoint}']+row[f'ffmq_11_{timepoint}']+row[f'ffmq_12_{timepoint}']+row[f'ffmq_13_{timepoint}']+row[f'ffmq_14_{timepoint}']+row[f'ffmq_15_{timepoint}'])
df['ffmq_total'] = df.apply(add_ffmq_column, axis=1)

#Split data-set into only those without a diagnosis of psychosis
df_nopsychosis=df[df['psych_spectrum_v2']==0]
df_psychosis=df[df['psych_spectrum_v2']==1]


#############################################################################################################################################################

#############################################################################################################################################################
# %%Remove folks who fail task

####Descriptive statistics/data inspection#########################################################################################################################################################

# %% Basic 

#PDI
#PDI total: pdi_1, pdi_5, pdi_9, pdi_13, pdi_17, pdi_21, pdi_25, pdi_29, pdi_33, pdi_37, pdi_41, pdi_45, pdi_49, pdi_53, pdi_57, pdi_61, pdi_65, pdi_69, pdi_73, pdi_77, pdi_81
#PDI Distress: pdi_2, pdi_6, pdi_10, pdi_14, pdi_18, pdi_22, pdi_26, pdi_30, pdi_34, pdi_38, pdi_42, pdi_46, pdi_50, pdi_54, pdi_58, pdi_62, pdi_66, pdi_70, pdi_74, pdi_78, pdi_82
#PDI How Often Do you think about this: pdi_3,  pdi_7, pdi_11, pdi_15, pdi_19, pdi_23, pdi_27, pdi_31, pdi_35, pdi_39, pdi_43, pdi_47, pdi_51, pdi_55, pdi_59, pdi_61, pdi_67, pdi_71, pdi_75, pdi_79, pdi_83


#CHAT AH

#CHAT VH

#PsychSpectru

#Drug-induced psychosis

#Age

#PHQ9

#BAI
#'numbness', 'feeling_hot', 'wobbly', 'unable_to_relax', 'fearofworst', 'dizzy', 'heart_pounding', 'unsteady', 'terrified', 'nervous', 'choking', 'hands_trembling', 'shaky_unsteady', 'folosingcontrol', 'difficultybreathing', 'fearofdying', 'scared', 'indigestion', 'faint_lightheaded', 'face_flushed', 'hot_cold_sweats'


#FFMQ

#RAVEN




#Total use for each drug

# %%Assess normality w/Shapiro-Wilk test
#ACH rate
stat, p = shapiro(df_nopsychosis['ach_task_baseline_percent_yes_0'])
print('Statistics=%.3f, p=%.3f' % (stat, p))

# Interpret
alpha = 0.05
if p > alpha:
    print('normal' (ACH Rate))
else:
    print('Non-normal' (ACH-rate))

# %%VCH rate
stat, p = shapiro(df_nopsychosis['vch_short_psychedelic_bl_percent_yes_0'])
print('Statistics=%.3f, p=%.3f' % (stat, p))


# Interpret
alpha = 0.05
if p > alpha:
    print('normal' (vch Rate))
else:
    print('Non-normal' (vch-rate))



#############################################################################################################################################################
######### Data Visualizations
##Psychedelic year use vs:...

#ACH Threshold Scatterplot continuous data
a = 'psycheduse_year_nomic'
b = 'ach_task_baseline_threshold'
plot = sns.lmplot(x=a, y=b, data=df_nopsychosis, hue='psychedelicuse_yn_year')
plot.set_axis_labels("# SP uses past year", "ACH Threshold")
plt.subplots_adjust(top=0.9)
plot.fig.suptitle('Year SP uses vs. ACH Threshold')


#Bar graph comparing no vs. some use SPs past year



x = df_nopsychosis['psych_dayslastuse']

# %%ACH Threshold


#########################################################################################

# %%Blah





#############################################################################################################################################################
########GLMs (or median-based linear models if necessary)



##Psychedelic life time use vs:...

x = df['psycheduse_life_nomic'] #if we want to include covariates, just make this into a list of column names df[['blah', 'blah']]

# %%ACH Threshold
model_threshold = sm.OLS(df_nopsychosis['ach_task_baseline_threshold'], x, missing = 'drop').fit()
print(model_threshold.summary())

# %%ACH confidence yes
model_yes_confidence = sm.OLS(df_nopsychosis['ach_task_baseline_confidence_yes_0'], x).fit()
print(model_yes_confidence.summary())

model_no_confidence = sm.OLS(df_nopsychosis['ach_task_baseline_confidence_no_0'], x).fit()
print(model_no_confidence.summary())

# %%ACH rate
model_CHrate = sm.OLS(df_nopsychosis['ach_task_baseline_percent_yes_0'], x).fit()
print(model_CHrate.summary())

# %%ACH Percent yes at each intensity level
model_yes25 = sm.OLS(df_nopsychosis['ach_task_baseline_percent_yes_25'], x).fit()
print(model_yes25.summary())
model_yes50 = sm.OLS(df_nopsychosis['ach_task_baseline_percent_yes_50'], x).fit()
print(model_yes50.summary())
model_yes75 = sm.OLS(df_nopsychosis['ach_task_baseline_percent_yes_75'], x).fit()
print(model_yes75.summary())

# %%ACH HGF parameters
model_nu = sm.OLS(df_nopsychosis['ach_task_baseline_nu'], x).fit()
print(model_nu.summary())
model_omega = sm.OLS(df_nopsychosis['ach_task_baseline_omega'], x).fit()
print(model_omega.summary())
model_omega2 = sm.OLS(df_nopsychosis['ach_task_baseline_omega2'], x).fit()
print(model_omega2.summary())

# %% parameters vs. psychedelic use
# %%vch Threshold
model_threshold = sm.OLS(df_nopsychosis['vch_short_psychedelic_bl_threshold'], x).fit()
print(model_threshold.summary())


# %%vch confidence yes
model_yes_confidence = sm.OLS(df_nopsychosis['vch_short_psychedelic_bl_confidence_yes_0'], x).fit()
print(model_yes_confidence.summary())
model_no_confidence = sm.OLS(df_nopsychosis['vch_short_psychedelic_bl_confidence_no_0'], x).fit()
print(model_no_confidence.summary())


# %%vch rate
model_CHrate = sm.OLS(df_nopsychosis['vch_short_psychedelic_bl_percent_yes_0'], x).fit()
print(model_CHrate.summary())


# %%vch Percent yes at evch intensity level
model_yes25 = sm.OLS(df_nopsychosis['vch_short_psychedelic_bl_percent_yes_25'], x).fit()
print(model_yes25.summary())
model_yes50 = sm.OLS(df_nopsychosis['vch_short_psychedelic_bl_percent_yes_50'], x).fit()
print(model_yes50.summary())
model_yes75 = sm.OLS(df_nopsychosis['vch_short_psychedelic_bl_percent_yes_75'], x).fit()
print(model_yes75.summary())


# %%vch HGF parameters
model_nu = sm.OLS(df_nopsychosis['vch_short_psychedelic_bl_nu'], x).fit()
print(model_nu.summary())
model_omega = sm.OLS(df_nopsychosis['vch_short_psychedelic_bl_omega'], x).fit()
print(model_omega.summary())
model_omega2 = sm.OLS(df_nopsychosis['vch_short_psychedelic_bl_omega2'], x).fit()
print(model_omega2.summary())





##Time since last psychedelic use vs:...

x = df_nopsychosis['psych_dayslastuse']

# %%ACH Threshold
model_threshold = sm.OLS(df['ach_task_baseline_threshold'], x, missing = 'drop').fit()
print(model_threshold.summary())

# %%ACH confidence yes
model_yes_confidence = sm.OLS(df['ach_task_baseline_confidence_yes_0'], x).fit()
print(model_yes_confidence.summary())

model_no_confidence = sm.OLS(df['ach_task_baseline_confidence_no_0'], x).fit()
print(model_no_confidence.summary())

# %%ACH rate
model_CHrate = sm.OLS(df['ach_task_baseline_percent_yes_0'], x).fit()
print(model_CHrate.summary())

# %%ACH Percent yes at each intensity level
model_yes25 = sm.OLS(df['ach_task_baseline_percent_yes_25'], x).fit()
print(model_yes25.summary())
model_yes50 = sm.OLS(df['ach_task_baseline_percent_yes_50'], x).fit()
print(model_yes50.summary())
model_yes75 = sm.OLS(df['ach_task_baseline_percent_yes_75'], x).fit()
print(model_yes75.summary())

# %%ACH HGF parameters
model_nu = sm.OLS(df['ach_task_baseline_nu'], x).fit()
print(model_nu.summary())
model_omega = sm.OLS(df['ach_task_baseline_omega'], x).fit()
print(model_omega.summary())
model_omega2 = sm.OLS(df['ach_task_baseline_omega2'], x).fit()
print(model_omega2.summary())

# %% parameters vs. psychedelic use
# %%vch Threshold
model_threshold = sm.OLS(df['vch_short_psychedelic_bl_threshold'], x).fit()
print(model_threshold.summary())


# %%vch confidence yes
model_yes_confidence = sm.OLS(df['vch_short_psychedelic_bl_confidence_yes_0'], x).fit()
print(model_yes_confidence.summary())
model_no_confidence = sm.OLS(df['vch_short_psychedelic_bl_confidence_no_0'], x).fit()
print(model_no_confidence.summary())


# %%vch rate
model_CHrate = sm.OLS(df['vch_short_psychedelic_bl_percent_yes_0'], x).fit()
print(model_CHrate.summary())


# %%vch Percent yes at evch intensity level
model_yes25 = sm.OLS(df['vch_short_psychedelic_bl_percent_yes_25'], x).fit()
print(model_yes25.summary())
model_yes50 = sm.OLS(df['vch_short_psychedelic_bl_percent_yes_50'], x).fit()
print(model_yes50.summary())
model_yes75 = sm.OLS(df['vch_short_psychedelic_bl_percent_yes_75'], x).fit()
print(model_yes75.summary())


# %%vch HGF parameters
model_nu = sm.OLS(df['vch_short_psychedelic_bl_nu'], x).fit()
print(model_nu.summary())
model_omega = sm.OLS(df['vch_short_psychedelic_bl_omega'], x).fit()
print(model_omega.summary())
model_omega2 = sm.OLS(df['vch_short_psychedelic_bl_omega2'], x).fit()
print(model_omega2.summary())



#Viewing LME result
print(mixed_lm_result.summary())

#############################################################################################################################################################

######Graveyard Code
#usecols=['record_id','psyceduse_lastmonth_nomicro','psyceduse_6month_nomicro','psyceduse_year_nomicro','psyceduse_lastmonth','psyceduse_6month','psyceduse_year','psycheduse_life_nomic','psycheduse_life','psych_dayslastuse_nomicro','','','','','',''], index_col='record_id') #still need to specify which columns to include

# def add_dichot_column_year(row):
#     if row['psyceduse_year_nomicro'] >= 10:
#         return 'high'
#     if 2 <= row[f'{var}'] < 9:
#         return 'medium'
#     if row[f'{var}'] == 1:
#         return 'low'
#     if row[f'{var}'] < 1:
#         return 'none'
    
    
# df['HighvLowUse_year'] = df.apply(add_dichot_column_lilfe, axis=1)