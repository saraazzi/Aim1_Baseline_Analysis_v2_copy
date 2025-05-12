################# PRL ################################################################################################################################################################
######################################################################################################################################################################################
# ####################################################################################################################################################################################
# Function that converts PRL JSON string into dataframe
def process_json_string(compressed_str):
    decoded_bytes = base64.b64decode(compressed_str)
    decompressed_str = gzip.decompress(decoded_bytes).decode('utf-8')
    data_dict = json.loads(decompressed_str)
    
    # Extract 'data' key, record id, and project id
    data_array = data_dict.get("data", [])
    record_id = data_dict.get('recordId', 'N/A')
    project_id = data_dict.get('projectId', 'N/A')
    
    # Add 'record_id' and 'projectId' to each row in data_array
    for row in data_array:
        row['record_id'] = record_id
        row['projectId'] = project_id
    
    return data_array

### Convert all of the JSON strings into dataframes and then concatenate together. 
# List to hold DataFrames
dataframes_prl_list = []
# For each subject, decompress the JSON string, convert to dataframe, add to list of dataframes
for index,row in df.iterrows():
    if isinstance(df.loc[index,'task_data_prltask'],str):
        compressed_string_prl = df.loc[index,'task_data_prltask']
        decompressed_prl_data_array = process_json_string(compressed_string_prl)
        #convert to PANDAS dataframe
        decompressed_prl_df = pd.DataFrame(decompressed_prl_data_array)
        #append dataframe to list of dataframes
        dataframes_prl_list.append(decompressed_prl_df)

#Concatenate dataframes
df_prl = pd.concat(dataframes_prl_list, ignore_index=True)

#replace fractal1 etc. with just 1,2, and 3
df_prl = df_prl.replace('fractal1', 1)
df_prl = df_prl.replace('fractal2', 2)
df_prl = df_prl.replace('fractal3', 3)

#convert the fractal numbers to integers
df_prl['choice'] = df_prl['choice'].astype(int)
# at some point may want to replace np.nan with NaN df_prl = df_prl.replace(np.nan,np.nan)

#convert record_id to integer to match df
df_prl['record_id'] = df_prl['record_id'].astype(int)

#Replace -999 with NaNs
df_prl = df_prl.replace(-999,np.nan)

# Add a column telling us which fractal was the lucky picture for that round
def determine_luckypicture(row):
    if row['rewardProbFractal1'] == 0.85:
        return 1
    elif row['rewardProbFractal2'] == 0.85:
        return 2
    elif row['rewardProbFractal3'] == 0.85:
        return 3
    else:
        return np.nan  # In case none of the conditions are met
df_prl['luckypicture'] = df_prl.apply(determine_luckypicture, axis=1)

df_prl['luckypicture'] = df_prl['luckypicture'].astype('float64')


################# Calculate behavioral metrics for each participant and append to dataframe ##########################################################################################


#####This function takes the number of trials that meet a certain criteria and then appends a column to the dataframe w/%of total trials meeting those criteria
def get_percent_trials_per_participant(dataframe,colname,colvaluetocount,newcolname):

    dataframe['keyChoice']= dataframe['keyChoice'].fillna(-999)

    number_trials = dataframe[dataframe[colname]==colvaluetocount].groupby('record_id').size()
    total_trials = dataframe.groupby('record_id').size()
    percent_trials = (number_trials/total_trials) * 100
    percent_trials_df = percent_trials.reset_index(name=newcolname)
    newdataframe = dataframe.merge(percent_trials_df,on='record_id')

    dataframe['keyChoice'] = dataframe['keyChoice'].replace({-999:np.nan})

    return newdataframe
#you need to set it equal to do "dataframe = get_percent_trials_per_participant" to actually modify the dataframe


#Calculate the % of trials that each participant is picking the right answer and appends as column:
df_prl = get_percent_trials_per_participant(dataframe=df_prl,colname='rewardProbChoice',colvaluetocount=0.85,newcolname='%Correct')

##Which participants are performing worse than chance? 
grouped_record_id = df_prl.groupby('record_id')['%Correct'].mean().reset_index()

worse_than_chance = []
for row in range(len(grouped_record_id)):
    if grouped_record_id.iloc[row]['%Correct']<34:
        worse_than_chance.append(grouped_record_id.iloc[row]['record_id'])
        
print(f'Subjects performing worse than chance: {worse_than_chance} REMOVED from analysis')
print(f'In total, {len(worse_than_chance)} performed worse than chance and were REMOVED form analysis')




##Which participants are not responding 10% of the time? 
#Calculate the % of trials that each participant is not responding
df_prl = get_percent_trials_per_participant(dataframe=df_prl,colname='keyChoice',colvaluetocount=-999,newcolname='%NoResponse')
grouped_record_id = df_prl.groupby('record_id')['%NoResponse'].mean().reset_index()
#now find who doesn't respond >10% of them time
non_responders = []
for row in range(len(grouped_record_id)):
    if grouped_record_id.iloc[row]['%NoResponse']>10:
        non_responders.append(grouped_record_id.iloc[row]['record_id'])
print(f'Subjects REMOVED from analysis who gave non-responses >10% of the time: {non_responders}')
print(f'In total, {len(non_responders)} participants responded >10% of the time and were REMOVED from analysis') 


##Determine whether each trial represents a win-stay or a lose shift
win_stay_lose_stay = []

df_prl.reset_index(inplace=True)

for row in range(len(df_prl)):
    if (row-1) <0 or df_prl.loc[row,'record_id']!=df_prl.loc[(row-1),'record_id'] or pd.isna(df_prl.loc[row,'outcome']) or pd.isna(df_prl.loc[(row-1),'outcome']) :
        win_stay_lose_stay.append(np.nan)    
    else:
        if df_prl.loc[(row-1),'outcome']==1 and df_prl.loc[row,'rewardProbChoice']==df_prl.loc[(row-1),'rewardProbChoice']:
            win_stay_lose_stay.append('win-stay')
        elif df_prl.loc[(row-1),'outcome']==1 and df_prl.loc[row,'rewardProbChoice']!=df_prl.loc[(row-1),'rewardProbChoice']:
            win_stay_lose_stay.append('win-switch')
        elif df_prl.loc[(row-1),'outcome']==0 and df_prl.loc[row,'rewardProbChoice']!=df_prl.loc[(row-1),'rewardProbChoice']:
            win_stay_lose_stay.append('lose-switch')
        elif df_prl.loc[(row-1),'outcome']==0 and df_prl.loc[row,'rewardProbChoice']==df_prl.loc[(row-1),'rewardProbChoice']:
            win_stay_lose_stay.append('lose-stay')
        else:
            print(f'Problem Row: \n{df_prl.loc[row,:]}\n\nRow Above:\n{df_prl.loc[row-1,:]}')

df_prl = df_prl.copy()

#Add this as a column            
df_prl['win_stay_lose_switch'] = win_stay_lose_stay

            
##Append columns for the % of trials that are win-stay, lose-shift, etc.
df_prl = get_percent_trials_per_participant(dataframe=df_prl,colname='win_stay_lose_switch',colvaluetocount='win-stay',newcolname='win_stay_percent')
df_prl = get_percent_trials_per_participant(df_prl,'win_stay_lose_switch','lose-stay','lose_stay_percent')
df_prl = get_percent_trials_per_participant(df_prl,'win_stay_lose_switch','lose-switch','lose_switch_percent')
df_prl = get_percent_trials_per_participant(df_prl,'win_stay_lose_switch','win-switch','win_switch_percent')

##Which participants do not exhibit win-stay behavior at least 33% of the time? 
grouped_record_id = df_prl.groupby('record_id')['win_stay_percent'].mean().reset_index()
low_win_stay = []
for row in range(len(grouped_record_id)):
    if grouped_record_id.iloc[row]['win_stay_percent']<34:
        low_win_stay.append(grouped_record_id.iloc[row]['record_id'])
print(f'Subjects removed from analysis staying after a win <34% of the time: {low_win_stay}')
print(f'In total, {len(low_win_stay)} participants stayed after a win <34% of the time... Maybe we should remove them?')  

##Which participants do not exhibit ANY (less than 1% or <3 trials) lost-stay behavior, suggesting they did not understand the instructions?
no_lose_stay = []
grouped_record_id = df_prl.groupby('record_id')['lose_stay_percent'].mean().reset_index()
for row in range(len(grouped_record_id)):
    if grouped_record_id.iloc[row]['lose_stay_percent']<1:
        no_lose_stay.append(grouped_record_id.iloc[row]['record_id'])
print(f'Subjects removed from analysis who stay after a loss <1% of the time (<3 trials): {no_lose_stay}')
print(f'In total, {len(no_lose_stay)} participants stayed after a loss <1% of the time and were removed from  analysis') 
print('If such low lose-stay behavior, it suggests they did not understand the rules and think lucky picture ALWAYS gives reward')

        
##Show win-stay vs. lose shift and whatnot behavior for each participant on the same axis
df_prl_graphing = df_prl[['record_id','win_stay_percent','win_switch_percent','lose_stay_percent','lose_switch_percent']]
ax = df_prl_graphing.groupby('record_id').mean().plot(kind='bar',figsize=(20,10))
ax.set_title('Win/Lose, Switch/Stay per Participant')
ax.set_xlabel('Record Id')
ax.set_ylabel('% Of Responses')
ax.set_ylim([0,100])
# Add a horizontal dotted line at y=30
ax.axhline(y=34, color='r', linestyle=':', linewidth=2)
ax.axhline(y=1, color='y', linestyle=':', linewidth=2)
plt.show()

#####Plot results above for each participant in one figure
fig, axes = plt.subplots(nrows=2, ncols=1, figsize=(12, 14))

# %Correct Trials for each Participant
df_correct = df_prl.dropna(subset=['%Correct'])
sns.barplot(x='record_id', y='%Correct', data=df_correct, ax=axes[0])
axes[0].set_xlabel('Record ID')
axes[0].set_ylabel('% Correct Trials')
axes[0].set_title('Accuracy by Participant')
axes[0].axhline(y=34, color='r', linestyle=':', linewidth=4)
axes[0].set_ylim([0,100])


# %null responses for each participant
df_null = df_prl.dropna(subset='%NoResponse')
sns.barplot(x='record_id', y='%NoResponse', data=df_null, ax=axes[1])
axes[1].set_xlabel('Record ID')
axes[1].set_ylabel('% No Response Trials')
axes[1].set_title('No Responses by Participant')
axes[1].set_ylim([0,100])
axes[1].axhline(y=10, color='b',linestyle=':', linewidth=4)

plt.tight_layout()  # Adjust layout to make room for the plots' titles and labels
plt.show()

# Remove participants
df_prl=df_prl[~(df_prl['record_id'].isin(non_responders))]
# df_prl=df_prl[~(df_prl['record_id'].isin(low_win_stay))]
df_prl=df_prl[~(df_prl['record_id'].isin(no_lose_stay))]
df_prl=df_prl[~(df_prl['record_id'].isin(worse_than_chance))]

#Add a column which indicates whether they were  in the first half or second half (low vs. high volatility) -- IE first or last 130 trials
df_prl['volatility'] = df_prl.apply(lambda row: 'high' if row['trial'] >130 else 'low',axis=1)

#split dataframe into high vs. low datframe
df_high_vol = df_prl[df_prl['volatility']=='high']
df_low_vol = df_prl[df_prl['volatility']=='low']

#Calculate the above accuracy, null responses, win/stay/lose separately for diff volatilities then merge as new columns into og dataframe for analysis
df_high_vol = get_percent_trials_per_participant(dataframe=df_high_vol,colname='rewardProbChoice',colvaluetocount=0.85,newcolname='%Correct_high_vol')
df_low_vol = get_percent_trials_per_participant(dataframe=df_low_vol,colname='rewardProbChoice',colvaluetocount=0.85,newcolname='%Correct_low_vol')
df_high_vol = get_percent_trials_per_participant(dataframe=df_high_vol,colname='keyChoice',colvaluetocount=-999,newcolname='%NoResponse_highvol')
df_low_vol = get_percent_trials_per_participant(dataframe=df_low_vol,colname='keyChoice',colvaluetocount=-999,newcolname='%NoResponse_lowvol')

df_prl = pd.concat([df_low_vol,df_high_vol])

#Find who is not performing better than chance for high and low volatility
grouped_record_id = df_prl.groupby('record_id')['%Correct_high_vol'].mean().reset_index()
non_responders = []
for row in range(len(grouped_record_id)):
    if grouped_record_id.iloc[row]['%Correct_high_vol']<34:
        non_responders.append(grouped_record_id.iloc[row]['record_id'])
print(f'Subjects who performed worse than chance: {non_responders} in HIGH VOLATILITY CONDITION')
print(f'In total, {len(non_responders)} participants performed worse than chance inin HIGH VOLATILITY CONDITION')
grouped_record_id = df_prl.groupby('record_id')['%Correct_low_vol'].mean().reset_index()
non_responders = []
for row in range(len(grouped_record_id)):
    if grouped_record_id.iloc[row]['%Correct_low_vol']<34:
        non_responders.append(grouped_record_id.iloc[row]['record_id'])
print(f'Subjects who performed worse than chance: {non_responders} in LOW VOLATILITY CONDITION')
print(f'In total, {len(non_responders)} participants performed worse than chance inin LOW VOLATILITY CONDITION')


#now find who does NOT responds >10% of them time for both conditions
grouped_record_id = df_prl.groupby('record_id')['%NoResponse_highvol'].mean().reset_index()
non_responders = []
for row in range(len(grouped_record_id)):
    if grouped_record_id.iloc[row]['%NoResponse_highvol']>10:
        non_responders.append(grouped_record_id.iloc[row]['record_id'])
print(f'Subjects who did not respond >10% of the time: {non_responders} in HIGH VOLATILITY CONDITION')
print(f'In total, {len(non_responders)} participants failed to respond >10% of the time in HIGH VOLATILITY CONDITION')
grouped_record_id = df_prl.groupby('record_id')['%NoResponse_lowvol'].mean().reset_index()
non_responders = []
for row in range(len(grouped_record_id)):
    if grouped_record_id.iloc[row]['%NoResponse_lowvol']>10:
        non_responders.append(grouped_record_id.iloc[row]['record_id'])
print(f'Subjects who did not respond >10% of the time: {non_responders} in LOW VOLATILITY CONDITION')
print(f'In total, {len(non_responders)} participants failed to respond >10% of the time in LOW VOLATILITY CONDITION')


###### Plotting above results

#Make long dataset so we can look at accuracy by condition for each participant
df_vol_acc = df_prl.melt(id_vars=['record_id'],value_vars=['%Correct_high_vol','%Correct_low_vol'],var_name='highvlow_vol',value_name='%CorrectTrials')
df_vol_acc.drop_duplicates(inplace=True)

#same for null responses
df_vol_null = df_prl.melt(id_vars=['record_id'],value_vars=['%NoResponse_highvol','%NoResponse_lowvol'],var_name='highvlow_vol',value_name='%NoResponseTrials')
df_vol_null.drop_duplicates(inplace=True)

### Plot above results for low vs high vlatility  conditions
fig, axes = plt.subplots(nrows=2, ncols=1, figsize=(12, 14))

#Accuracy:
plt.plot()
axes[0] = sns.barplot(x='record_id',y='%CorrectTrials',hue='highvlow_vol',data=df_vol_acc, ax=axes[0])
axes[0].set_xlabel('Record ID')
axes[0].set_ylabel('% Trials Picking Right Image')
axes[0].set_title('Accuracy by Participant and Volatility')
axes[0].set_ylim([0,100])
# Add a horizontal dotted line at y=34
axes[0].axhline(y=34, color='r', linestyle=':', linewidth=2)

#Nonresponses:

axes[1] = sns.barplot(x='record_id',y='%NoResponseTrials',hue='highvlow_vol',data=df_vol_null, ax=axes[1])
axes[1].set_xlabel('Record ID')
axes[1].set_ylabel('Non-Responses (%)')
axes[1].set_title('Nonresponses by Participant and Volatility')
axes[1].set_ylim([0,100])
# Add a horizontal dotted line at y=10
axes[1].axhline(y=10, color='r', linestyle=':', linewidth=2)