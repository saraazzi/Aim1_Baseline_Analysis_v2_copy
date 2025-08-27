### Calculate the percentage of trials participants are selecting the high probability fractal by place in block
## First, calculate the percentage of trials that people pick the "correct" image -- the one that gives a reward 75% of time
# Filter for '0.85' in 'rewardProbChoice', then group by 'groupTrialNumber' and then .size to get the # of trials they picked lucky picture per trial in block
trials_correct = df_prl[df_prl['rewardProbChoice'] == 0.85].groupby('blockTrialNumber').size()
# Get the total counts for each 'blockTrialNumber' to calculate the percentage
total_trials = df_prl.groupby('blockTrialNumber').size()
# Step 3: Calculate the percentage of '0.85' choices for each 'groupTrialNumber'
percentage_correct = (trials_correct / total_trials) * 100

# Step 4: Plot the percentages
if plotit == True:
    try:
        plt.figure(figsize=(10, 6))  # Create a figure with a custom size
        plt.plot(percentage_correct.index, percentage_correct.values, marker='o', linestyle='-', color='green')
        plt.title('Percentage Correct by Trial w/in Block')
        plt.xlabel('Trials After Reversal')
        plt.ylabel('Percentage Correct (%)')
        plt.grid(True)  # Add grid for better readability
        if saveit == True:
            plt.savefig('../../results/descriptive/tasks/prl/PercentCorrectcollapsed.tif')
        if showme == True:
            plt.show()
    except Exception as e:
        print(f"Error occurred while plotting percentage_correct: {e}")