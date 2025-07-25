import pandas as pd
import numpy as np
from scipy.stats import chi2_contingency, ttest_ind
from scipy.stats.contingency import expected_freq
import warnings

noraven_noasi_bestmatches = [137, 141, 186, 165, 174, 90, 111, 101, 89, 94, 135, 159, 122, 120, 114, 179, 117, 105, 119, 187]
noraven_bestmatches = [123, 151, 119, 141, 101, 545, 89, 107, 539, 158, 583, 162, 584, 179, 692, 572, 554, 169, 187, 555]
bestmatches_periodt = [187, 129, 91, 174, 60, 557, 107, 89, 116, 75, 137, 164, 674, 692, 158, 591, 550, 699, 149, 555]

def summarize_differences(dataframe, pilot_sample, columns, savepath):
    """
    Compare pilot sample to the rest of the dataframe using appropriate statistical tests.
    
    Args:
        dataframe (pd.DataFrame): The main dataframe
        pilot_sample (list): List of record_ids that constitute the pilot sample
        columns (list): List of column names to compare
        savepath (str): Path to save the results CSV
    
    Returns:
        pd.DataFrame: Results of statistical comparisons
    """
    
    # Create pilot and non-pilot subsets
    pilot_df = dataframe[dataframe['record_id'].isin(pilot_sample)].copy()
    non_pilot_df = dataframe[~dataframe['record_id'].isin(pilot_sample)].copy()
    
    results = []
    
    for col in columns:
        if col not in dataframe.columns:
            print(f"Warning: Column '{col}' not found in dataframe. Skipping.")
            continue
            
        # Remove NaN values for this comparison
        pilot_values = pilot_df[col].dropna()
        non_pilot_values = non_pilot_df[col].dropna()
        
        if len(pilot_values) == 0 or len(non_pilot_values) == 0:
            print(f"Warning: No valid data for column '{col}'. Skipping.")
            continue
        
        # Determine if variable is categorical or continuous
        # Consider it categorical if it has fewer than 10 unique values or is object/string type
        unique_values = dataframe[col].dropna().nunique()
        is_categorical = (unique_values <= 10) or (dataframe[col].dtype == 'object') or (dataframe[col].dtype.name == 'category')
        
        if is_categorical:
            # Chi-square test for categorical variables
            # Create contingency table
            try:
                # Get all possible categories from both groups
                all_categories = sorted(list(set(pilot_values.unique()) | set(non_pilot_values.unique())))
                
                for category in all_categories:
                    pilot_count = (pilot_values == category).sum()
                    pilot_total = len(pilot_values)
                    pilot_prop = pilot_count / pilot_total if pilot_total > 0 else 0
                    
                    non_pilot_count = (non_pilot_values == category).sum()
                    non_pilot_total = len(non_pilot_values)
                    non_pilot_prop = non_pilot_count / non_pilot_total if non_pilot_total > 0 else 0
                    
                    # Create 2x2 contingency table for this category
                    contingency_table = np.array([
                        [pilot_count, pilot_total - pilot_count],
                        [non_pilot_count, non_pilot_total - non_pilot_count]
                    ])
                    
                    # Check if chi-square assumptions are met (expected freq >= 5)
                    expected = expected_freq(contingency_table)
                    if np.all(expected >= 5) and contingency_table.sum() > 0:
                        chi2_stat, p_value, dof, expected = chi2_contingency(contingency_table)
                        test_used = "Chi-square"
                        warning = ""
                    else:
                        chi2_stat, p_value = np.nan, np.nan
                        test_used = "Chi-square (invalid)"
                        warning = "Low expected frequencies"
                    
                    results.append({
                        'variable': col,
                        'category': category,
                        'test_used': test_used,
                        'statistic': chi2_stat,
                        'p_value': p_value,
                        'pilot_count': pilot_count,
                        'pilot_total': pilot_total,
                        'pilot_proportion': pilot_prop,
                        'non_pilot_count': non_pilot_count,
                        'non_pilot_total': non_pilot_total,
                        'non_pilot_proportion': non_pilot_prop,
                        'pilot_mean': np.nan,
                        'pilot_std': np.nan,
                        'non_pilot_mean': np.nan,
                        'non_pilot_std': np.nan,
                        'warning': warning
                    })
                    
            except Exception as e:
                results.append({
                    'variable': col,
                    'category': 'ERROR',
                    'test_used': 'Chi-square (failed)',
                    'statistic': np.nan,
                    'p_value': np.nan,
                    'pilot_count': len(pilot_values),
                    'pilot_total': len(pilot_values),
                    'pilot_proportion': np.nan,
                    'non_pilot_count': len(non_pilot_values),
                    'non_pilot_total': len(non_pilot_values),
                    'non_pilot_proportion': np.nan,
                    'pilot_mean': np.nan,
                    'pilot_std': np.nan,
                    'non_pilot_mean': np.nan,
                    'non_pilot_std': np.nan,
                    'warning': f"Error: {str(e)}"
                })
        
        else:
            # T-test for continuous variables
            try:
                # Calculate descriptive statistics
                pilot_mean = pilot_values.mean()
                pilot_std = pilot_values.std()
                non_pilot_mean = non_pilot_values.mean()
                non_pilot_std = non_pilot_values.std()
                
                # Perform two-tailed t-test
                t_stat, p_value = ttest_ind(pilot_values, non_pilot_values, equal_var=False)
                
                results.append({
                    'variable': col,
                    'category': 'continuous',
                    'test_used': 'Two-tailed t-test',
                    'statistic': t_stat,
                    'p_value': p_value,
                    'pilot_count': len(pilot_values),
                    'pilot_total': len(pilot_values),
                    'pilot_proportion': np.nan,
                    'non_pilot_count': len(non_pilot_values),
                    'non_pilot_total': len(non_pilot_values),
                    'non_pilot_proportion': np.nan,
                    'pilot_mean': pilot_mean,
                    'pilot_std': pilot_std,
                    'non_pilot_mean': non_pilot_mean,
                    'non_pilot_std': non_pilot_std,
                    'warning': ""
                })
                
            except Exception as e:
                results.append({
                    'variable': col,
                    'category': 'continuous',
                    'test_used': 'T-test (failed)',
                    'statistic': np.nan,
                    'p_value': np.nan,
                    'pilot_count': len(pilot_values),
                    'pilot_total': len(pilot_values),
                    'pilot_proportion': np.nan,
                    'non_pilot_count': len(non_pilot_values),
                    'non_pilot_total': len(non_pilot_values),
                    'non_pilot_proportion': np.nan,
                    'pilot_mean': np.nan,
                    'pilot_std': np.nan,
                    'non_pilot_mean': np.nan,
                    'non_pilot_std': np.nan,
                    'warning': f"Error: {str(e)}"
                })
    
    # Convert to DataFrame with reorganized columns
    results_df = pd.DataFrame(results)
    
    # Reorganize columns so pilot columns are followed by corresponding non-pilot columns
    column_order = [
        'variable', 'category', 'test_used', 'statistic', 'p_value',
        'pilot_count', 'non_pilot_count',
        'pilot_total', 'non_pilot_total', 
        'pilot_proportion', 'non_pilot_proportion',
        'pilot_mean', 'non_pilot_mean',
        'pilot_std', 'non_pilot_std',
        'warning'
    ]
    
    results_df = results_df[column_order]
    
    # Add significance flags
    results_df['significant_05'] = results_df['p_value'] < 0.05
    results_df['significant_01'] = results_df['p_value'] < 0.01
    results_df['significant_001'] = results_df['p_value'] < 0.001
    
    # Save results
    results_df.to_csv(savepath, index=False)
    print(f"Results saved to: {savepath}")
    
    # Print summary
    n_significant = results_df['significant_05'].sum()
    total_tests = len(results_df)
    print(f"\nSummary:")
    print(f"Total comparisons: {total_tests}")
    print(f"Significant differences (p < 0.05): {n_significant}")
    
    if n_significant > 0:
        print(f"\nSignificant differences found in:")
        sig_results = results_df[results_df['significant_05'] == True].sort_values('p_value')
        for _, row in sig_results.iterrows():
            if row['category'] == 'continuous':
                print(f"  {row['variable']}: t = {row['statistic']:.3f}, p = {row['p_value']:.4f}")
                print(f"    Pilot: M = {row['pilot_mean']:.2f}, SD = {row['pilot_std']:.2f}")
                print(f"    Non-pilot: M = {row['non_pilot_mean']:.2f}, SD = {row['non_pilot_std']:.2f}")
            else:
                print(f"  {row['variable']} ({row['category']}): χ² = {row['statistic']:.3f}, p = {row['p_value']:.4f}")
                print(f"    Pilot: {row['pilot_count']}/{row['pilot_total']} ({row['pilot_proportion']:.1%})")
                print(f"    Non-pilot: {row['non_pilot_count']}/{row['non_pilot_total']} ({row['non_pilot_proportion']:.1%})")
    
    return results_df

# Define the columns to compare
comparison_columns = ["sex_v2","mental_illness2_v2", "psych_spectrum_v2", "schizophrenia_spectrum",
           "mood_disorder", "mental_illness_dx_current_9", "addiction", "anxiety_disorder",
           "mental_illness_dx_current_30", "trauma_disorder", "eating_disorder", "personality_disorder",
           "neurodevelopmental","sleep_disorder", "medication_current_v2", "antipsychotic", "serotonergics",
           "simulant_medication", "benzos", "nonbenzo_anxiolytics", "nonbenzo_sedatives",
           "opioid_agonists", "opioid_antagonists", "alc_month_yn", "sedatives_month_yn",
           "mj_month_yn", "atypicals_month_yn", "stimulants_month_yn",
           "alc_lifetime", "sedatives_life_yn", "mj_lifetime",
           "atypicals_life_yn", "stimulants_life_yn"]

### Loop through the IDs and summarize differences
savepathbase = "../../results/pilotsamples"
results = {}
for ids, label in zip([bestmatches_periodt, noraven_bestmatches, noraven_noasi_bestmatches],["bestmatches_periodt", "noraven_bestmatches", "noraven_noasi_bestmatches"]):
    results[label] = summarize_differences(df, ids, columns=comparison_columns, savepath=savepathbase + f"/{label}_differences.csv")


