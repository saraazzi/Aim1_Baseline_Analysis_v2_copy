### Find the optimal sample of 20 that is able to satisfy being within 10% on key variables

import pandas as pd
import numpy as np
import sys


# --- CONFIGURATION ---
N = 20
MAX_DIFF = 0.10  # 10%
MAX_ITER = 10000
np.random.seed(42)

# --- LOAD DATA AND DEFINE SUBSET TO DRAW FROM ---
df = pd.read_csv("./df_final.csv")

df = df.dropna(subset=['task_data_prltask'])  # Ensure we only work with those who have PRL task data since thats what we need for the greedy analysis


# --- Get command line arguments ---
criteria = sys.argv[1] # Grab 2nd argument from command line

# Define missing_ravenasi subset as default pool to draw from
noraven = df["raven_total"].isna()
student = df["student_yn"] == 1
noasi = df["asi_2_bl"].isna()

if criteria == "ravenasi":
    # If criteria is 'ravenasi', we want to include those with missing ASI and Raven scores
    sample = noraven & noasi & student
elif criteria == "raven":
    # If criteria is 'raven', we want to include those with missing Raven scores only
    sample = noraven & student
elif criteria == "none":
    sample = student

df_to_drawfrom = df[sample].copy()

# --- VARIABLES TO MATCH ---
# race_levels = sorted(df['race_v2'].dropna().unique())
sex_levels = sorted(df["sex_v2"].dropna().unique())
substance_month = ['alc_month_yn', 'sedatives_month_yn', 'mj_month_yn', 'atypicals_month_yn', 'stimulants_month_yn']
substance_life = ['alc_lifetime', 'sedatives_life_yn', 'mj_lifetime', 'atypicals_life_yn', 'stimulants_life_yn']

def get_percentages(subdf, total):
    # Returns dict: {('Race', 1): pct, ...}
    out = {}
    # # Race
    # for r in race_levels:
    #     out[('Race', r)] = (subdf['race_v2'] == r).sum() / total if total else 0
    # Sex
    for s in sex_levels:
        out[('Sex', s)] = (subdf['sex_v2'] == s).sum() / total if total else 0
    # Any Psych Diagnosis
    out[('Any Psych Diagnosis', 1)] = (subdf['mental_illness2_v2'] == 1).sum() / total if total else 0
    # Any Psych Med
    out[('Any Psych Med', 1)] = (subdf['medication_current_v2'] == 1).sum() / total if total else 0
    # Substance Use (Past Month)
    for col in substance_month:
        out[(col, 1)] = (subdf[col] == 1).sum() / total if total else 0
    # Substance Use (Lifetime)
    for col in substance_life:
        out[(col, 1)] = (subdf[col] == 1).sum() / total if total else 0
    return out

def max_diff(pct1, pct2):
    # Returns the maximum absolute difference across all keys
    return max(abs(pct1[k] - pct2[k]) for k in pct1)

# --- MAIN ALGORITHM ---
N = 20
MAX_DIFF = 0.10  # 10%
MAX_ITER = 10000
np.random.seed(42)

drawfrom_indices = df_to_drawfrom.index.tolist()

best_selection = None
best_score = float('inf')

for _ in range(1000):  # Try 1000 random starts
    if len(drawfrom_indices) < N:
        break  # Not enough in pool to draw from
    selected = np.random.choice(drawfrom_indices, N, replace=False)
    rest = df.drop(selected)
    sel_df = df.loc[selected]
    rest_df = rest

    sel_pct = get_percentages(sel_df, len(sel_df))
    rest_pct = get_percentages(rest_df, len(rest_df))
    score = max_diff(sel_pct, rest_pct)

    # Try to improve by swapping
    improved = True
    iter_count = 0
    while improved and score > MAX_DIFF and iter_count < MAX_ITER:
        improved = False
        for out_idx in selected:
            for in_idx in set(drawfrom_indices) - set(selected):
                new_sel = list(selected)
                new_sel.remove(out_idx)
                new_sel.append(in_idx)
                new_rest = df.drop(new_sel)
                new_sel_df = df.loc[new_sel]
                new_rest_df = new_rest
                new_sel_pct = get_percentages(new_sel_df, len(new_sel_df))
                new_rest_pct = get_percentages(new_rest_df, len(new_rest_df))
                new_score = max_diff(new_sel_pct, new_rest_pct)
                if new_score < score:
                    selected = new_sel
                    score = new_score
                    improved = True
                    break
            if improved:
                break
        iter_count += 1

    if score < best_score:
        best_score = score
        best_selection = selected
        if best_score <= MAX_DIFF:
            break

best_selection_records = df.loc[best_selection, 'record_id'].tolist()
# --- OUTPUT ---
print(f"Best max difference: {best_score:.3f}")
print("Selected record_ids:", best_selection_records)
print("Percentages in selected group:")
print(get_percentages(df.loc[best_selection], N))
print("Percentages in rest of sample:")
print(get_percentages(df.drop(best_selection), len(df) - N))

# Save the selected record_ids to a file in the working directory
with open("pilot_yale_students.txt", "w") as f:
    for rid in best_selection_records:
        f.write(f"{rid}\n")
print("Saved selected record_ids to pilot_yale_students.txt")