import pandas as pd
import numpy as np
import sys
import os
from sklearn.linear_model import LassoCV
from sklearn.utils import resample
import patsy
from joblib import Parallel, delayed


def lasso_bootstrap(dv, mod):
    # Setup paths
    base_path = "/home/msg74/lasso"
    output_dir = f"{base_path}/{mod}"
    os.makedirs(output_dir, exist_ok=True)
    
    # Load data
    df_foranalysis = pd.read_csv(f"/home/msg74/sobp_brms/covariate_dfs/df_{mod}.csv")  
    #Need to replace . with _ in the covariate names
    df_foranalysis = df_foranalysis.rename(columns=lambda x: x.replace(".", "_"))
    cov_path = f"/home/msg74/sobp_brms/covariate_vectors/{mod}_cov_vec.csv"  # Update this path    

    try:
        formula_base = "" # In case it crashes and it errors when trying to save the error message

        # Load covariates
        print(f"Loading data for {dv} with {mod}")
        thisstring = pd.read_csv(cov_path)
        firstcol = thisstring.columns.tolist()[0]
        variables = thisstring[firstcol].tolist() + [firstcol]
        variables = [x for x in variables if 'motivation_5.0' not in x]
        variables = [x.replace(".", "_")  # Replace periods with underscores
        for x in variables 
        if 'motivation_5.0' not in x]
        formula_base = " + ".join(variables) + " - 1"

        # Check data availability
        data = df_foranalysis.dropna(subset=[dv] + variables)
        if data.empty:
            raise ValueError("Insufficient data after NA removal")

        print(f"Formula being used: {dv} ~ {formula_base}")

        # Create design matrix
        y, X = patsy.dmatrices(f"{dv} ~ {formula_base}", data, return_type='dataframe')
        y = y.iloc[:, 0]
        mod_variables = X.columns.tolist()

        # Initialize results storage
        betas_df = pd.DataFrame(index=[dv], columns=mod_variables + ["n_iter"])
        bootstrap_df = pd.DataFrame(index=[dv], columns=mod_variables + ["avg_n_iter"])

        # Main LASSO fit
        print(f"Running main LASSO for {dv} with {mod}")

        lasso = LassoCV(cv=5, max_iter=10000, n_jobs=-1, random_state=42)
        lasso.fit(X, y)

        # Store coefficients and iterations
        betas_df.loc[dv, mod_variables] = lasso.coef_
        betas_df.loc[dv, "n_iter"] = lasso.n_iter_


        def process_bootstrap(X, y, bs):
            X_bs, y_bs = resample(X, y, random_state=bs)
            lasso_bs = LassoCV(cv=5, max_iter=100000, n_jobs=1, random_state=42)
            lasso_bs.fit(X_bs, y_bs)
            return {
                'coefs': lasso_bs.coef_,
                'n_iter': lasso_bs.n_iter_  # Track actual iterations used
            }

        print(f"Running bootstraps for {dv} with {mod}")
        results = Parallel(n_jobs=-1)(
            delayed(process_bootstrap)(X, y, bs)
            for bs in range(100)
        )

        print(f"We made it! Let's process some results for {dv} with {mod}")

        # # Aggregate results
        # retention = {
        #     var: (sum(1 for result in results if result['coefs'][i] != 0) / 100) * 100
        #     for i, var in enumerate(mod_variables)
        # }
        # avg_n_iter = np.mean([result['n_iter'] for result in results])
        # retained = {
        #     var: sum(1 for result in results if result["coefs"][i] != 0)
        #     for i, var in enumerate(mod_variables)
        # }

        # # Store bootstrap results
        # bootstrap_df.loc[dv, mod_variables] = retention
        # bootstrap_df.loc[dv, "avg_n_iter"] = avg_n_iter

        # Aggregate results
        retained = {
            var: (sum(1 for result in results if result["coefs"][i] != 0) / 100) * 100
            for i, var in enumerate(mod_variables)
        }
        avg_n_iter = np.mean([result['n_iter'] for result in results])  

        # Store bootstrap results
        bootstrap_df.loc[dv, mod_variables] = retained 
        bootstrap_df.loc[dv, "avg_n_iter"] = avg_n_iter

        # Save results
        betas_df.to_csv(f"{output_dir}/{dv}_betas.csv")
        bootstrap_df.to_csv(f"{output_dir}/{dv}_bootstrap.csv")


    except Exception as e:
        # Log the full error traceback
        import traceback
        error_msg = traceback.format_exc().replace('\n', ' | ')  # Sanitize for CSV
        pd.DataFrame({'error': [error_msg],'formula':formula_base}, index=[dv]).to_csv(f"{output_dir}/{dv}_insufficientdata.csv")
        print(f"CRAP heres the error_msg!\n {error_msg}")
        print(f"e is {e}")
    
if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python lasso_hpc.py <dv> <mod>")
        sys.exit(1)
        
    dv = sys.argv[1]
    mod = sys.argv[2]
    lasso_bootstrap(dv, mod)

    