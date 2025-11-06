def compile_diagnostics(basepath, model):
    """
    Compile all diagnostic CSV files for a given model and create summary.
    
    Args:
        basepath: Base path to the model directory
        model: Model name (e.g., 'life_stripped')
    """
    
    diagnostics_dir = os.path.join(basepath, model, "results", "diagnostics")
    
    # Find all diagnostic CSV files
    csv_pattern = os.path.join(diagnostics_dir, "*_diagnostics.csv")
    csv_files = glob.glob(csv_pattern)
    
    if not csv_files:
        print(f"No diagnostic CSV files found in {diagnostics_dir}")
        return
    
    print(f"\nFound {len(csv_files)} diagnostic CSV files")
    
    # Read and combine all CSV files
    dfs = []
    for csv_file in csv_files:
        df = pd.read_csv(csv_file)
        dfs.append(df)
    
    combined_df = pd.concat(dfs, ignore_index=True)
    
    # Save combined CSV
    combined_csv_path = os.path.join(diagnostics_dir, "all_diagnostics_combined.csv")
    combined_df.to_csv(combined_csv_path, index=False)
    print(f"Combined CSV saved to: {combined_csv_path}")
    
    # Print available columns for debugging
    print(f"\nAvailable columns in diagnostic data:")
    print(combined_df.columns.tolist())
    
    # Generate summary
    summary_path = os.path.join(diagnostics_dir, "diagnostics_summary.txt")
    
    with open(summary_path, 'w') as f:
        f.write("="*80 + "\n")
        f.write(f"MODEL DIAGNOSTICS SUMMARY: {model}\n")
        f.write("="*80 + "\n\n")
        
        f.write(f"Total DVs processed: {len(combined_df)}\n\n")
        
        # Helper function to safely check for column and generate summary
        def write_metric_summary(col_name, title, threshold_check, threshold_desc):
            f.write("="*80 + "\n")
            f.write(f"{title}\n")
            f.write("="*80 + "\n")
            
            if col_name not in combined_df.columns:
                f.write(f"Column '{col_name}' not found in data\n\n")
                return
            
            valid = combined_df[col_name].notna()
            n_valid = valid.sum()
            
            if n_valid > 0:
                problem = combined_df[valid & threshold_check(combined_df[col_name])]
                pct = (len(problem) / n_valid) * 100
                
                f.write(f"{len(problem)} / {n_valid} DVs ({pct:.1f}%) {threshold_desc}\n\n")
                
                if len(problem) > 0:
                    f.write("Affected DVs:\n")
                    for _, row in problem.iterrows():
                        f.write(f"  - {row['dv']}: {row[col_name]:.4f}\n")
            else:
                f.write(f"No valid {col_name} tests\n")
            
            f.write("\n")
        
        # DHARMa diagnostics
        write_metric_summary(
            'dharma_heteroscedasticity_pval',
            'DHARMa HETEROSCEDASTICITY (p < 0.05 indicates problem)',
            lambda x: x < 0.05,
            'show heteroscedasticity'
        )
        
        write_metric_summary(
            'dharma_uniformity_pval',
            'DHARMa UNIFORMITY TEST (p < 0.05 indicates distributional problem)',
            lambda x: x < 0.05,
            'show non-uniform residuals'
        )
        
        write_metric_summary(
            'dharma_dispersion_pval',
            'DHARMa DISPERSION TEST (p < 0.05 indicates over/under-dispersion)',
            lambda x: x < 0.05,
            'show dispersion problems'
        )
        
        write_metric_summary(
            'dharma_outlier_pval',
            'DHARMa OUTLIER TEST (p < 0.05 indicates outlier problem)',
            lambda x: x < 0.05,
            'show outlier problems'
        )
        
        # Linearity check
        write_metric_summary(
            'linearity_check_cor',
            'LINEARITY CHECK (correlation < 0.95 indicates potential nonlinearity)',
            lambda x: x < 0.95,
            'show potential nonlinearity'
        )
        
        # Error scatter diagnostics
        write_metric_summary(
            'error_scatter_avg_vs_x_cor',
            'ERROR SCATTER VS X (|r| > 0.3 indicates potential issue)',
            lambda x: x.abs() > 0.3,
            'show strong residual-predictor correlation'
        )
        
        write_metric_summary(
            'error_scatter_avg_vs_y_cor',
            'ERROR SCATTER VS Y (|r| > 0.3 indicates systematic bias)',
            lambda x: x.abs() > 0.3,
            'show systematic prediction bias'
        )
        
        # Posterior correlations
        f.write("="*80 + "\n")
        f.write("POSTERIOR CORRELATIONS (|r| > 0.7 with spvar)\n")
        f.write("="*80 + "\n")
        
        if 'correlated_variables' in combined_df.columns:
            corr_problem = combined_df[(combined_df['correlated_variables'] != '') 
                                       & (combined_df['correlated_variables'].notna())]
            pct_corr = (len(corr_problem) / len(combined_df)) * 100
            
            f.write(f"{len(corr_problem)} / {len(combined_df)} DVs ({pct_corr:.1f}%) have highly correlated posterior draws\n\n")
            
            if len(corr_problem) > 0:
                f.write("Affected DVs:\n")
                for _, row in corr_problem.iterrows():
                    f.write(f"  - {row['dv']}: {row['correlated_variables']}\n")
        else:
            f.write("Column 'correlated_variables' not found in data\n")
        
        f.write("\n")
        
        # Model comparison metrics
        f.write("="*80 + "\n")
        f.write("MODEL COMPARISON METRICS\n")
        f.write("="*80 + "\n\n")
        
        for metric, label in [('waic', 'WAIC'), ('looic', 'LOOIC'), ('kfoldic', 'k-fold IC')]:
            if metric in combined_df.columns:
                valid = combined_df[metric].notna()
                if valid.sum() > 0:
                    f.write(f"{label} (lower is better):\n")
                    f.write(f"  Valid models: {valid.sum()} / {len(combined_df)}\n")
                    f.write(f"  Mean: {combined_df.loc[valid, metric].mean():.2f}\n")
                    f.write(f"  Median: {combined_df.loc[valid, metric].median():.2f}\n")
                    f.write(f"  Range: [{combined_df.loc[valid, metric].min():.2f}, {combined_df.loc[valid, metric].max():.2f}]\n\n")
                else:
                    f.write(f"{label}: No valid calculations\n\n")
            else:
                f.write(f"{label}: Column not found\n\n")
        
        f.write("="*80 + "\n")
        f.write("END OF SUMMARY\n")
        f.write("="*80 + "\n")
    
    print(f"Summary saved to: {summary_path}")
    
    # Print summary to console
    with open(summary_path, 'r') as f:
        print("\n" + f.read())