

#Compile diagnostic CSV files and summarize findings.


import pandas as pd
import glob
import os
from pathlib import Path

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
    
    # Generate summary
    summary_path = os.path.join(diagnostics_dir, "diagnostics_summary.txt")
    
    with open(summary_path, 'w') as f:
        f.write("="*80 + "\n")
        f.write(f"MODEL DIAGNOSTICS SUMMARY: {model}\n")
        f.write("="*80 + "\n\n")
        
        f.write(f"Total DVs processed: {len(combined_df)}\n\n")
        
        # Heteroscedasticity summary
        f.write("="*80 + "\n")
        f.write("HETEROSCEDASTICITY (p < 0.05 indicates problem)\n")
        f.write("="*80 + "\n")
        
        het_valid = combined_df['heteroscedasticity_pval'].notna()
        n_valid = het_valid.sum()
        
        if n_valid > 0:
            het_problem = combined_df[het_valid & (combined_df['heteroscedasticity_pval'] < 0.05)]
            pct_het = (len(het_problem) / n_valid) * 100
            
            f.write(f"{len(het_problem)} / {n_valid} DVs ({pct_het:.1f}%) show heteroscedasticity\n\n")
            
            if len(het_problem) > 0:
                f.write("Affected DVs:\n")
                for _, row in het_problem.iterrows():
                    f.write(f"  - {row['dv']}: p = {row['heteroscedasticity_pval']:.4f}\n")
        else:
            f.write("No valid heteroscedasticity tests\n")
        
        f.write("\n")
        
        # Error scatter vs X summary
        f.write("="*80 + "\n")
        f.write("ERROR SCATTER VS X (|r| > 0.3 indicates potential issue)\n")
        f.write("="*80 + "\n")
        
        errx_valid = combined_df['error_scatter_avg_vs_x_cor'].notna()
        n_valid = errx_valid.sum()
        
        if n_valid > 0:
            errx_problem = combined_df[errx_valid & (combined_df['error_scatter_avg_vs_x_cor'].abs() > 0.3)]
            pct_errx = (len(errx_problem) / n_valid) * 100
            
            f.write(f"{len(errx_problem)} / {n_valid} DVs ({pct_errx:.1f}%) show strong residual-predictor correlation\n\n")
            
            if len(errx_problem) > 0:
                f.write("Affected DVs:\n")
                for _, row in errx_problem.sorted_values('error_scatter_avg_vs_x_cor', ascending=False).iterrows():
                    f.write(f"  - {row['dv']}: |r| = {abs(row['error_scatter_avg_vs_x_cor']):.3f}\n")
        else:
            f.write("No valid error scatter vs X correlations\n")
        
        f.write("\n")
        
        # Error scatter vs Y summary
        f.write("="*80 + "\n")
        f.write("ERROR SCATTER VS Y (|r| > 0.3 indicates systematic bias)\n")
        f.write("="*80 + "\n")
        
        erry_valid = combined_df['error_scatter_avg_vs_y_cor'].notna()
        n_valid = erry_valid.sum()
        
        if n_valid > 0:
            erry_problem = combined_df[erry_valid & (combined_df['error_scatter_avg_vs_y_cor'].abs() > 0.3)]
            pct_erry = (len(erry_problem) / n_valid) * 100
            
            f.write(f"{len(erry_problem)} / {n_valid} DVs ({pct_erry:.1f}%) show systematic prediction bias\n\n")
            
            if len(erry_problem) > 0:
                f.write("Affected DVs:\n")
                for _, row in erry_problem.sort_values('error_scatter_avg_vs_y_cor', ascending=False).iterrows():
                    f.write(f"  - {row['dv']}: |r| = {abs(row['error_scatter_avg_vs_y_cor']):.3f}\n")
        else:
            f.write("No valid error scatter vs Y correlations\n")
        
        f.write("\n")
        
        # Posterior correlations summary
        f.write("="*80 + "\n")
        f.write("POSTERIOR CORRELATIONS (|r| > 0.7)\n")
        f.write("="*80 + "\n")
        
        corr_problem = combined_df[(combined_df['correlated_variables'] != '') 
        & (combined_df['correlated_variables'].notna()) 
        & (combined_df['correlated_variables'] != "Intercept")]
        pct_corr = (len(corr_problem) / len(combined_df)) * 100
        
        f.write(f"{len(corr_problem)} / {len(combined_df)} DVs ({pct_corr:.1f}%) have highly correlated posterior draws\n\n")
        
        if len(corr_problem) > 0:
            f.write("Affected DVs:\n")
            for _, row in corr_problem.iterrows():
                f.write(f"  - {row['dv']}: {row['correlated_variables']}\n")
        
        f.write("\n")
        
        # Overall summary statistics
        f.write("="*80 + "\n")
        f.write("OVERALL STATISTICS\n")
        f.write("="*80 + "\n\n")
        
        if het_valid.sum() > 0:
            f.write(f"Heteroscedasticity p-value:\n")
            f.write(f"  Mean: {combined_df.loc[het_valid, 'heteroscedasticity_pval'].mean():.4f}\n")
            f.write(f"  Median: {combined_df.loc[het_valid, 'heteroscedasticity_pval'].median():.4f}\n")
            f.write(f"  Min: {combined_df.loc[het_valid, 'heteroscedasticity_pval'].min():.4f}\n")
            f.write(f"  Max: {combined_df.loc[het_valid, 'heteroscedasticity_pval'].max():.4f}\n\n")
        
        if errx_valid.sum() > 0:
            f.write(f"Error scatter vs X |correlation|:\n")
            f.write(f"  Mean: {combined_df.loc[errx_valid, 'error_scatter_avg_vs_x_cor'].abs().mean():.3f}\n")
            f.write(f"  Median: {combined_df.loc[errx_valid, 'error_scatter_avg_vs_x_cor'].abs().median():.3f}\n")
            f.write(f"  Max: {combined_df.loc[errx_valid, 'error_scatter_avg_vs_x_cor'].abs().max():.3f}\n\n")
        
        if erry_valid.sum() > 0:
            f.write(f"Error scatter vs Y |correlation|:\n")
            f.write(f"  Mean: {combined_df.loc[erry_valid, 'error_scatter_avg_vs_y_cor'].abs().mean():.3f}\n")
            f.write(f"  Median: {combined_df.loc[erry_valid, 'error_scatter_avg_vs_y_cor'].abs().median():.3f}\n")
            f.write(f"  Max: {combined_df.loc[erry_valid, 'error_scatter_avg_vs_y_cor'].abs().max():.3f}\n\n")
        
        f.write("="*80 + "\n")
        f.write("END OF SUMMARY\n")
        f.write("="*80 + "\n")
    
    print(f"Summary saved to: {summary_path}")
    
    # Print summary to console as well
    with open(summary_path, 'r') as f:
        print("\n" + f.read())


if __name__ == "__main__":
    import sys
    
    if len(sys.argv) != 3:
        print("Usage: python compile_diagnostics.py <model_type> <model_name>")
        print("Example: python compile_diagnostics.py gaussian_norm life_stripped")
        sys.exit(1)
    
    model_type = sys.argv[1]
    model_name = sys.argv[2]
    
    basepath = f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/{model_type}"
    
    compile_diagnostics(basepath, model_name)

    
# model_type = "gaussian_norm"
# model_name = "life_stripped"

# basepath = f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/{model_type}"

# compile_diagnostics(basepath, model_name)