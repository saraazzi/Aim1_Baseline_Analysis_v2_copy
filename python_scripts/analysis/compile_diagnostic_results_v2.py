"""
Compile diagnostic CSV files and summarize findings.
"""

import pandas as pd
import glob
import os
from pathlib import Path
import sys
import base64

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
        
        # DHARMa Heteroscedasticity summary
        f.write("="*80 + "\n")
        f.write("DHARMa HETEROSCEDASTICITY (p < 0.05 indicates problem)\n")
        f.write("="*80 + "\n")
        
        het_valid = combined_df['dharma_heteroscedasticity_pval'].notna()
        n_valid = het_valid.sum()
        
        if n_valid > 0:
            het_problem = combined_df[het_valid & (combined_df['dharma_heteroscedasticity_pval'] < 0.05)]
            pct_het = (len(het_problem) / n_valid) * 100
            
            f.write(f"{len(het_problem)} / {n_valid} DVs ({pct_het:.1f}%) show heteroscedasticity\n\n")
            
            if len(het_problem) > 0:
                f.write("Affected DVs:\n")
                for _, row in het_problem.iterrows():
                    f.write(f"  - {row['dv']}: p = {row['dharma_heteroscedasticity_pval']:.4f}\n")
        else:
            f.write("No valid DHARMa heteroscedasticity tests\n")
        
        f.write("\n")
        
        # DHARMa Uniformity summary
        f.write("="*80 + "\n")
        f.write("DHARMa UNIFORMITY TEST (p < 0.05 indicates distributional problem)\n")
        f.write("="*80 + "\n")
        
        unif_valid = combined_df['dharma_uniformity_pval'].notna()
        n_valid = unif_valid.sum()
        
        if n_valid > 0:
            unif_problem = combined_df[unif_valid & (combined_df['dharma_uniformity_pval'] < 0.05)]
            pct_unif = (len(unif_problem) / n_valid) * 100
            
            f.write(f"{len(unif_problem)} / {n_valid} DVs ({pct_unif:.1f}%) show non-uniform residuals\n\n")
            
            if len(unif_problem) > 0:
                f.write("Affected DVs:\n")
                for _, row in unif_problem.iterrows():
                    f.write(f"  - {row['dv']}: p = {row['dharma_uniformity_pval']:.4f}\n")
        else:
            f.write("No valid DHARMa uniformity tests\n")
        
        f.write("\n")
        
        # DHARMa Dispersion summary
        f.write("="*80 + "\n")
        f.write("DHARMa DISPERSION TEST (p < 0.05 indicates over/under-dispersion)\n")
        f.write("="*80 + "\n")
        
        disp_valid = combined_df['dharma_dispersion_pval'].notna()
        n_valid = disp_valid.sum()
        
        if n_valid > 0:
            disp_problem = combined_df[disp_valid & (combined_df['dharma_dispersion_pval'] < 0.05)]
            pct_disp = (len(disp_problem) / n_valid) * 100
            
            f.write(f"{len(disp_problem)} / {n_valid} DVs ({pct_disp:.1f}%) show dispersion problems\n\n")
            
            if len(disp_problem) > 0:
                f.write("Affected DVs:\n")
                for _, row in disp_problem.iterrows():
                    f.write(f"  - {row['dv']}: p = {row['dharma_dispersion_pval']:.4f}\n")
        else:
            f.write("No valid DHARMa dispersion tests\n")
        
        f.write("\n")
        
        # DHARMa Outlier summary
        f.write("="*80 + "\n")
        f.write("DHARMa OUTLIER TEST (p < 0.05 indicates outlier problem)\n")
        f.write("="*80 + "\n")
        
        outlier_valid = combined_df['dharma_outlier_pval'].notna()
        n_valid = outlier_valid.sum()
        
        if n_valid > 0:
            outlier_problem = combined_df[outlier_valid & (combined_df['dharma_outlier_pval'] < 0.05)]
            pct_outlier = (len(outlier_problem) / n_valid) * 100
            
            f.write(f"{len(outlier_problem)} / {n_valid} DVs ({pct_outlier:.1f}%) show outlier problems\n\n")
            
            if len(outlier_problem) > 0:
                f.write("Affected DVs:\n")
                for _, row in outlier_problem.iterrows():
                    f.write(f"  - {row['dv']}: p = {row['dharma_outlier_pval']:.4f}\n")
        else:
            f.write("No valid DHARMa outlier tests\n")
        
        f.write("\n")
        
        # Linearity check summary
        f.write("="*80 + "\n")
        f.write("LINEARITY CHECK (correlation < 0.95 indicates potential nonlinearity)\n")
        f.write("="*80 + "\n")
        
        lin_valid = combined_df['linearity_check_cor'].notna()
        n_valid = lin_valid.sum()
        
        if n_valid > 0:
            lin_problem = combined_df[lin_valid & (combined_df['linearity_check_cor'] < 0.95)]
            pct_lin = (len(lin_problem) / n_valid) * 100
            
            f.write(f"{len(lin_problem)} / {n_valid} DVs ({pct_lin:.1f}%) show potential nonlinearity\n\n")
            
            if len(lin_problem) > 0:
                f.write("Affected DVs:\n")
                for _, row in lin_problem.sort_values('linearity_check_cor').iterrows():
                    f.write(f"  - {row['dv']}: r = {row['linearity_check_cor']:.3f}\n")
        else:
            f.write("No valid linearity checks\n")
        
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
                for _, row in errx_problem.sort_values('error_scatter_avg_vs_x_cor', key=abs, ascending=False).iterrows():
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
                for _, row in erry_problem.sort_values('error_scatter_avg_vs_y_cor', key=abs, ascending=False).iterrows():
                    f.write(f"  - {row['dv']}: |r| = {abs(row['error_scatter_avg_vs_y_cor']):.3f}\n")
        else:
            f.write("No valid error scatter vs Y correlations\n")
        
        f.write("\n")
        
        # Posterior correlations summary
        f.write("="*80 + "\n")
        f.write("POSTERIOR CORRELATIONS (|r| > 0.7 with spvar)\n")
        f.write("="*80 + "\n")
        
        corr_problem = combined_df[(combined_df['correlated_variables'] != '') 
                                   & (combined_df['correlated_variables'].notna())]
        pct_corr = (len(corr_problem) / len(combined_df)) * 100
        
        f.write(f"{len(corr_problem)} / {len(combined_df)} DVs ({pct_corr:.1f}%) have highly correlated posterior draws\n\n")
        
        if len(corr_problem) > 0:
            f.write("Affected DVs:\n")
            for _, row in corr_problem.iterrows():
                f.write(f"  - {row['dv']}: {row['correlated_variables']}\n")
        
        f.write("\n")
        
        # Model comparison metrics summary
        f.write("="*80 + "\n")
        f.write("MODEL COMPARISON METRICS\n")
        f.write("="*80 + "\n\n")
        
        # WAIC
        waic_valid = combined_df['waic'].notna()
        if waic_valid.sum() > 0:
            f.write(f"WAIC (lower is better):\n")
            f.write(f"  Valid models: {waic_valid.sum()} / {len(combined_df)}\n")
            f.write(f"  Mean: {combined_df.loc[waic_valid, 'waic'].mean():.2f}\n")
            f.write(f"  Median: {combined_df.loc[waic_valid, 'waic'].median():.2f}\n")
            f.write(f"  Range: [{combined_df.loc[waic_valid, 'waic'].min():.2f}, {combined_df.loc[waic_valid, 'waic'].max():.2f}]\n\n")
        else:
            f.write("WAIC: No valid calculations\n\n")
        
        # LOO
        looic_valid = combined_df['looic'].notna()
        if looic_valid.sum() > 0:
            f.write(f"LOOIC (lower is better):\n")
            f.write(f"  Valid models: {looic_valid.sum()} / {len(combined_df)}\n")
            f.write(f"  Mean: {combined_df.loc[looic_valid, 'looic'].mean():.2f}\n")
            f.write(f"  Median: {combined_df.loc[looic_valid, 'looic'].median():.2f}\n")
            f.write(f"  Range: [{combined_df.loc[looic_valid, 'looic'].min():.2f}, {combined_df.loc[looic_valid, 'looic'].max():.2f}]\n\n")
        else:
            f.write("LOOIC: No valid calculations\n\n")
        
        # k-fold
        kfoldic_valid = combined_df['kfoldic'].notna()
        if kfoldic_valid.sum() > 0:
            f.write(f"k-fold IC (lower is better):\n")
            f.write(f"  Valid models: {kfoldic_valid.sum()} / {len(combined_df)}\n")
            f.write(f"  Mean: {combined_df.loc[kfoldic_valid, 'kfoldic'].mean():.2f}\n")
            f.write(f"  Median: {combined_df.loc[kfoldic_valid, 'kfoldic'].median():.2f}\n")
            f.write(f"  Range: [{combined_df.loc[kfoldic_valid, 'kfoldic'].min():.2f}, {combined_df.loc[kfoldic_valid, 'kfoldic'].max():.2f}]\n\n")
        else:
            f.write("k-fold IC: No valid calculations\n\n")
        
        # Overall summary statistics
        f.write("="*80 + "\n")
        f.write("OVERALL DIAGNOSTIC STATISTICS\n")
        f.write("="*80 + "\n\n")
        
        if het_valid.sum() > 0:
            f.write(f"DHARMa Heteroscedasticity p-value:\n")
            f.write(f"  Mean: {combined_df.loc[het_valid, 'dharma_heteroscedasticity_pval'].mean():.4f}\n")
            f.write(f"  Median: {combined_df.loc[het_valid, 'dharma_heteroscedasticity_pval'].median():.4f}\n")
            f.write(f"  Range: [{combined_df.loc[het_valid, 'dharma_heteroscedasticity_pval'].min():.4f}, {combined_df.loc[het_valid, 'dharma_heteroscedasticity_pval'].max():.4f}]\n\n")
        
        if unif_valid.sum() > 0:
            f.write(f"DHARMa Uniformity p-value:\n")
            f.write(f"  Mean: {combined_df.loc[unif_valid, 'dharma_uniformity_pval'].mean():.4f}\n")
            f.write(f"  Median: {combined_df.loc[unif_valid, 'dharma_uniformity_pval'].median():.4f}\n")
            f.write(f"  Range: [{combined_df.loc[unif_valid, 'dharma_uniformity_pval'].min():.4f}, {combined_df.loc[unif_valid, 'dharma_uniformity_pval'].max():.4f}]\n\n")
        
        if lin_valid.sum() > 0:
            f.write(f"Linearity check correlation:\n")
            f.write(f"  Mean: {combined_df.loc[lin_valid, 'linearity_check_cor'].mean():.3f}\n")
            f.write(f"  Median: {combined_df.loc[lin_valid, 'linearity_check_cor'].median():.3f}\n")
            f.write(f"  Range: [{combined_df.loc[lin_valid, 'linearity_check_cor'].min():.3f}, {combined_df.loc[lin_valid, 'linearity_check_cor'].max():.3f}]\n\n")
        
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


####################################################################################
### Create .html photo galleries of diagnostic plots
####################################################################################

### Function that creates 3 columns from all pngs (if startswith specified, only selects files that start w certain string)
def create_html_with_images_consolidated_embedding(image_path_list, output_html_path, suffix_to_remove="_plot.png"):
    html_content = ["""<html><head><title>Diagnostic Image Gallery</title>
                    <style>
                    .gallery {
                        column-count: 3;
                        column-gap: 24px;
                    }
                    .image-block {
                        break-inside: avoid;
                        margin-bottom: 32px;
                        display: block;
                    }
                    .image-block h2 {
                        font-size: 1em;
                        margin: 0 0 0.3em 0;
                        text-align: center;
                    }
                    .image-block img {
                        width: 100%;
                        height: auto;
                        display: block;
                    }
                    @media (max-width: 900px) {
                        .gallery { column-count: 2; }
                    }
                    @media (max-width: 600px) {
                        .gallery { column-count: 1; }
                    }
                    </style>
                    </head><body>
                    <div class="gallery">"""]

    for img_path in image_path_list:
        img_file = os.path.basename(img_path)
        varname = img_file[:-(len(suffix_to_remove))] # remove suffix.png
        html_content.append('<div class="image-block">')
        html_content.append(f'<h2>{varname}</h2>')
        # Read and encode the image
        with open(img_path, "rb") as image_file:
            encoded_string = base64.b64encode(image_file.read()).decode("utf-8")
        # Guess the image type (assumes png, adjust if needed)
        ext = os.path.splitext(img_file)[1].lower().replace('.', '')
        mime = f"image/{'jpeg' if ext in ['jpg', 'jpeg'] else ext}"
        html_content.append(
            f'<img src="data:{mime};base64,{encoded_string}" alt="{img_file}" style="max-width:800px; display:block; margin-bottom:40px;" />'
        )
        html_content.append('</div>')

    html_content.append("</div></body></html>")

    print(f"Writing HTML gallery to {output_html_path}")
    with open(output_html_path, "w") as f:
        f.write("\n".join(html_content))   


############################################################################################################
#### Function that consolidates all .pngs w/ a specific suffix for a specific model    
############################################################################################################
def consolidate_one_suffix(model,
                           family,
                           basepath,
                           suffix_to_remove="_plot.png",
                           output_suffix="result_plot"):
    
    diagnostics_dir = os.path.join(basepath, model, "results", "diagnostics")
    
    if not os.path.isdir(diagnostics_dir):
        print(f"Diagnostics directory does not exist: {diagnostics_dir}")
        return
    
    # Find all PNG files with the specified suffix
    files_we_want = [os.path.join(diagnostics_dir, file) 
                     for file in os.listdir(diagnostics_dir) 
                     if file.endswith(suffix_to_remove)]
    
    if len(files_we_want) > 0:
        print(f"Creating HTML for {model} with {len(files_we_want)} images (suffix: {suffix_to_remove})")
        
        # Create job_summaries directory if it doesn't exist
        job_summaries_dir = os.path.join(basepath, model, "results", "job_summaries")
        os.makedirs(job_summaries_dir, exist_ok=True)
        
        output_html_path = os.path.join(job_summaries_dir, f'{model}_{output_suffix}.html')
        
        create_html_with_images_consolidated_embedding(
            image_path_list=files_we_want,
            output_html_path=output_html_path,
            suffix_to_remove=suffix_to_remove
        )
    else:
        print(f"No images found for {model} with suffix {suffix_to_remove}.")


if __name__ == "__main__":
    # Get command line arguments
    family = sys.argv[1]
    model_name = sys.argv[2]

    basepath = f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/{family}"

    # Compile diagnostics CSV and summary
    compile_diagnostics(basepath, model_name)

    print(f"\nfamily is {family}")
    print(f"model_name is {model_name}")
    
    ####################################
    #### Create HTML galleries for diagnostic plots
    ####################################
    diagnostic_plot_suffixes = [
        "_error_scatter_vs_x.png",
        "_error_scatter_vs_y.png",
        "_linearity_check.png",
        "_dharma_diagnostics.png",
        "_heteroscedasticity_check.png"
    ]
    
    for suffix in diagnostic_plot_suffixes:
        consolidate_one_suffix(
            model=model_name,
            family=family,
            basepath=basepath,
            suffix_to_remove=suffix,
            output_suffix=f"{family}_{suffix[:-4]}"
        )
    
    print("\n" + "="*80)
    print("COMPILATION COMPLETE!")
    print("="*80)