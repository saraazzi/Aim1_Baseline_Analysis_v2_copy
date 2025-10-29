"""
Compile diagnostic CSV files and summarize findings.
"""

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


# if __name__ == "__main__":
#     import sys
    
#     if len(sys.argv) != 3:
#         print("Usage: python compile_diagnostics.py <model_type> <model_name>")
#         print("Example: python compile_diagnostics.py gaussian_norm life_stripped")
#         sys.exit(1)
    
#     model_type = sys.argv[1]
#     model_name = sys.argv[2]
    
#     basepath = f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/{model_type}"
    
#     compile_diagnostics(basepath, model_name)

### Actually run based on trailing arguments
import sys

family = sys.argv[1]
model_name = sys.argv[2]

basepath = f"/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/{family}"

compile_diagnostics(basepath, model_name)

####################################################################################
### Create .html photo galleries of diagnostic plots
####################################################################################
import os
import base64

### Function that creates 3 columns from all posterior_predictive checks (if startswith specified, only selects files that start w certain string)
def create_html_with_images_consolidated_embedding(image_path_list, output_html_path,suffix_to_remove="_posterior_check_plot.png"):
    html_content = ["""<html><head><title>Image Gallery</title>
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
                           settings = ['binomial_hierarchial','gaussian_hierarchial','lognormal_hierarchial','gaussian_norm','ordinal'],
                           downstream_path="results/visualizations",
                           suffix_to_remove="_plot.png",
                           output_suffix="result_plot"):
  paths_to_consolidate = []
  for setting in settings:
    print(f"Checking setting: {setting}")
    if os.path.isdir(f'./{setting}/{model}'):
        model_dirs = (f'./{setting}/{model}')

        target_dir = f"{model_dirs}/{downstream_path}"

        if os.path.isdir(target_dir):
            
            files_we_want = ([f"{model_dirs}/{downstream_path}/{file}" for file in os.listdir(f"{model_dirs}/{downstream_path}") if suffix_to_remove in file])
    
            if len(files_we_want)>0:
                paths_to_consolidate += files_we_want
            else:
                print(f"No files found in {target_dir} with suffix {suffix_to_remove}.")
        else:
            print(f"Directory {target_dir} does not exist.")
    else:
        print(f"Model directory ./{setting}/{model} does not exist.")
    
    if len(paths_to_consolidate)>0:
        print(f"Creating HTML for {model} with {len(paths_to_consolidate)} images.")
        for img_path in paths_to_consolidate:
            create_html_with_images_consolidated_embedding(image_path_list=paths_to_consolidate,
                                                        output_html_path=f'job_summaries/{model}_{output_suffix}.html',
                                                        suffix_to_remove=suffix_to_remove)
    else:
        print(f"No images found for {model} with suffix {suffix_to_remove}.")

print(f"family is {family}")
print(f"model_name is {model_name}")
####################################
#### Run for all models and suffixes!
####################################
diagnostic_plot_suffixes = ["_error_scatter_vs_x.png","_error_scatter_vs_y.png","_check_model.png"]
for suffix in diagnostic_plot_suffixes:
    consolidate_one_suffix(model=model_name,
                            settings=[f"{family}"],
                            downstream_path ="results/diagnostics",
                            suffix_to_remove=suffix,
                            output_suffix=f"{family}_{suffix[:-4]}")
        

