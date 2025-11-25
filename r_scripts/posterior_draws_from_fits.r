library(brms)

# Define mediators and models
mediators <- c("vch_nu_normalized","vch_threshold")
models_to_check <- c("life_stripped",  "pc1_stripped","psychedelic_age_stripped","lastdose_stripped")

# Loop through mediators and models
for (mediator in mediators) {
  for (model in models_to_check) {
    
    # Skip if model contains 'year' or 'dose'
    if (grepl("year", model) || grepl("dose", model)) {
      next
    }
    
    # Define directory path
    dir_path <- file.path("/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/mediation_analyses",
                          mediator, model, "results", "fits")
    
    # Check if directory exists
    if (!dir.exists(dir_path)) {
      message(sprintf("Directory does not exist: %s", dir_path))
      next
    }
    
    # Get all .Rdata files
    files <- list.files(dir_path, pattern = "\\.Rdata$", full.names = FALSE)
    
    if (length(files) == 0) {
      message(sprintf("No .Rdata files found in: %s", dir_path))
      next
    }
    
    # Loop through each .Rdata file
    for (file in files) {
      
      # Extract DV name (remove .Rdata extension)
      dv <- sub("\\.Rdata$", "", file)
      
      # Full path to the .Rdata file
      rdata_path <- file.path(dir_path, file)
      
      # Define output path for posterior draws
      output_dir <- file.path("/vast/palmer/scratch/al_powers/msg74/aim1_baseline_final/mediation_analyses",
                              mediator, model, "results", "summary_dfs")
      output_path <- file.path(output_dir, paste0(dv, "_posterior_draws.csv"))
      
      # Check if output already exists (optional - skip if you want to overwrite)
      if (file.exists(output_path)) {
        message(sprintf("Posterior draws already exist for %s/%s/%s - skipping", mediator, model, dv))
        next
      }
      
      # Try to load and process the fit
      tryCatch({
        
        # Load the .Rdata file (should contain 'fit1')
        load(rdata_path)
        
        # Check if fit1 exists
        if (!exists("fit1")) {
          message(sprintf("fit1 not found in %s", rdata_path))
          next
        }
        
        # Extract posterior draws
        posterior_draws <- as_draws_df(fit1)
        
        # Ensure output directory exists
        dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
        
        # Save to CSV
        write.csv(posterior_draws, file = output_path, row.names = FALSE)
        
        message(sprintf("✓ Saved posterior draws for %s/%s/%s", mediator, model, dv))
        
        # Clean up to avoid memory issues
        rm(fit1, posterior_draws)
        gc()
        
      }, error = function(e) {
        message(sprintf("✗ Error processing %s/%s/%s: %s", mediator, model, dv, e$message))
      })
    }
  }
}

message("Finished processing all mediation analyses!")