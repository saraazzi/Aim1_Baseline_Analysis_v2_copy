library(brms)
library(posterior)
library(tidyverse)

# Initialize an empty list to store all results
all_results <- list()

# Loop through the two base paths
for (base_path in c(
  "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/gaussian_norm_hpc",
  "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/binomial_hierarchial_hpc"
)) {
  # Get list of all directories in base path
  dirs <- list.dirs(base_path, full.names = TRUE, recursive = FALSE)
  
  for (dir in dirs) {
    fits_path <- file.path(dir, "results/fits")
    output_base <- file.path(dir, "results/summary_dfs")
    
    # Skip directories without fits folder
    if (!dir.exists(fits_path)) next
    
    # Create summary directory if it doesn't exist
    if (!dir.exists(output_base)) {
      dir.create(output_base, recursive = TRUE)
    }
    
    # Get list of RData files
    rdata_files <- list.files(fits_path, pattern = "\\.RData$", full.names = TRUE)
    
    for (rdata_file in rdata_files) {
      # Check if output file already exists
      base_name <- tools::file_path_sans_ext(basename(rdata_file))
      output_file <- file.path(output_base, paste0(base_name, "_probabilities.csv"))
      
      if (file.exists(output_file)) {
        message(paste("Skipping", rdata_file, "- output already exists"))
        next
      }
      
      # Load and process only if output doesn't exist
      env <- new.env()
      load(rdata_file, envir = env)
      
      # Get the fit object (assuming it's called fit1)
      fit <- env$fit1
      if (is.null(fit)) next  # Skip if no fit1 found
      
      # Extract fixed effects names (remove 'b_' prefix)
      fixed_effects <- grep("^b_", variables(fit), value = TRUE) %>% 
        str_remove("^b_")
      
      # Extract posterior draws
      draws <- as_draws_df(fit)
      
      # Calculate probabilities for each fixed effect
      results <- map_df(fixed_effects, ~ {
        coef_name <- paste0("b_", .x)
        samples <- draws[[coef_name]]
        data.frame(
          variable = .x,
          prob_below_0 = mean(samples < 0),
          prob_above_0 = mean(samples > 0)
        )
      })
      
      # Add covariates and dv columns
      covariates <- basename(dir)  # Small directory name
      dv <- base_name  # RData filename without extension
      results <- results %>%
        mutate(covariates = covariates, dv = dv)
      
      # Append results to the list
      all_results <- append(all_results, list(results))
      
      # Save individual results
      write_csv(results, output_file)
      print(paste0("Saved to ", output_file))
      
      # Clean up
      rm(env, fit)
      gc()
    }
  }
}

# Combine all results into one dataframe
full_results <- bind_rows(all_results)

# Save the full results to a single CSV file
full_results_path <- "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/full_results_posteriors.csv"
write_csv(full_results, full_results_path)

print(paste0("Full results saved to ", full_results_path))

# library(brms)
# library(posterior)
# library(tidyverse)
# 
# # Initialize an empty list to store all results
# all_results <- list()
# 
# # Loop through the two base paths
# for (base_path in c(
#   "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/gaussian_norm_hpc",
#   "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/binomial_hierarchial_hpc"
# )) {
#   # Get list of all directories in base path
#   dirs <- list.dirs(base_path, full.names = TRUE, recursive = FALSE)
#   
#   for (dir in dirs) {
#     fits_path <- file.path(dir, "results/fits")
#     output_base <- file.path(dir, "results/summary_dfs")
#     
#     # Skip directories without fits folder
#     if (!dir.exists(fits_path)) next
#     
#     # Create summary directory if it doesn't exist
#     if (!dir.exists(output_base)) {
#       dir.create(output_base, recursive = TRUE)
#     }
#     
#     # Get list of RData files
#     rdata_files <- list.files(fits_path, pattern = "\\.RData$", full.names = TRUE)
#     
#     if file.exists((file.path(output_base, paste0(base_name, "_probabilities.csv")))) {
#       next
#     }
#     else {
#     for (rdata_file in rdata_files) {
#       # Load environment from RData file
#       env <- new.env()
#       load(rdata_file, envir = env)
#       
#       # Get the fit object (assuming it's called fit1)
#       fit <- env$fit1
#       if (is.null(fit)) next  # Skip if no fit1 found
#       
#       # Extract fixed effects names (remove 'b_' prefix)
#       fixed_effects <- grep("^b_", variables(fit), value = TRUE) %>% 
#         str_remove("^b_")
#       
#       # Extract posterior draws
#       draws <- as_draws_df(fit)
#       
#       # Calculate probabilities for each fixed effect
#       results <- map_df(fixed_effects, ~ {
#         coef_name <- paste0("b_", .x)
#         samples <- draws[[coef_name]]
#         data.frame(
#           variable = .x,
#           prob_below_0 = mean(samples < 0),
#           prob_above_0 = mean(samples > 0)
#         )
#       })
#       
#       # Add covariates and dv columns
#       covariates <- basename(dir)  # Small directory name (not full path)
#       dv <- tools::file_path_sans_ext(basename(rdata_file))  # RData filename (not full path)
#       results <- results %>%
#         mutate(covariates = covariates, dv = dv)
#       
#       # Append results to the list
#       all_results <- append(all_results, list(results))
#       
#       # Create filename for individual CSV
#       base_name <- tools::file_path_sans_ext(basename(rdata_file))
#       output_file <- file.path(output_base, paste0(base_name, "_probabilities.csv"))
#       
#       # Save individual results
#       write_csv(results, output_file)
#       
#       print(paste0("Saved to ", output_file))
#       
#       # Clean up
#       rm(env, fit)
#       gc()
#     }
#   }
# }
# 
# # Combine all results into one dataframe
# full_results <- bind_rows(all_results)
# 
# # Save the full results to a single CSV file
# full_results_path <- "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/full_results_posteriors.csv"
# write_csv(full_results, full_results_path)
# 
# print(paste0("Full results saved to ", full_results_path))
# 
# }

























# library(brms)
# library(posterior)
# library(tidyverse)
# 
# ### Loop through one model type, looking at all covariates and all dvs, and calculate the posterior probabilities of all variables. 
# 
# for (base_path in c("/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/gaussian_norm_hpc","/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/binomial_hierarchial_hpc")){
# 
# 
# # Get list of all directories in base path
# dirs <- list.dirs(base_path, full.names = TRUE, recursive = FALSE)
# 
# for (dir in dirs) {
#   fits_path <- file.path(dir, "results/fits")
#   output_base <- file.path(dir, "results/summary_dfs")
#   
#   # Skip directories without fits folder
#   if (!dir.exists(fits_path)) next
#   
#   # Create summary directory if it doesn't exist
#   if (!dir.exists(output_base)) {
#     dir.create(output_base, recursive = TRUE)
#   }
#   
#   # Get list of RData files
#   rdata_files <- list.files(fits_path, pattern = "\\.RData$", full.names = TRUE)
#   
#   for (rdata_file in rdata_files) {
#     # Load environment from RData file
#     env <- new.env()
#     load(rdata_file, envir = env)
#     
#     # Get the fit object (assuming it's called fit1)
#     fit <- env$fit1
#     if (is.null(fit)) next  # Skip if no fit1 found
#     
#     # Extract fixed effects names (remove 'b_' prefix)
#     fixed_effects <- grep("^b_", variables(fit), value = TRUE) %>% 
#       str_remove("^b_")
#     
#     # Extract posterior draws
#     draws <- as_draws_df(fit)
#     
#     # Calculate probabilities for each fixed effect
#     results <- map_df(fixed_effects, ~ {
#       coef_name <- paste0("b_", .x)
#       samples <- draws[[coef_name]]
#       data.frame(
#         variable = .x,
#         prob_below_0 = mean(samples < 0),
#         prob_above_0 = mean(samples > 0)
#       )
#     })
#     
#     # Create filename
#     base_name <- tools::file_path_sans_ext(basename(rdata_file))
#     output_file <- file.path(output_base, paste0(base_name, "_probabilities.csv"))
#     
#     # Save results
#     write_csv(results, output_file)
#     
#     print(paste0("Saved to ",output_file))
#     
#     # Clean up
#     rm(env, fit)
#     gc()
#   }
# }
#   
# }