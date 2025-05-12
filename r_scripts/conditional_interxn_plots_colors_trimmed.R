library(jtools)
library(ggplot2)
library(brms)
library(interactions)
library(scales)  # For alpha() function

# Define variables
dvs <- c('pdi_conviction', 'absorption_tot_bl', 'lshs_total', 'phq9_tot', 'perseverative_errors', 
         'total_vch_trials', 'total_ch_trials', 'ach_task_short_baseline_nu', 'vch_short_psychedelic_bl_nu', 
         'ffmq_total_bl', 'asi_tot', 'regressive_errors', 'x3_median_ach', 'x3_median_vch', 
         'ach_task_short_baseline_x2_change', 'vch_short_psychedelic_bl_x2_change', 
         'ach_task_short_baseline_x3_change', 'vch_short_psychedelic_bl_x3_change')

modeltypes <- c("gaussian_norm", "binomial_hierarchial")
times <- c('life', 'month')
modvars <- c("chat_ah_tot")#, "chat_vh_tot")

# Function to safely create an interaction plot with custom colors
auto_interact_plot <- function(model, pred, modx, data, dv_name, colors = NULL) {
  # Base arguments for interact_plot (pred and modx as strings)
  args <- list(
    model = model,
    pred = pred,
    modx = modx,
    partial.residuals = TRUE,
    plot.points = TRUE,
    jitter = 0.1,
    point.shape = TRUE,
    modx.values = "terciles",
    modx.labels = c("Low", "Medium", "High")
  )
  if (!is.null(colors)) args$colors <- colors
  
  tryCatch({
    do.call(interact_plot, args)
  }, error = function(e) {
    if (grepl("'names' attribute \\[3\\] must be the same length as the vector \\[2\\]", e$message)) {
      message("Falling back to median-based for ", modx, " in ", dv_name)
      vals <- data[[modx]]
      q1 <- quantile(vals, 0.25, na.rm = TRUE)
      q3 <- quantile(vals, 0.75, na.rm = TRUE)
      args$modx.values <- c(q1, q3)
      args$modx.labels <- c("Low", "High")
      if (!is.null(colors)) args$colors <- colors[c(1,3)]
      tryCatch({
        do.call(interact_plot, args)
      }, error = function(e) {
        message("Median fallback failed, using mean±sd for ", modx)
        args$modx.values <- "mean-sd"
        args$modx.labels <- c("Mean - 1 SD", "Mean + 1 SD")
        if (!is.null(colors)) args$colors <- colors[c(1,3)]
        do.call(interact_plot, args)
      })
    } else {
      message("Plot error for ", dv_name, " & moderator ", modx, ": ", e$message)
      return(NULL)
    }
  })
}

# Main plotting and saving loop
# Adds a zoomed x-axis cutoff at 2 while preserving all points and slopes
define_and_save_plots <- function() {
  for (modeltype in modeltypes) {
    for (time in times) {
      for (dv in dvs) {
        # Construct path and load model
        fit_path <- sprintf(
          "/Users/msg74/Desktop/powers_lab/Analysis/Aim1_Baseline/results/sobp_postlim/%s/covariates%s_psychosisinterxn/results/fits/%s_fit.RData",
          modeltype, time, dv
        )
        if (!file.exists(fit_path)) next
        load(fit_path)  # creates fit1
        if (!exists("fit1")) next
        data <- fit1$data
        if (is.null(data)) data <- model.frame(fit1)
        
        # Define color ramps
        blue <- c(alpha("#3574D2", 0.3), alpha("#3574D2", 0.6), alpha("#3574D2", 0.9))
        red  <- c(alpha("#D33F49", 0.3), alpha("#D33F49", 0.6), alpha("#D33F49", 0.9))
        
        for (mod in modvars) {
          if (!mod %in% names(data)) next
          pred_var <- paste0("psycheduse_", time, "_nomic")
          
          # Calculate x-axis lower bound (data min)
          x_min <- min(data[[pred_var]], na.rm = TRUE)
          x_cutoff <- 1
          
          # Blue version with zoomed x-axis
          p_blue <- auto_interact_plot(fit1, pred_var, mod, data, dv, colors = blue)
          if (!is.null(p_blue)) {
            p_blue <- p_blue + coord_cartesian(xlim = c(x_min, x_cutoff))
            out_dir <- file.path(dirname(fit_path), "../visualizations")
            dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
            ggsave(
              file.path(out_dir, sprintf("interxn_%s_%s_blue_trimmed.svg", mod, dv)),
              p_blue, width = 8, height = 6, device = "svg"
            )
          }
          
          # Red version with zoomed x-axis
          p_red <- auto_interact_plot(fit1, pred_var, mod, data, dv, colors = red)
          if (!is.null(p_red)) {
            p_red <- p_red + coord_cartesian(xlim = c(x_min, x_cutoff))
            ggsave(
              file.path(out_dir, sprintf("interxn_%s_%s_red_trimmed.svg", mod, dv)),
              p_red, width = 8, height = 6, device = "svg"
            )
          }
        }
        rm(fit1)
      }
    }
  }
}

# Execute
define_and_save_plots()
