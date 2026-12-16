library(rwwawcs)      
setwd("/Karachi-METs-attribution/")  #Set the Path here

# ------------------------------- settings ------------------------------------
if (!exists("REGIONS")) REGIONS <- "KARACHI"
if (!exists("VARS"))    VARS    <- "Over_65_Years_Indoor_min"

infile_dir <- "outputs/attribution/tables/combined_emission/"
outfile_dir <- "outputs/attribution/tables/synthesis/"

norm_key <- function(x) gsub("[^A-Za-z0-9]", "", x)

OBS_PREFIX <- c(PR = "PRe-",        abs = "dI-abs-")
MOD_PREFIX <- c(PR = "attr_PRe.",   abs = "attr_dI.abs.")

# Pull est/lower/upper for ONE emitter & metric -> data.frame(est, lower, upper)
# with datasets/models as row names, i.e. exactly what synthesis() expects.
get3 <- function(df, prefix, emitter_string) {
  cols <- paste0(prefix, emitter_string, c("_est", "_lower", "_upper"))
  miss <- setdiff(cols, colnames(df))
  if (length(miss) > 0) stop("Missing column(s): ", paste(miss, collapse = ", "))
  out <- df[, cols, drop = FALSE]
  colnames(out) <- c("est", "lower", "upper")
  out
}

# Return NULL-safe extraction of one row from synthesis()$df
grab <- function(res_df, grp) {
  r <- res_df[res_df$group == grp, ]
  if (nrow(r) != 1) stop("Expected exactly one '", grp, "' row, found ", nrow(r))
  r
}

# ------------------------------- main loop -----------------------------------
for (VAR in VARS) {
  
  cat("\n====================\nProcessing:", VAR, "\n====================\n")
  
  for (region in REGIONS) {
    
    cat("\n--- Region:", region, "---\n")
    
    synthesis_results <- data.frame()
    
    tryCatch({
      
      obs_file <- file.path(infile_dir, paste0("combined_obs_",    region, "_", VAR, "_bootstrapped_results_countries.csv"))
      mod_file <- file.path(infile_dir, paste0("combined_models_", region, "_", VAR, "_bootstrapped_results_countries.csv"))
    
      obs_res   <- read.csv(obs_file, row.names = 1, check.names = FALSE)
      model_res <- read.csv(mod_file, row.names = 1, check.names = FALSE)
      if ("X" %in% colnames(model_res)) model_res$X <- NULL   # formula label column
      
      cat("Observational datasets:", paste(rownames(obs_res),   collapse = ", "), "\n")
      cat("Climate models        :", paste(rownames(model_res), collapse = ", "), "\n")
      
      # ---- discover emitters from the column names ----
      obs_emitters <- sub("^PRe-(.*)_est$", "\\1",
                          grep("^PRe-.*_est$", colnames(obs_res), value = TRUE))
      mod_emitters <- sub("^attr_PRe\\.(.*)_est$", "\\1",
                          grep("^attr_PRe\\..*_est$", colnames(model_res), value = TRUE))
      
      if (anyDuplicated(norm_key(mod_emitters)))
        warning("Two emitter names collapse to the same key in the models file - check matching.")
      
      emitters <- if (is.null(CF_COUNTRIES)) obs_emitters else intersect(CF_COUNTRIES, obs_emitters)
      cat(length(emitters), "emitters to synthesise\n")
      
      for (CF in emitters) {
        
        tryCatch({
          
          # emitter string as it appears in the models file
          mod_idx <- match(norm_key(CF), norm_key(mod_emitters))
          if (is.na(mod_idx)) stop("Emitter not found in models file")
          CF_mod <- mod_emitters[mod_idx]
          
          # ===================================================================
          # PR SYNTHESIS  (PRe; log scale handled inside synthesis())
          # ===================================================================
          obs_pr <- get3(obs_res,   OBS_PREFIX["PR"], CF)
          mod_pr <- get3(model_res, MOD_PREFIX["PR"], CF_mod)
          
          
          synth_pr_attr <- synthesis(
            infer_infinite(obs_pr),
            infer_infinite(mod_pr),
            synth_type = "PR"
          )
          
          # ===================================================================
          # ABSOLUTE INTENSITY SYNTHESIS  (dI_abs_e)
          # ===================================================================
          obs_abs <- get3(obs_res,   OBS_PREFIX["abs"], CF)
          mod_abs <- get3(model_res, MOD_PREFIX["abs"], CF_mod)
          
          synth_abs_attr <- synthesis(obs_abs, mod_abs, synth_type = "abs")
          
          # ===================================================================
          # EXTRACT RESULTS
          # ===================================================================
          pr_results  <- synth_pr_attr$df
          abs_results <- synth_abs_attr$df
          
          obs_synth_pr   <- grab(pr_results,  "obs_synth")
          model_synth_pr <- grab(pr_results,  "model_synth")
          synthesis_pr   <- grab(pr_results,  "synth")
          
          obs_synth_abs   <- grab(abs_results, "obs_synth")
          model_synth_abs <- grab(abs_results, "model_synth")
          synthesis_abs   <- grab(abs_results, "synth")
          
          # ===================================================================
          # ONE ROW PER EMITTER
          # ===================================================================
          one_row <- data.frame(
            country = CF,
            
            # ---------- PR ----------
            PR_obs_synth_est   = obs_synth_pr$est,
            PR_obs_synth_lower = obs_synth_pr$lower,
            PR_obs_synth_upper = obs_synth_pr$upper,
            
            PR_model_synth_est   = model_synth_pr$est,
            PR_model_synth_lower = model_synth_pr$lower,
            PR_model_synth_upper = model_synth_pr$upper,
            
            PR_synthesis_est   = synthesis_pr$est,
            PR_synthesis_lower = synthesis_pr$lower,
            PR_synthesis_upper = synthesis_pr$upper,
            PR_synthesis_l_wb  = synthesis_pr$l_wb,
            PR_synthesis_u_wb  = synthesis_pr$u_wb,
            
            PR_sig_obs     = synth_pr_attr$sig_obs,
            PR_sig_mod     = synth_pr_attr$sig_mod,
            PR_chi2_dof    = synth_pr_attr[["chi2/dof"]],
            
            # ---------- ABSOLUTE INTENSITY ----------
            abs_obs_synth_est   = obs_synth_abs$est,
            abs_obs_synth_lower = obs_synth_abs$lower,
            abs_obs_synth_upper = obs_synth_abs$upper,
            
            abs_model_synth_est   = model_synth_abs$est,
            abs_model_synth_lower = model_synth_abs$lower,
            abs_model_synth_upper = model_synth_abs$upper,
            
            abs_synthesis_est   = synthesis_abs$est,
            abs_synthesis_lower = synthesis_abs$lower,
            abs_synthesis_upper = synthesis_abs$upper,
            abs_synthesis_l_wb  = synthesis_abs$l_wb,
            abs_synthesis_u_wb  = synthesis_abs$u_wb,
            
            abs_sig_obs  = synth_abs_attr$sig_obs,
            abs_sig_mod  = synth_abs_attr$sig_mod,
            abs_chi2_dof = synth_abs_attr[["chi2/dof"]],
            
            stringsAsFactors = FALSE
          )
          
          synthesis_results <- rbind(synthesis_results, one_row)
          
        
          
        }, error = function(e) {
          cat("Error for emitter:", CF, "| Region:", region, "| VAR:", VAR, "\n  ", conditionMessage(e), "\n")
        })
      }
      
      # ---------------------------------------------------------------------
      # SAVE ALL EMITTERS FOR THIS REGION + VARIABLE
      # ---------------------------------------------------------------------
      output_csv <- file.path(outfile_dir, paste0("synthesis_", region, "_", VAR, ".csv"))
      write.csv(synthesis_results, output_csv, row.names = FALSE)
      
      cat("\nSaved synthesis results:", output_csv, "\n")
      cat(nrow(synthesis_results), "of", length(emitters), "emitters synthesised successfully\n")
      
    }, error = function(e) {
      cat("Error for region:", region, "VAR:", VAR, "\n  ", conditionMessage(e), "\n")
    })
  }
}


