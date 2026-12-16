library(devtools)
suppressMessages(library(rwwawcs))



# ---------------------------
# 🔧 CONFIG — change only here
# ---------------------------
setwd("/Karachi-METs-attribution/")  #Set the Path here

event_year <- 2024                           # EVENT YEAR
gmst_shift <- 1.3                            # GMST shift for counterfactual
data_dir  <- "data/attribution/"
save_dir  <- "outputs/attribution/" 
save_dir_figs  <- "outputs/attribution/figures/figure1/"            # OUTPUT FOLDER
save_dir_res  <- "outputs/attribution/tables/models/"
outfile_dir  <- paste0("outputs/attribution/tables/", "combined_emission", "/")


VARS <- c(
  "Over_65_Years_Indoor_min",
  "Young_Adult_Outdoor_min",
  "Over_65_Years_Outdoor_min",
  "Young_Adult_Indoor_min"
)


REGIONS <- c(
  "KARACHI"
)


#Modified according to our case
infer_infinite <- function(models_in) {
  
  # Split out columns
  est <- est_n <- models_in[, 1]
  l   <- l_n   <- models_in[, 2]
  u   <- u_n   <- models_in[, 3]
  
  # Model names and significance markers
  mnames <- rownames(models_in)
  mnames <- paste0(mnames, c("*", "")[is.finite(est) + 1])
  mnames <- paste0(mnames, c("*", "")[is.finite(u) + 1])
  mnames <- paste0(mnames, c("*", "")[is.finite(l) + 1])
  
  #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # 1. REPLACE INFINITE LOWER BOUNDS
  
  finite_est <- est[is.finite(est)]
  
  if (length(finite_est) > 0) {
    highest_est <- max(finite_est)
    l_n[!is.finite(l_n)] <- highest_est
  }
  
  #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # 2. REPLACE INFINITE UPPER BOUNDS
  
  inf_upper <- !is.finite(u_n)
  
  if (any(inf_upper)) {
    valid <- is.finite(est) & is.finite(l_n) & est > 0 & l_n > 0
    
    u_n[inf_upper & valid] <-
      exp(log(est[inf_upper & valid]) +
            3 * (log(est[inf_upper & valid]) -
                   log(l_n[inf_upper & valid])))
  }
  
  #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # 3. REPLACE INFINITE BEST ESTIMATES
  
  inf_est <- !is.finite(est_n)
  
  if (any(inf_est)) {
    
    finite_upper <- u_n[is.finite(u_n)]
    
    if (length(finite_upper) > 0) {
      highest_upper <- max(finite_upper)
      est_n[inf_est] <- highest_upper
    }
  }
  
  #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # 4. RECALCULATE REMAINING INFINITE UPPER BOUNDS
  
  inf_upper <- !is.finite(u_n)
  
  if (any(inf_upper)) {
    
    valid <- is.finite(est_n) & is.finite(l_n) &
      est_n > 0 & l_n > 0
    
    u_n[inf_upper & valid] <-
      exp(log(est_n[inf_upper & valid]) +
            3 * (log(est_n[inf_upper & valid]) -
                   log(l_n[inf_upper & valid])))
  }
  
  #~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
  # RETURN RESULTS
  
  return(data.frame(
    est = est_n,
    lower = l_n,
    upper = u_n,
    row.names = mnames
  ))
}



for (VAR in VARS) {
  
  cat("\n====================\nProcessing:", VAR, "\n====================\n")
  
  for (region in REGIONS) {
    
    cat("\n--- Region:", region, "---\n")
    
    tryCatch({
      
      
      obs_res <- read.csv(
        file.path(outfile_dir,
                  paste0("combined_obs_",region,"_",VAR,"_bootstrapped_results_countries.csv")),
        row.names = "X"
      )
      
      model_res <- read.csv(
        file.path(outfile_dir,
                  paste0("combined_models_",region,"_",VAR,"_bootstrapped_results_countries.csv")),
        row.names = "X.1"
      )
      
      
      print(obs_res[,grepl("PR.PI", colnames(obs_res))])
      print(infer_infinite(obs_res[,grepl("PR.PI", colnames(obs_res))]))
      print(model_res[,grepl("attr_PR.PI", colnames(model_res))])
      print(infer_infinite(model_res[,grepl("attr_PR.PI", colnames(model_res))]))


      
      # 
      synth_pr_attr <- synthesis(infer_infinite(obs_res[,grepl("PR.PI", colnames(obs_res))]), infer_infinite(model_res[,grepl("PR.PI", colnames(model_res))]), synth_type = "PR")
      synth_rel_attr <- synthesis(obs_res[,grepl("dI.abs.PI", colnames(obs_res))], model_res[,grepl("attr_dI.abs.PI", colnames(model_res))], synth_type = "abs")
      #synth_rel_attr <- synthesis(obs_res[,grepl("dI.rel", colnames(obs_res))], model_res[,grepl("attr_dI.rel.hist", colnames(model_res))], synth_type = "rel")
      synth_rel_attr
      output_file<-paste0("outputs/attribution/figures/synthesis/",region,"_",VAR,"abs.png")
      png(output_file, width=5, height=6, units="in", res=1200)
      prep_window(c(1,1), mar = c(1,1.2,0.5,0.5), oma = c(1,7,0,0))
      plot_synthesis(synth_rel_attr, xlim = c(min(obs_res[,grepl("dI.abs.PI_lower", colnames(obs_res))])-0.1,0.5))
      dev.off()
      output_file<-paste0("outputs/attribution/figures/synthesis/",region,"_",VAR,"PR.png")
      png(output_file, width=5, height=6, units="in", res=1200)
      prep_window(c(1,1), mar = c(1,1.2,0.5,0.5), oma = c(1,7,0,0))
      plot_synthesis(synth_pr_attr, xlim = c(0.0100, 100000000))
      dev.off()
      
      cat("\n====================\nResults:", VAR, "\n====================\n")
      print(paste0("Synthesis Intensity : "))
      print(synth_rel_attr)
      print(paste0("Synthesis PR: " ))
      print(synth_pr_attr)
     
      
    }, error = function(e) {
      cat(
        "❌ Error for region:", region,
        "VAR:", VAR, "\n",
        e$message, "\n"
      )
    })
  }
}


