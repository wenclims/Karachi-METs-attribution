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
outfile_dir <- "outputs/attribution/tables/"
save_dir_res  <- "outputs/attribution/tables/observation/"

#Files
gmst <- read.table(paste0(data_dir, "gmst_smoothed.txt"), col.names = c("year", "gmst"))
files <- list.files(data_dir, pattern = "PAKISTAN_KARACHI_.*_MSAI\\.csv$", full.names = TRUE)



# Countries
carbon_majors <- read.csv(paste0(data_dir, "countries_attribution_scaled_1.3K.csv"), stringsAsFactors = FALSE)

# Convert to named vector
delta_gmst <- setNames(
  carbon_majors$warming_contribution_K,
  carbon_majors$country
)

#Setting
VARS <- c(
  "Over_65_Years_Indoor_min",
  "Over_65_Years_Outdoor_min",
  "Young_Adult_Indoor_min",
  "Young_Adult_Outdoor_min"
  
)


for (VAR in VARS) {
  
  for (csv_file in files) {
    
    tryCatch({
      
      ev_year <- event_year
      
      fname <- basename(csv_file)
      parts <- strsplit(fname, "_")[[1]]
      
      model_name <- parts[1]
      region  <- parts[2]
      data_type  <- parts[3]

      
      heat_impact <- read.csv(csv_file)
      # heat_impact <- heat_impact[heat_impact$year >= 1979, ]
      df <- merge(gmst, heat_impact)
      
      output_file <- paste0(
        save_dir_res,
        "obs_", data_type, "_",
        region, "_",
        model_name, "_",
        VAR, "_bootstrapped_results_countries.csv"
      )
      
      output_file_s <- paste0(
        save_dir_res,
        "obs_", data_type, "_",
        region, "_",
        model_name, "_",
        VAR, "_bootstrapped_samples_countries.csv"
      )
      
      cov_2024 <- gmst[gmst$year == ev_year, "gmst", drop = FALSE]
      if (nrow(cov_2024) == 0) next
      
      cov_cf <- rbind(
        "hist"  = cov_2024 - c(gmst_shift, 0, 0)
      )
      
      
  
    
      
      mdl <- fit_ns(
        "gev", "fixeddisp",
        df,
        VAR, c("gmst"),
        lower = TRUE,
        ev_year = ev_year
      )
      
      province_res <- boot_ci_emitters(
        mdl          = mdl,
        gmst_factual = cov_2024,            # today's GMST
        gmst_pi      = cov_cf,             # pre-industrial GMST
        delta_gmst   = delta_gmst,
        nsamp        = 500,             # bootstrap samples
        ci           = 0.95             # 95% confidence interval
      )
      
      
      # province_res <- boot_ci(
      #   mdl,
      #   cov_f = cov_2024,
      #   cov_cf = cov_cf,
      #   nsamp = 500
      # )
      
      write.csv(province_res$est_ci, output_file)
      write.csv(province_res$samples, output_file_s)
      
    }, error = function(e) {
      cat("❌ Error for", csv_file, ":", e$message, "\n")
    })
  }
}



#Combined all file into one
REGIONS <- c(
  "KARACHI"
)


for (VAR in VARS) {
  cat("\n====================\nProcessing:", VAR, "\n====================\n")
  
  for (region in REGIONS) {
    tryCatch({
      
      
      # Define file pattern to strictly match desired files
      file_pattern <- paste0("^obs_.*_",region,"_.*_",VAR,"_bootstrapped_results_countries\\.csv$")
      print(file_pattern)
      
      # Get files from both folders
      files <- list.files(
        file.path(outfile_dir, "observation"),
        pattern = file_pattern,
        full.names = TRUE
      )
    
      
      res <- t(sapply(files, function(fnm) {
        
        obs_res <- read.csv(fnm, row.names = "X")
        
        as.data.frame(
          t(
            unlist(
              lapply(
                rownames(obs_res),
                function(cnm)
                  setNames(
                    obs_res[cnm, ],
                    paste(
                      gsub("_", "-", cnm),
                      c("est", "lower", "upper"),
                      sep = "_"
                    )
                  )
              )
            )
          )
        )
      }))
      # # Set rownames based on file name (province)
      rownames(res) <- sapply(strsplit(gsub(".csv", "", rownames(res)), "_"), "[",2)
      print(res)
      # Write combined results to a single file
      write.csv(
        res,
        file.path(
          paste(outfile_dir, "combined_emission", sep = "/"),
          paste0(
            "combined_obs_", region, "_", VAR,
            "_bootstrapped_results_countries.csv"
          )
        ),
        row.names = TRUE
      )
 
      
      
    }, error = function(e) {
      cat("❌ Error for", csv_file, ":", e$message, "\n")
    })
  }
}
print("All done with bootstrapped results compilation!")

