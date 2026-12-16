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

#Files
gmst <- read.table(paste0(data_dir, "gmst_smoothed.txt"), col.names = c("year", "gmst"))
files <- list.files(data_dir, pattern = "KARACHI_.*_MODEL_MASI\\.csv$", full.names = TRUE)



# Countries
carbon_majors <- read.csv(paste0(data_dir, "countries_attribution_scaled_1.3K.csv"), stringsAsFactors = FALSE)

# Convert to named vector
delta_gmst <- setNames(
  carbon_majors$warming_contribution_K,
  carbon_majors$country
)




VARS <- c(
  "Over_65_Years_Indoor_min",
  "Young_Adult_Outdoor_min",
  "Over_65_Years_Outdoor_min",
  "Young_Adult_Indoor_min"
)


vals <- c(
  Over_65_Years_Indoor_min  = 40,
  Young_Adult_Outdoor_min   = 60,
  Over_65_Years_Outdoor_min = 75,
  Young_Adult_Indoor_min    = 45
)

first_year<-1950
last_year<-2024
ev_year<-2024

for (VAR in VARS) {
  cat("\n====================\nProcessing:", VAR, "\n====================\n")
  rp <- as.numeric(vals[VAR])
  print(rp)
  
  for (csv_file in files) {
    tryCatch({
      ev_year = event_year
      
      fname <- basename(csv_file)
      parts <- strsplit(fname, "_")[[1]]
      model_name <- parts[1]
      region  <- parts[2]
      
      
      age_raw <- parts[3]
      age <- paste(strsplit(VAR, "_")[[1]][1],
                   strsplit(VAR, "_")[[1]][2])
      
      cond <- strsplit(VAR, "_")[[1]][4]
      
      age_first <- strsplit(VAR, "_")[[1]][1]
      
      if (age_first == "Over") {
        cond <- strsplit(VAR, "_")[[1]][4]
      }else{
        cond <- strsplit(VAR, "_")[[1]][3]
      }
      
      
      
      
      
      # Read and merge
      var <- read.csv(csv_file)
      df <- merge(gmst, var)
      
      cov_2024 <- gmst[gmst$year == ev_year, "gmst", drop = FALSE]
      if (nrow(cov_2024) == 0) next
      
      cov_cf <- rbind(
        "hist"  = cov_2024 - c(gmst_shift, 0, 0)
      )
      
      cov_fut <- cov_2024 + c(0.7)
      
      output_file <- paste0(
        save_dir_res,
        "model", "_",
        region, "_",
        model_name, "_",
        VAR,"_rp",rp ,"_bootstrapped_results_countries.csv"
      )
      
      

      mdl <- fit_ns(
        "gev", "fixeddisp",
        df,
        VAR, c("gmst"),
        lower = TRUE,
      )
      
      province_res <- cmodel_results_emitters(
        mdl          = mdl,
        rp           = rp,
        gmst_factual = cov_2024,
        gmst_pi      = cov_cf,
        cov_f        = cov_2024,
        cov_hist     = cov_cf,
        delta_gmst   = delta_gmst,
        y_start      = first_year,
        y_now        = last_year,
        y_fut        = 2050,
        nsamp        = 500,
      )

      print(province_res)
      
      write.csv(province_res, output_file)
      
      
    }, error = function(e) {
      cat("❌ Error for", csv_file, ":", e$message, "\n")
    })
  }
}






#Combined all file into one
REGIONS <- c(
  "KARACHI"
)

obs_dir <- file.path(save_dir_res, "models")

for (VAR in VARS) {
  rp <- as.numeric(vals[VAR])
  
  cat("\n====================\nProcessing:", VAR, "\n====================\n")
  
  for (region in REGIONS) {
    
    cat("\n--- Region:", region, "---\n")
    
    tryCatch({
      
      # ----------------------------
      # File matching
      # ----------------------------
      file_pattern <- paste0("^models_.*_",region,"_",VAR,"_rp",rp ,"_bootstrapped_results_new\\.csv$")
      
      files <- list.files(
        obs_dir,
        pattern = file_pattern,
        full.names = TRUE
      )
      
      if (length(files) == 0) {
        warning("No files found for ", region, " / ", VAR)
        next
      }
      
      res <- t(sapply(files, read.csv))
      rownames(res) <- sapply(rownames(res), function(rnm) paste0(strsplit(rnm, "_")[[1]][2], collapse = "_"))
      print(res)
      
      # ----------------------------
      # Write combined output
      # ----------------------------
      write.csv(
        res,
        file.path(
          paste(save_dir_res, "combined_emission", sep = "/"),
          paste0(
            "combined_models_", region, "_", VAR,
            "_bootstrapped_results_new.csv"
          )
        ),
        row.names = TRUE
      )
      
    }, error = function(e) {
      cat(
        "❌ Error for region:", region,
        "VAR:", VAR, "\n",
        e$message, "\n"
      )
    })
  }
}

cat("\n✅ All done with bootstrapped results compilation!\n")






























for (VAR in VARS) {
  
  for (csv_file in files) {
    
    tryCatch({
      
      ev_year <- 2024
      
      fname <- basename(csv_file)
      parts <- strsplit(fname, "__")[[1]]
      
      model_name <- parts[1]
      region  <- parts[2]

      heat_impact <- read.csv(csv_file)
      df <- merge(gmst, heat_impact)
      
      output_file <- paste0(
        save_dir_res,
        "obs_", obs_type, "_",
        region, "_",
        model_name, "_",
        VAR, "_bootstrapped_results.csv"
      )
      
      cov_2024 <- gmst[gmst$year == ev_year, "gmst", drop = FALSE]
      if (nrow(cov_2024) == 0) next
      
      cov_cf <- rbind(
        "hist" = cov_2024 - c(1.3, 0, 0)
      )
      
      mdl <- fit_ns(
        "gev", "fixeddisp",
        df,
        VAR, c("gmst"),
        lower = TRUE,
        ev_year = ev_year
      )
      
      province_res <- boot_ci(
        mdl,
        cov_f = cov_2024,
        cov_cf = cov_cf,
        nsamp = 500
      )
      
      write.csv(province_res, output_file)
      
    }, error = function(e) {
      cat("❌ Error for", csv_file, ":", e$message, "\n")
    })
  }
}
