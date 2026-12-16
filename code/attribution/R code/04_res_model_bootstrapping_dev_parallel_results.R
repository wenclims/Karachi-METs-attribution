library(devtools)
library(future)
library(future.apply)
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
save_dir_res  <- "outputs/attribution/tables/models/"

#Files
gmst <- read.table(paste0(data_dir, "gmst_smoothed.txt"), col.names = c("year", "gmst"))
files <- list.files(data_dir, pattern = "KARACHI_.*_MODEL_MASI\\.csv$", full.names = TRUE)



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

first_year <- 1950
last_year  <- 2024

# ---------------------------
# One job per (VAR, csv_file)
# ---------------------------
jobs <- expand.grid(VAR = VARS, csv_file = files, stringsAsFactors = FALSE)

run_one <- function(VAR, csv_file) {
  rp  <- as.numeric(vals[VAR])
  tag <- paste(VAR, "|", basename(csv_file))
  
  tryCatch({
    parts      <- strsplit(basename(csv_file), "_")[[1]]
    model_name <- parts[1]
    region     <- parts[2]
    
    var <- read.csv(csv_file)
    df  <- merge(gmst, var)
    
    cov_2024 <- gmst[gmst$year == event_year, "gmst", drop = FALSE]
    if (nrow(cov_2024) == 0) return(list(tag = tag, status = "skipped (no event-year row)"))
    
    cov_cf <- rbind("hist" = cov_2024 - c(gmst_shift, 0, 0))
    
    output_file <- paste0(
      save_dir_res, "models", "_", region, "_", model_name, "_",
      VAR, "_rp", rp, "_bootstrapped_results_countries.csv"
    )
    
    mdl <- fit_ns("gev", "fixeddisp", df, VAR, c("gmst"), lower = TRUE)
    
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
      nsamp        = 500
    )
    
    write.csv(province_res, output_file)
    list(tag = tag, status = "ok", file = output_file)
    
  }, error = function(e) {
    list(tag = tag, status = paste("ERROR:", conditionMessage(e)))
  })
}

# ---------------------------
# Run in parallel
# ---------------------------
cat("availableCores():", parallelly::availableCores(), "\n")
cat("detectCores():   ", parallel::detectCores(), "\n")

# Set this by hand if availableCores() reports 1 (cluster/cgroup limits can do that)
n_workers <- max(1, min(nrow(jobs), parallelly::availableCores() - 1))
# n_workers <- 8

# multisession always runs in separate R processes (multicore silently falls back
# to sequential in RStudio or when forking is disabled)
plan(multisession, workers = n_workers)

cat("Total jobs:", nrow(jobs), "| workers actually in use:", nbrOfWorkers(), "\n")

results <- future_mapply(
  run_one,
  VAR             = jobs$VAR,
  csv_file        = jobs$csv_file,
  SIMPLIFY        = FALSE,
  future.seed     = TRUE,
  future.packages = "rwwawcs"
)

plan(sequential)

# ---------------------------
# Summary
# ---------------------------
for (r in results) cat(r$tag, "->", r$status, "\n")


#Combined all file into one
REGIONS <- c(
  "KARACHI"
)

obs_dir <- save_dir_res

for (VAR in VARS) {
  rp <- as.numeric(vals[VAR])
  
  cat("\n====================\nProcessing:", VAR, "\n====================\n")
  
  for (region in REGIONS) {
    
    cat("\n--- Region:", region, "---\n")
    
    tryCatch({
      
      # ----------------------------
      # File matching
      # ----------------------------
      file_pattern <- paste0("^models_.*_",region,"_",VAR,"_rp",rp ,"_bootstrapped_results_countries\\.csv$")
      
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
          paste(outfile_dir, "combined_emission", sep = "/"),
          paste0(
            "combined_models_", region, "_", VAR,
            "_bootstrapped_results_countries.csv"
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