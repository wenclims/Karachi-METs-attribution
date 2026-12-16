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
save_dir_res  <- "outputs/attribution/tables/observation"


#Files
gmst <- read.table(paste0(data_dir, "gmst_smoothed.txt"), col.names = c("year", "gmst"))
files <- list.files(data_dir, pattern = "PAKISTAN_KARACHI_.*_MSAI\\.csv$", full.names = TRUE)


#Setting
VARS <- c(
  "Over_65_Years_Indoor_min",
  "Over_65_Years_Outdoor_min",
  "Young_Adult_Indoor_min",
  "Young_Adult_Outdoor_min"
  
)



for (VAR in VARS) {
  cat("\n====================\nProcessing:", VAR, "\n====================\n")
  
  for (csv_file in files) {
    tryCatch({
      
      fname <- basename(csv_file)
      parts <- strsplit(fname, "_")[[1]]
      country <- parts[1]
      region  <- parts[2]
      data_type  <- parts[3]
      
      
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
      heat_impact <- read.csv(csv_file)
      # heat_impact <- heat_impact[heat_impact$year >= 1979, ]
      df <- merge(gmst, heat_impact)
      
      # Output directory
      out_base <- paste0(save_dir_figs, country, "_", region,"_",data_type, "_", VAR)
      
      # ================== Detection Plot ==================
      img_det <- paste0(out_base, "_det.png")
      
      png(img_det, width=1200, height=800, res=150)
      plot(df$year - 0.5,
           df[[VAR]], type="s", lwd=2,
           xlab="Years", ylab="MET",
           main=paste(VAR," ~ Trend (",region,", ",cond,", ",age,")"))
      if (event_year %in% df$year) {
        points(df[df$year == event_year, c("year", VAR)],
               pch=22, bg="magenta", lwd=2, cex=1.2)
      }
      
      # --- Trend significance & per-decade change ---
      lm_fit     <- lm(df[[VAR]] ~ df$year)
      lm_sum     <- summary(lm_fit)
      p_val      <- lm_sum$coefficients["df$year", "Pr(>|t|)"]
      slope      <- coef(lm_fit)["df$year"]
      per_decade <- slope * 10
      
      # Regression trend line
      abline(lm_fit, col="firebrick", lwd=2, lty=2)

      # Legend
      sig_star   <- ifelse(p_val < 0.05, "Significant", "Not significant")
      trend_dir  <- ifelse(per_decade >= 0, "+", "")
      p_label    <- ifelse(p_val < 0.001, "p<0.001", paste0("p=", formatC(p_val, digits=3, format="f")))
      
      legend("topright",
             legend  = c(
               sig_star,
               p_label,
               paste0("Trend: ", trend_dir, formatC(per_decade, digits=3, format="f"), " / decade")
             ),
             bty      = "o",          # box around legend
             box.lwd  = 1.5,          # box border thickness
             bg       = "white",      # white background inside box
             text.font = 2,           # 2 = bold
             text.col = c(ifelse(p_val < 0.05, "firebrick", "gray40"), "black", "black"),
             cex      = 0.85)
      # ----------------------------------------------
      #Column names
      dev.off()
      
      cat("✅ Detection plot:", img_det, "\n")

      # ================== Fit Model ==================
      mdl <- fit_ns(
        "gev", "fixeddisp",
        df,
        VAR, c("gmst"),
        lower = TRUE,
        ev_year = event_year
      )

      ymin <- min(df[[VAR]], na.rm=TRUE) - 0.1
      ymax <- max(df[[VAR]], na.rm=TRUE) + 0.1

      # ================== Trend Plot ==================
      img_trend <- paste0(out_base, "_trend.png")

      png(img_trend, width=1200, height=800, res=150)
      plot_covtrend(
        mdl, "gmst", ylim = c(ymin,ymax),
        rp = c(10, 40), nsamp = 500,
        add_loess = FALSE,
        legend_pos = "topleft",
        ylab = "MET",
        ci_cov = data.frame(gmst = c(gmst_shift, 0)),
        main = paste(VAR," ~ GMST (",region,", ",cond,", ",age,")")
      )
      dev.off()

      cat("✅ Trend plot:", img_trend, "\n")

      # ================== Return Level Plot ==================
      cov_2024 <- df[df$year == event_year, c("gmst", VAR), drop = FALSE]

      if (nrow(cov_2024) == 0) {
        cat("⚠️ No 2024 data:", csv_file, "\n")
        next
      }

      cov_f  <- cov_2024
      cov_cf <- cov_2024
      cov_cf$gmst <- cov_cf$gmst - gmst_shift

      img_rl <- paste0(out_base, "_returnlevels.png")

      png(img_rl, width=1200, height=800, res=150)
      plot_returnlevels(
        mdl,
        cov_f = cov_f,
        cov_cf = cov_cf,
        nsamp = 500,
        ylim = c(ymin, ymax),
        ylab = "MET",
        legend_pos = "topleft",
        main = paste("Current vs Preindustrial (",region,", ",cond,", ",age,")")
      )
      dev.off()

      cat("✅ Return level plot:", img_rl, "\n")
      
    }, error = function(e) {
      cat("❌ Error for", csv_file, ":", e$message, "\n")
    })
  }
}
print("All done!")



