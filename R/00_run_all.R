# ============================================================
# 00_run_all.R
# Runs the full analysis in order.
#
# Before running, place the three input files in data/ :
#   merged_all_metaboCCC.xlsx
#   MetaboCCC_Germany_LOD.xlsx
#   cytokines_metaboCCC_CAW.xlsx
#
# From the project root:
#   source("R/00_run_all.R")
# ============================================================

set.seed(123)

dir.create("output",  showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# MOFA training needs Python with mofapy2 and is slow, so it is off by
# default. The trained model in output/ is enough to reproduce every
# figure. Set this to TRUE only to refit from scratch.
RETRAIN_MOFA <- FALSE

run <- function(script) {
  path <- file.path("R", script)
  if (!file.exists(path)) {
    warning("Missing: ", path, call. = FALSE)
    return(invisible(NULL))
  }
  cat("\n", strrep("=", 60), "\n", script, "\n", strrep("=", 60), "\n", sep = "")
  t0 <- Sys.time()
  source(path, echo = FALSE)
  cat("  done in", round(difftime(Sys.time(), t0, units = "secs")), "s\n")
}

# ---- Data preparation --------------------------------------
run("01_lod_summary.R")
run("02_impute_lod.R")
run("03_build_dataset.R")
run("04_table1.R")
run("05_transform_metabolites.R")

# ---- Single-platform analyses ------------------------------
run("06_metabolite_pca_volcano.R")
run("07_cytokine_pca_dotplot.R")
run("08_cytokine_qc_figure.R")
run("09_lasso_metabolites.R")
run("10_lasso_cytokines.R")
run("11_supplementary_tables.R")

# ---- Supervised integration --------------------------------
run("12_diablo.R")
run("13_diablo_forest.R")

# ---- Unsupervised integration ------------------------------
run("14_mofa_export.R")

if (RETRAIN_MOFA) {
  run("15_mofa_train.R")
} else {
  cat("\nSkipping MOFA training. Using the saved model in output/.\n",
      "Set RETRAIN_MOFA <- TRUE at the top of this script to refit.\n", sep = "")
}

run("16_mofa_figures.R")
run("17_mofa_forest.R")
run("18_mofa_network.R")

# ---- Microbiome -------------------------------------------
# 19 needs dada2 and the SILVA reference files, and takes about
# an hour. It saves its intermediates, so it is skipped when the
# prepared object already exists.
if (!file.exists("output/microbiome_prepared.rds")) {
  run("19_microbiome_prepare.R")
} else {
  cat("\nSkipping microbiome processing: output/microbiome_prepared.rds exists.\n")
}

run("20_microbiome_table2.R")
run("21_microbiome_alpha.R")
run("22_microbiome_beta.R")
run("23_microbiome_differential.R")
run("24_microbiome_survival.R")

# ---- Record the environment --------------------------------
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")

cat("\n", strrep("=", 60), "\n",
    "Analysis complete.\n",
    "Figures : figures/\n",
    "Objects : output/\n",
    "Session : sessionInfo.txt\n",
    strrep("=", 60), "\n", sep = "")
