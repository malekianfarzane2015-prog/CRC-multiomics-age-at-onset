# =============================================================
# 01_LOD_summary.R
# Project: CRC multi-omics, age at onset
# Purpose: Quantify below-LOD (censored) values per metabolite
# =============================================================

# ---- Packages ----
# install.packages(c("readxl", "writexl"))   # run once if not installed
library(readxl)
library(writexl)

# ---- 1. Read the data ----
# Everything is read as text on purpose, so R does not silently
# convert "< LOD" into NA before we have counted it.
raw <- read_excel("data/merged_all_metaboCCC.xlsx", col_types = "text")

dim(raw)   # expect 298 rows x 159 columns

# ---- 2. Split clinical from metabolite columns ----
clin_cols <- 1:14            # ColoCare_ID + clinical variables
met_cols  <- 15:ncol(raw)    # metabolites

met <- raw[, met_cols]

cat("Number of metabolites:", ncol(met), "\n")
cat("Number of samples:   ", nrow(met), "\n\n")

# ---- 3. What kinds of non-numeric entries exist? ----
# Collect every value that is not a plain number, and count it.
all_vals <- unlist(met, use.names = FALSE)
all_vals <- trimws(all_vals)

is_plain_number <- grepl("^-?[0-9]+(\\.[0-9]+)?([eE][-+]?[0-9]+)?$", all_vals)

cat("--- Non-numeric entries found in the metabolite block ---\n")
print(sort(table(all_vals[!is_plain_number]), decreasing = TRUE))
cat("\n")

# ---- 4. Count censored values per metabolite ----
# A value is "censored" if it starts with "<" (below detection/quantification)
# or ">" (above range). Your file has only "<" values, but we check both
# so the code stays correct if you add more data later.

count_censored <- function(x) {
  x <- trimws(as.character(x))
  sum(grepl("^<", x), na.rm = TRUE)
}

count_above <- function(x) {
  x <- trimws(as.character(x))
  sum(grepl("^>", x), na.rm = TRUE)
}

count_missing <- function(x) {
  sum(is.na(x) | trimws(as.character(x)) == "")
}

lod_summary <- data.frame(
  metabolite    = colnames(met),
  n_total       = nrow(met),
  n_below       = sapply(met, count_censored),
  n_above       = sapply(met, count_above),
  n_missing     = sapply(met, count_missing),
  stringsAsFactors = FALSE
)

# Percentages, rounded to one decimal
lod_summary$pct_below   <- round(100 * lod_summary$n_below   / lod_summary$n_total, 1)
lod_summary$pct_above   <- round(100 * lod_summary$n_above   / lod_summary$n_total, 1)
lod_summary$pct_missing <- round(100 * lod_summary$n_missing / lod_summary$n_total, 1)

# Sort worst first
lod_summary <- lod_summary[order(-lod_summary$pct_below), ]
rownames(lod_summary) <- NULL

# ---- 5. Which threshold text was used in each metabolite? ----
# Useful later: to impute you need to know the actual LOD value.
which_thresholds <- function(x) {
  x <- trimws(as.character(x))
  hits <- unique(x[grepl("^[<>]", x)])
  if (length(hits) == 0) return(NA_character_)
  paste(sort(hits), collapse = " | ")
}

lod_summary$threshold_labels <- sapply(
  met[, lod_summary$metabolite, drop = FALSE],
  which_thresholds
)

# ---- 6. Look at the results ----
cat("--- Metabolites with the most below-LOD values ---\n")
print(head(lod_summary[, c("metabolite", "n_below", "pct_below", "threshold_labels")], 20))
cat("\n")

# How many metabolites fall into each band?
bands <- cut(lod_summary$pct_below,
             breaks = c(-0.01, 0, 10, 20, 50, 100),
             labels = c("0%", ">0-10%", "10-20%", "20-50%", ">50%"))

cat("--- Distribution of metabolites by % below LOD ---\n")
print(table(bands))
cat("\n")

cat("Overall proportion of censored cells: ",
    round(100 * sum(lod_summary$n_below) / (nrow(met) * ncol(met)), 2), "%\n", sep = "")

# ---- 7. Save the table ----
write_xlsx(lod_summary, "output/LOD_summary_per_metabolite.xlsx")
write.csv(lod_summary, "output/LOD_summary_per_metabolite.csv", row.names = FALSE)

cat("\nSaved to output/LOD_summary_per_metabolite.xlsx\n")
