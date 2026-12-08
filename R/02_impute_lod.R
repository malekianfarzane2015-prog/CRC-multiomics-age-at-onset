# =============================================================
# 02_impute_LOD.R
# Project: CRC multi-omics, age at onset (MetaboCCC / ColoCare)
#
# What this script does:
#   1. Reads the metabolomics data (as text, so "< LOD" survives)
#   2. Reads the batch-specific LOD file and averages across batches
#   3. Matches metabolite names between the two files (and CHECKS it)
#   4. Excludes metabolites with > 90% of values below LOD
#   5. Imputes censored values:
#         "< LOD"     -> mean batch LOD / 2
#         "< <number>" -> that number / 2   (LLOQ / 2)
#   6. Writes a clean, fully numeric dataset
#
# Approach agreed with Pekka (MetaboCCC): LOD/2 and LLOQ/2 imputation,
# LODs averaged across batches, exclusion above 90% below LOD.
# =============================================================

# install.packages(c("readxl", "writexl"))   # run once if needed
library(readxl)
library(writexl)

# ---- SETTINGS -----------------------------------------------
data_file      <- "data/merged_all_metaboCCC.xlsx"
lod_file       <- "data/MetaboCCC_Germany_LOD.xlsx"
n_clin_cols    <- 14      # columns 1-14 are ID + clinical
exclude_above  <- 90      # exclude metabolites with MORE than this % below LOD
divide_by      <- 2       # LOD/2 and LLOQ/2
# -------------------------------------------------------------


# =============================================================
# 1. READ THE DATA
# =============================================================
# col_types = "text" is essential: it stops R from turning "< LOD"
# into NA before we have had a chance to count and impute it.
raw <- read_excel(data_file, col_types = "text")

cat("Data dimensions:", nrow(raw), "rows x", ncol(raw), "columns\n")

clin <- raw[, 1:n_clin_cols]                       # keep clinical aside
met  <- raw[, (n_clin_cols + 1):ncol(raw)]         # metabolites only

cat("Clinical columns:", ncol(clin), "\n")
cat("Metabolites:     ", ncol(met), "\n\n")


# =============================================================
# 2. READ THE LOD FILE AND AVERAGE ACROSS BATCHES
# =============================================================
# The LOD sheet has TWO header rows:
#   row 1: Class | Compounds | LOD
#   row 2:       |           | Batch1 | Batch2 | ... | Batch6
# So we skip 2 rows and name the columns ourselves.
lod_raw <- read_excel(lod_file, sheet = "LOD", skip = 2,
                      col_names = FALSE, col_types = "text")

# Keep only the first 8 columns: Class, Compound, Batch1..Batch6
lod_raw <- lod_raw[, 1:8]
colnames(lod_raw) <- c("class", "compound",
                       paste0("batch", 1:6))

# Drop empty rows
lod_raw <- lod_raw[!is.na(lod_raw$compound), ]

# Convert the six batch columns to numbers
batch_cols <- paste0("batch", 1:6)
for (b in batch_cols) {
  lod_raw[[b]] <- as.numeric(lod_raw[[b]])
}

# Average across batches (ignoring any missing batch value)
lod_raw$lod_mean <- rowMeans(lod_raw[, batch_cols], na.rm = TRUE)

cat("LOD file: ", nrow(lod_raw), "compounds across", length(batch_cols), "batches\n\n")


# =============================================================
# 3. MATCH NAMES BETWEEN THE TWO FILES
# =============================================================
# The two files spell metabolites differently, e.g.
#   LOD file : "C10:1"   "SM C26:0"   "PC aa C40:1"   "C3-DC (C4-OH)"
#   data     : "C10.1"   "SM.C26.0"   "PC.aa.C40.1"   "C3.DC..C4.OH."
# This function reduces both spellings to the same simple form.
normalise_name <- function(x) {
  x <- trimws(as.character(x))
  x <- gsub("[: ()\\-]", ".", x)   # colons, spaces, brackets, hyphens -> dot
  x <- gsub("\\.+", ".", x)        # collapse repeated dots
  x <- gsub("^\\.|\\.$", "", x)    # drop leading/trailing dot
  tolower(x)
}

lod_raw$key <- normalise_name(lod_raw$compound)

# Simple lookup: normalised name -> mean LOD
lod_lookup <- setNames(lod_raw$lod_mean, lod_raw$key)


# =============================================================
# 4. FIND WHICH METABOLITES HAVE CENSORED VALUES
# =============================================================
# Two kinds of censored value:
#   "< LOD"      -> threshold NOT in the cell, must come from the LOD file
#   "< 0.25"     -> threshold IS in the cell (this is the LLOQ)

has_lod_text <- function(x) any(grepl("^<\\s*LOD", trimws(x)), na.rm = TRUE)
pct_censored <- function(x) 100 * sum(grepl("^<", trimws(x)), na.rm = TRUE) / length(x)

met_info <- data.frame(
  metabolite   = colnames(met),
  pct_below    = sapply(met, pct_censored),
  needs_lod    = sapply(met, has_lod_text),
  stringsAsFactors = FALSE
)
met_info$key <- normalise_name(met_info$metabolite)

# ---- CRITICAL CHECK: can we find an LOD for everything that needs one? ----
need_lod <- met_info[met_info$needs_lod, ]
need_lod$lod_mean <- lod_lookup[need_lod$key]

unmatched <- need_lod$metabolite[is.na(need_lod$lod_mean)]

if (length(unmatched) > 0) {
  cat("\n!!! PROBLEM: no LOD found for these metabolites:\n")
  print(unmatched)
  stop("Fix the name matching before continuing - do NOT ignore this.")
} else {
  cat("Name matching OK:", nrow(need_lod),
      "metabolites needing an LOD were all found.\n\n")
}

cat("--- Mean LOD for metabolites that need one ---\n")
print(need_lod[order(-need_lod$pct_below),
               c("metabolite", "pct_below", "lod_mean")], row.names = FALSE)
cat("\n")


# =============================================================
# 5. EXCLUDE HEAVILY CENSORED METABOLITES
# =============================================================
excluded <- met_info$metabolite[met_info$pct_below > exclude_above]

cat("--- Excluded (>", exclude_above, "% below LOD) ---\n", sep = "")
print(met_info[met_info$metabolite %in% excluded,
               c("metabolite", "pct_below")], row.names = FALSE)

met_keep  <- met[, !(colnames(met) %in% excluded), drop = FALSE]
info_keep <- met_info[!(met_info$metabolite %in% excluded), ]

cat("\nRetained:", ncol(met_keep), "of", ncol(met), "metabolites\n\n")


# =============================================================
# 6. IMPUTE AND CONVERT TO NUMERIC
# =============================================================
# For one metabolite column:
#   "< LOD"   -> mean_lod / 2
#   "< 0.25"  -> 0.25 / 2
#   "0.041"   -> 0.041
impute_column <- function(x, mean_lod = NA) {

  x <- trimws(as.character(x))
  out <- rep(NA_real_, length(x))

  is_lod_text <- grepl("^<\\s*LOD", x, ignore.case = TRUE)
  is_lt_num   <- grepl("^<\\s*[0-9.]+$", x)
  is_plain    <- !is_lod_text & !is_lt_num

  # plain numbers
  out[is_plain] <- suppressWarnings(as.numeric(x[is_plain]))

  # "< number"  -> number / divide_by
  if (any(is_lt_num)) {
    thr <- as.numeric(gsub("^<\\s*", "", x[is_lt_num]))
    out[is_lt_num] <- thr / divide_by
  }

  # "< LOD" -> mean LOD / divide_by
  if (any(is_lod_text)) {
    if (is.na(mean_lod)) stop("A '< LOD' value has no LOD available.")
    out[is_lod_text] <- mean_lod / divide_by
  }

  out
}

met_clean <- met_keep

for (m in colnames(met_clean)) {
  this_lod <- lod_lookup[normalise_name(m)]
  met_clean[[m]] <- impute_column(met_keep[[m]], mean_lod = this_lod)
}

# ---- CHECK: did anything fail to convert? ----
n_na <- sapply(met_clean, function(x) sum(is.na(x)))

if (any(n_na > 0)) {
  cat("!!! WARNING: NAs remain after imputation in these metabolites:\n")
  print(n_na[n_na > 0])
  cat("Inspect these before using the data.\n\n")
} else {
  cat("All values converted to numeric. No NAs remain.\n\n")
}


# =============================================================
# 7. PUT IT BACK TOGETHER AND SAVE
# =============================================================
clean <- cbind(clin, met_clean)

# Quick sanity check: a few summary statistics
cat("--- Sanity check: first 5 metabolites ---\n")
print(summary(met_clean[, 1:5]))
cat("\n")

write_xlsx(clean, "output/metabolomics_clean_imputed.xlsx")
saveRDS(clean, "output/metabolomics_clean_imputed.rds")   # keeps types exactly

# Save the audit trail - you will need this for your Methods section
log_table <- met_info[order(-met_info$pct_below), ]
log_table$lod_mean <- lod_lookup[log_table$key]
log_table$status   <- ifelse(log_table$pct_below > exclude_above,
                             "EXCLUDED", "retained")
log_table$key      <- NULL

write_xlsx(log_table, "output/imputation_log.xlsx")

cat("Saved:\n")
cat("  output/metabolomics_clean_imputed.xlsx\n")
cat("  output/metabolomics_clean_imputed.rds\n")
cat("  output/imputation_log.xlsx   <- keep this for your Methods\n")


# =============================================================
# 8. CANDIDATES FOR THE BINARY (detected / not detected) ANALYSIS
# =============================================================
# Pekka's advice: limit this to metabolites that have an LLOQ,
# i.e. the ones whose cells carry a numeric threshold.
binary_candidates <- info_keep[!info_keep$needs_lod & info_keep$pct_below > 20, ]

cat("\n--- Possible binary-variable metabolites (LLOQ, >20% censored) ---\n")
if (nrow(binary_candidates) == 0) {
  cat("(none)\n")
} else {
  print(binary_candidates[order(-binary_candidates$pct_below),
                          c("metabolite", "pct_below")], row.names = FALSE)
}
