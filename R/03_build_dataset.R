# =============================================================
# 04_build_final_dataset.R
# Project: Multi-omics analysis of colorectal cancer age at onset
#
# Builds the final analysis dataset from:
#   - output/metabolomics_clean_imputed.rds   (from script 02)
#   - the MSD cytokine workbook
#
# ORDER OF OPERATIONS
#   1. Apply all assay QC rules to the cytokines FIRST
#        Below LLOD        -> LLOD / 2
#        Above ULOD flag   -> ULOD
#        Measured > ULOD   -> ULOD        (truncation, applied consistently)
#        Reported <= 0     -> LLOD / 2    (undetectable, lab did not flag it)
#        Discarded         -> NA
#        Singlet           -> value kept, recorded for sensitivity analysis
#   2. Merge the QC'd cytokines onto the LOD-imputed metabolomics
#   3. Drop patients with no usable cytokine data
#   4. log2-transform the cytokines (UNSCALED)
#   5. KNN-impute only values lost to assay error
#   6. Define age at onset groups
#   7. Restrict to invasive disease (stages I-IV)
#
# Expected: 279 patients, 142 metabolites, 5 cytokines
#           39 early-onset, 240 late-onset
# =============================================================

library(readxl)
library(VIM)

# ---- SETTINGS -----------------------------------------------
metab_file    <- "output/metabolomics_clean_imputed.rds"
cyto_file     <- "~/Desktop/cytokines_metaboCCC_CAW (1).xlsx"
knn_k         <- 5
truncate_ulod <- TRUE   # TRUE: any value above ULOD is set to ULOD
exclude_stage0 <- TRUE  # TRUE: drop carcinoma in situ (stage 0)
set.seed(123)
# -------------------------------------------------------------

dir.create("output", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

cat("\n#############################################################\n")
cat("# BUILDING FINAL DATASET\n")
cat("#############################################################\n\n")


# =============================================================
# 1. DETECTION LIMITS  (MSD Set 2 README, U-PLEX panel)
# =============================================================
# 'Analyte' = spelling used in the QC sheets
# 'column'  = column name in the cytokine data file
# The LLOD varies by batch; these are the README averages.

limits <- data.frame(
  Analyte = c("IL-6",  "IL-8",  "MCP-1", "SDF1-a", "TNF-a"),
  column  = c("IL6",   "IL8",   "MCP1",  "SDF1a",  "TNFa"),
  LLOD    = c(0.2433,  0.1190,  0.4158,  72.72,    0.5124),
  ULOD    = c(990,     1104,    3280,    51600,    1826),
  stringsAsFactors = FALSE
)

cyto5 <- limits$column

cat("--- Analytes and detection limits ---\n")
print(limits)
cat("\n")


# =============================================================
# 2. READ THE CYTOKINE WORKBOOK
# =============================================================
conc  <- as.data.frame(read_excel(cyto_file, sheet = "Sheet 1"))
below <- as.data.frame(read_excel(cyto_file, sheet = "Below Curve"))
above <- as.data.frame(read_excel(cyto_file, sheet = "Above curve"))
disc  <- as.data.frame(read_excel(cyto_file, sheet = "Discarded Samples"))
sing  <- as.data.frame(read_excel(cyto_file, sheet = "Singlet"))

names(conc) <- sub("^LBL_", "", names(conc))
conc$ColoCare_ID <- as.character(conc$ColoCare_ID)

cat("Cytokine workbook:", nrow(conc), "patients\n")

missing_cols <- setdiff(cyto5, names(conc))
if (length(missing_cols) > 0) {
  cat("Columns found:\n"); print(names(conc))
  stop("Expected cytokine columns missing: ", paste(missing_cols, collapse = ", "))
}

# Keep only ID + the five analytes.
# The other six (CRP, SAA, sICAM-1, sVCAM-1, VEGF-A, VEGF-D) were available
# in fewer than 80% of patients and are excluded from the study.
cyto <- conc[, c("ColoCare_ID", cyto5)]
cyto[cyto5] <- lapply(cyto[cyto5], function(x) as.numeric(as.character(x)))

cat("Missing cytokine values before QC:\n")
print(colSums(is.na(cyto[, cyto5])))
cat("\n")


# =============================================================
# 3. APPLY THE QC RULES  (per analyte, before merging)
# =============================================================
qc_log       <- list()
trunc_record <- list()

for (i in seq_len(nrow(limits))) {

  analyte <- limits$Analyte[i]
  col     <- limits$column[i]
  llod    <- limits$LLOD[i]
  ulod    <- limits$ULOD[i]

  # --- Flags for THIS analyte only ---
  # One patient can be below-LLOD for TNF-a and fine for MCP-1, so flags
  # must never be matched by patient ID alone.
  ids_below <- as.character(below$ColoCare_ID[below$Analyte == analyte])
  ids_above <- as.character(above$ColoCare_ID[above$Analyte == analyte])
  ids_disc  <- as.character(disc$ColoCare_ID[disc$Analyte  == analyte])

  r_below <- which(cyto$ColoCare_ID %in% ids_below)
  r_above <- which(cyto$ColoCare_ID %in% ids_above)
  r_disc  <- which(cyto$ColoCare_ID %in% ids_disc)

  # --- 3a. Censored low: below the limit of detection ---
  cyto[r_below, col] <- llod / 2

  # --- 3b. Censored high: flagged above the curve ---
  cyto[r_above, col] <- ulod

  # --- 3c. Discarded: no usable measurement ---
  cyto[r_disc, col] <- NA

  # --- 3d. Reported zeros: undetectable, treat as below LLOD ---
  r_zero <- which(!is.na(cyto[[col]]) & cyto[[col]] <= 0)
  if (length(r_zero) > 0) {
    cat("  ", analyte, ": zero value set to LLOD/2 for patient(s)",
        cyto$ColoCare_ID[r_zero], "\n")
    cyto[r_zero, col] <- llod / 2
  }

  # --- 3e. Measured values above the ULOD: truncate for consistency ---
  r_trunc <- integer(0)
  if (truncate_ulod) {
    r_trunc <- which(!is.na(cyto[[col]]) & cyto[[col]] > ulod)
    if (length(r_trunc) > 0) {
      trunc_record[[analyte]] <- data.frame(
        ColoCare_ID = cyto$ColoCare_ID[r_trunc],
        Analyte     = analyte,
        measured    = cyto[[col]][r_trunc],
        set_to      = ulod,
        stringsAsFactors = FALSE
      )
      cyto[r_trunc, col] <- ulod
    }
  }

  qc_log[[analyte]] <- data.frame(
    Analyte          = analyte,
    below_LLOD       = length(r_below),
    above_flag       = length(r_above),
    measured_gt_ULOD = length(r_trunc),
    at_ULOD_total    = sum(!is.na(cyto[[col]]) & cyto[[col]] == ulod),
    discarded        = length(r_disc),
    zeros_fixed      = length(r_zero),
    still_NA         = sum(is.na(cyto[[col]])),
    stringsAsFactors = FALSE
  )
}

qc_summary <- do.call(rbind, qc_log)
rownames(qc_summary) <- NULL

cat("\n--- QC replacements applied ---\n")
print(qc_summary)

if (length(trunc_record) > 0) {
  trunc_table <- do.call(rbind, trunc_record)
  rownames(trunc_table) <- NULL
  cat("\n--- Measured values truncated to the ULOD ---\n")
  print(trunc_table)
  write.csv(trunc_table, "output/cytokine_truncated_to_ULOD.csv", row.names = FALSE)
}

# --- Singlets: kept as measured, recorded for the sensitivity analysis ---
singlet_pairs <- data.frame(
  ColoCare_ID = as.character(sing$ColoCare_ID),
  Analyte     = as.character(sing$Analyte),
  stringsAsFactors = FALSE
)
singlet_pairs <- singlet_pairs[singlet_pairs$Analyte %in% limits$Analyte, ]

cat("\nSinglet measurements (whole assay):", nrow(singlet_pairs),
    "across", length(unique(singlet_pairs$ColoCare_ID)), "patients\n\n")


# =============================================================
# 4. MERGE ONTO THE LOD-IMPUTED METABOLOMICS
# =============================================================
metab <- readRDS(metab_file)
metab$ColoCare_ID <- as.character(metab$ColoCare_ID)

clinical_names <- names(metab)[2:14]
metab_names    <- names(metab)[15:ncol(metab)]

cat("Metabolomics:", nrow(metab), "patients,", length(metab_names), "metabolites\n")

only_metab <- setdiff(metab$ColoCare_ID, cyto$ColoCare_ID)
only_cyto  <- setdiff(cyto$ColoCare_ID, metab$ColoCare_ID)
in_both    <- intersect(metab$ColoCare_ID, cyto$ColoCare_ID)

cat("In metabolomics only:", length(only_metab), "\n")
cat("In cytokines only:   ", length(only_cyto), "\n")
cat("Matched:             ", length(in_both), "\n")

met_cy <- merge(metab, cyto, by = "ColoCare_ID")

if (nrow(met_cy) != length(in_both)) stop("Merge changed the row count.")
if (any(duplicated(met_cy$ColoCare_ID))) stop("Duplicate IDs after merge.")

cat("After merge:", nrow(met_cy), "patients x", ncol(met_cy), "columns\n\n")


# =============================================================
# 5. DROP PATIENTS WITH NO USABLE CYTOKINE DATA
# =============================================================
n_avail <- rowSums(!is.na(met_cy[, cyto5]))

cat("--- Cytokines available per patient ---\n")
print(table(n_avail))

drop_ids <- as.character(met_cy$ColoCare_ID[n_avail == 0])

disc_ids <- unique(as.character(disc$ColoCare_ID[disc$Analyte %in% limits$Analyte]))
cat("\nPatients with 0 of 5 analytes:", length(drop_ids), "\n")
print(drop_ids)
cat("All on the laboratory's discarded list:", all(drop_ids %in% disc_ids), "\n")

met_cy <- met_cy[n_avail > 0, ]
cat("\nAfter exclusion:", nrow(met_cy), "patients\n\n")


# =============================================================
# 6. log2 TRANSFORMATION OF THE CYTOKINES
# =============================================================
mins <- sapply(met_cy[, cyto5], min, na.rm = TRUE)
maxs <- sapply(met_cy[, cyto5], max, na.rm = TRUE)

cat("--- Range per analyte before log2 ---\n")
print(data.frame(min = mins, max = maxs))

if (any(mins <= 0)) stop("A non-positive value would break log2.")

met_cy[cyto5] <- lapply(met_cy[cyto5], log2)

cat("\nlog2 applied (no +1 offset: all values are positive).\n")
cat("Infinite values:",
    sum(sapply(met_cy[, cyto5], function(x) sum(is.infinite(x)))), "\n\n")


# =============================================================
# 7. KNN IMPUTATION
# =============================================================
# Only values lost to assay error reach this step; censored values were
# already resolved by the LLOD and ULOD rules above.
na_before <- colSums(is.na(met_cy[, cyto5]))
n_cells   <- nrow(met_cy) * length(cyto5)

cat("--- Values to impute ---\n")
print(na_before)
cat("Total:", sum(na_before), "of", n_cells,
    sprintf("(%.2f%%)\n\n", 100 * sum(na_before) / n_cells))

if (sum(na_before) > 0) {
  met_cy[cyto5] <- VIM::kNN(met_cy[, cyto5], k = knn_k, imp_var = FALSE)
}

if (any(is.na(met_cy[, cyto5]))) stop("NAs remain after KNN.")
cat("KNN complete (k =", knn_k, ") - no missing cytokine values remain.\n\n")


# =============================================================
# 8. AGE AT ONSET
# =============================================================
met_cy$AgeAtDx3 <- as.numeric(met_cy$AgeAtDx3)

met_cy$Age_Group <- factor(
  ifelse(met_cy$AgeAtDx3 < 50, "Early-onset", "Late-onset"),
  levels = c("Early-onset", "Late-onset")
)

cat("--- Age at onset (before the stage restriction) ---\n")
print(table(met_cy$Age_Group))
cat("\n")


# =============================================================
# 9. RESTRICT TO INVASIVE DISEASE (STAGES I-IV)
# =============================================================
# Patients coded stage 0 (carcinoma in situ) are excluded, as the study
# concerns invasive colorectal cancer.
met_cy$stage_at_dx_new <- as.numeric(met_cy$stage_at_dx_new)

stage0_ids <- character(0)

if (exclude_stage0) {

  cat("--- Tumour stage before the restriction ---\n")
  print(table(met_cy$stage_at_dx_new, useNA = "ifany"))

  stage0_ids <- as.character(met_cy$ColoCare_ID[met_cy$stage_at_dx_new == 0])

  cat("\nExcluding", length(stage0_ids), "patients with stage 0:\n")
  print(stage0_ids)

  met_cy <- met_cy[met_cy$stage_at_dx_new != 0, ]

  write.csv(data.frame(ColoCare_ID = stage0_ids),
            "output/excluded_stage0.csv", row.names = FALSE)

  cat("\nAfter the stage restriction:", nrow(met_cy), "patients\n")
  print(table(met_cy$Age_Group))
  cat("\n")
}


# =============================================================
# 10. FINAL CHECKS
# =============================================================
cat("--- Final integrity checks ---\n")

stopifnot(!any(duplicated(met_cy$ColoCare_ID)))
cat("  Unique patient IDs:            OK\n")

stopifnot(all(sapply(met_cy[, metab_names], is.numeric)))
cat("  All metabolites numeric:       OK\n")

stopifnot(!any(is.na(met_cy[, metab_names])))
cat("  No missing metabolite values:  OK\n")

stopifnot(!any(is.na(met_cy[, cyto5])))
cat("  No missing cytokine values:    OK\n")

stopifnot(!any(is.na(met_cy$Age_Group)))
cat("  Age group defined for all:     OK\n")

stopifnot(all(met_cy$stage_at_dx_new %in% 1:4))
cat("  All stages in I-IV:            OK\n\n")


# =============================================================
# 11. SAVE
# =============================================================
saveRDS(met_cy, "output/met_cy_final.rds")

saveRDS(list(clinical    = clinical_names,
             metabolites = metab_names,
             cytokines   = cyto5),
        "output/block_names.rds")

# Singlets restricted to the final cohort, for the sensitivity analysis
singlet_cohort <- singlet_pairs[singlet_pairs$ColoCare_ID %in% met_cy$ColoCare_ID, ]
saveRDS(singlet_cohort, "output/cytokine_singlet_pairs.rds")

write.csv(qc_summary, "output/cytokine_QC_summary.csv", row.names = FALSE)
write.csv(data.frame(ColoCare_ID = drop_ids),
          "output/excluded_no_usable_cytokines.csv", row.names = FALSE)
write.csv(data.frame(ColoCare_ID = only_metab),
          "output/excluded_no_cytokine_data.csv", row.names = FALSE)

cat("--- Saved ---\n")
cat("  output/met_cy_final.rds    <- THE analysis dataset\n")
cat("  output/block_names.rds     <- column names per block\n")
cat("  output/cytokine_QC_summary.csv\n")
cat("  output/cytokine_truncated_to_ULOD.csv\n")
cat("  output/cytokine_singlet_pairs.rds\n")
cat("  three exclusion lists\n")


# =============================================================
# 12. COHORT-LEVEL COUNTS FOR THE METHODS SECTION
# =============================================================
# The QC table above counts across all assayed patients; these are the
# counts within the final analysis set, which is what the paper reports.
at_llod_half <- sapply(seq_len(nrow(limits)), function(i)
  sum(abs(met_cy[[limits$column[i]]] - log2(limits$LLOD[i] / 2)) < 1e-9))
at_ulod <- sapply(seq_len(nrow(limits)), function(i)
  sum(abs(met_cy[[limits$column[i]]] - log2(limits$ULOD[i])) < 1e-9))

cohort_counts <- data.frame(
  Analyte     = limits$Analyte,
  at_LLOD_half = at_llod_half,
  at_ULOD      = at_ulod
)

cat("\n--- Censored values within the final analysis set ---\n")
print(cohort_counts)
write.csv(cohort_counts, "output/cytokine_censored_in_cohort.csv", row.names = FALSE)


cat("\n#############################################################\n")
cat("# PATIENT FLOW - FOR YOUR METHODS SECTION\n")
cat("#############################################################\n")
cat("Cytokine assay (MSD, Heidelberg baseline):", nrow(conc), "\n")
cat("Metabolomics after LOD processing:        ", nrow(metab), "\n")
cat("  (metabolites retained:", length(metab_names), "of 145)\n")
cat("Matched on ColoCare_ID:                   ", length(in_both), "\n")
cat("Excluded, no usable cytokine data:         -", length(drop_ids), "\n")
cat("Excluded, stage 0 (carcinoma in situ):     -", length(stage0_ids), "\n")
cat("-------------------------------------------------------------\n")
cat("FINAL ANALYSIS SET:                       ", nrow(met_cy), "patients\n")
cat("  Early-onset  (<50 years):               ", sum(met_cy$Age_Group == "Early-onset"), "\n")
cat("  Late-onset  (>=50 years):               ", sum(met_cy$Age_Group == "Late-onset"), "\n")
cat("-------------------------------------------------------------\n")
cat("Metabolites:", length(metab_names), " Cytokines:", length(cyto5), "\n")
cat("Values assigned LLOD/2 (cohort):", sum(at_llod_half), "\n")
cat("Values set to ULOD (cohort):    ", sum(at_ulod), "\n")
cat("Cytokine values KNN-imputed:    ", sum(na_before), "\n")
cat("Singlet measurements (cohort):  ", nrow(singlet_cohort),
    "across", length(unique(singlet_cohort$ColoCare_ID)), "patients\n")
cat("#############################################################\n")
