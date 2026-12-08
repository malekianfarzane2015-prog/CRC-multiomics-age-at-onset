# ============================================================
# 14_export_mofa_data.R
# Build a single self-contained file for running MOFA elsewhere
#
# Run from the project root.
# It produces: output/mofa_input_met_cyto.rds
# That file is the only input 15_mofa_train.R needs.
# ============================================================

library(dplyr)

set.seed(123)

# ------------------------------------------------------------
# 1. Load the prepared dataset and the block definitions
# ------------------------------------------------------------

# Find a file whether it sits in the project root or in data/
find_rds <- function(fname) {
  hits <- c(file.path("output", fname), file.path("data", fname), fname)
  hits <- hits[file.exists(hits)]
  if (length(hits) == 0) {
    stop("Cannot find ", fname, ".\n",
         "Working directory is: ", getwd(), "\n",
         "The .rds files visible from here are:\n  ",
         paste(list.files(pattern = "\\.rds$", recursive = TRUE),
               collapse = "\n  "))
  }
  cat("Reading:", hits[1], "\n")
  hits[1]
}

met_cy      <- readRDS(find_rds("met_cy_log2.rds"))   # metabolites already log2
block_names <- readRDS(find_rds("block_names.rds"))

met_names  <- block_names$metabolites
cyto_names <- block_names$cytokines

cat("Metabolites listed in block_names:", length(met_names), "\n")
cat("Cytokines listed in block_names  :", length(cyto_names), "\n")

# Hard stop if the names do not all exist - never fall back to indices
missing <- setdiff(c(met_names, cyto_names), names(met_cy))
if (length(missing) > 0) {
  stop("These block columns are not in met_cy_log2.rds:\n  ",
       paste(missing, collapse = "\n  "))
}

cat("All block columns found in the dataset: OK\n")

# ------------------------------------------------------------
# 2. Clinical metadata, with dates decoded properly
#    (Excel serials stored as character -> real Dates)
# ------------------------------------------------------------

excel_date <- function(x) as.Date(as.numeric(x), origin = "1899-12-30")

meta <- met_cy %>%
  transmute(
    ColoCare_ID = as.character(ColoCare_ID),
    AgeAtDx3    = as.numeric(AgeAtDx3),
    Onset       = factor(ifelse(as.numeric(AgeAtDx3) < 50, "Early", "Late"),
                         levels = c("Early", "Late")),
    Stage       = factor(as.numeric(stage_at_dx_new), levels = 1:4,
                         labels = c("Stage I", "Stage II", "Stage III", "Stage IV")),
    Sex         = factor(as.numeric(a_gender), levels = c(1, 2),
                         labels = c("Female", "Male")),
    TumorSite   = factor(as.numeric(rectum), levels = c(0, 1),
                         labels = c("Colon", "Rectum")),
    BMI         = as.numeric(qbl_bmi),
    Center      = as.character(center_id),
    # survival pieces, kept as real Dates so nothing is lost in transit
    VitalStatus    = as.numeric(o_vital_status),
    SurgeryDate    = excel_date(mr_surgery_date),
    DeathDate      = excel_date(o_death_date),
    LastAliveDate  = excel_date(o_lastalivedate)
  )

# Derive OS here, once, correctly - no ifelse() on Dates
meta <- meta %>%
  mutate(
    OS_event    = ifelse(VitalStatus == 1, 1, 0),
    OS_end_date = as.Date(ifelse(OS_event == 1,
                                 as.numeric(DeathDate),
                                 as.numeric(LastAliveDate)),
                          origin = "1970-01-01"),
    OS_days     = as.numeric(OS_end_date - SurgeryDate),
    OS_years    = OS_days / 365.25
  )

stopifnot(!anyDuplicated(meta$ColoCare_ID), !anyNA(meta$ColoCare_ID))

cat("\nPatients:", nrow(meta), "\n")
print(table(meta$Onset))
cat("Deaths:", sum(meta$OS_event, na.rm = TRUE), "\n")
cat("Missing OS_years:", sum(is.na(meta$OS_years)), "\n")
cat("Non-positive OS_years:", sum(meta$OS_years <= 0, na.rm = TRUE), "\n")

# ------------------------------------------------------------
# 3. Cytokines: log2 before scaling, IF not already logged
#
#    Metabolites in met_cy_log2.rds are already log2. Whether
#    script 06 also logged the cytokine columns is detected here
#    rather than assumed: raw concentrations span orders of
#    magnitude and are strongly right-skewed, log2 values do not.
# ------------------------------------------------------------

cyto_in <- as.matrix(met_cy[, cyto_names, drop = FALSE])
storage.mode(cyto_in) <- "double"

cyto_range <- apply(cyto_in, 2, range, na.rm = TRUE)
cyto_skew  <- apply(cyto_in, 2, function(x) {
  x <- x[is.finite(x)]
  mean((x - mean(x))^3) / (mean((x - mean(x))^2))^1.5
})

cat("\nCytokine ranges as stored:\n")
print(round(t(cyto_range), 3))
cat("\nCytokine skewness as stored:\n")
print(round(cyto_skew, 2))

# Raw concentrations: large maxima and heavy right skew.
# Already-log2 values: compact range, skew near zero.
looks_raw <- max(cyto_range[2, ]) > 100 || median(abs(cyto_skew)) > 1.5

if (looks_raw) {
  cat("\n-> Cytokines look RAW. Applying log2.\n")
  if (any(cyto_in <= 0, na.rm = TRUE)) {
    stop("Non-positive cytokine values present - log2 would fail. ",
         "Check the LLOD/2 substitution in script 04.")
  }
  cyto_log2 <- log2(cyto_in)
  CYTO_LOGGED_HERE <- TRUE
} else {
  cat("\n-> Cytokines look ALREADY LOG-TRANSFORMED. Leaving them as they are.\n")
  cyto_log2 <- cyto_in
  CYTO_LOGGED_HERE <- FALSE
}

cat("   (record this for the Methods: log2 applied in script 14 =",
    CYTO_LOGGED_HERE, ")\n")

met_log2 <- as.matrix(met_cy[, met_names, drop = FALSE])
storage.mode(met_log2) <- "double"

if (any(!is.finite(met_log2))) stop("Non-finite values in the metabolite block.")
if (any(!is.finite(cyto_log2))) stop("Non-finite values in the cytokine block.")

# ------------------------------------------------------------
# 4. Autoscale each feature within its own block
#    (same convention as the DIABLO analysis)
# ------------------------------------------------------------

zscale <- function(m) {
  out <- scale(m, center = TRUE, scale = TRUE)
  sds <- attr(out, "scaled:scale")
  if (any(sds == 0 | is.na(sds))) {
    stop("Zero-variance feature(s): ", paste(colnames(m)[sds == 0 | is.na(sds)],
                                             collapse = ", "))
  }
  matrix(as.numeric(out), nrow = nrow(m), dimnames = dimnames(m))
}

met_z  <- zscale(met_log2)
cyto_z <- zscale(cyto_log2)

cat("\nMetabolite block after scaling - mean of means:",
    round(mean(colMeans(met_z)), 6),
    " mean of SDs:", round(mean(apply(met_z, 2, sd)), 6), "\n")
cat("Cytokine block after scaling   - mean of means:",
    round(mean(colMeans(cyto_z)), 6),
    " mean of SDs:", round(mean(apply(cyto_z, 2, sd)), 6), "\n")

# ------------------------------------------------------------
# 5. Orient as FEATURES x SAMPLES, label columns with patient ID
# ------------------------------------------------------------

sample_ids <- meta$ColoCare_ID

X_met  <- t(met_z)
X_cyto <- t(cyto_z)

colnames(X_met)  <- sample_ids
colnames(X_cyto) <- sample_ids

stopifnot(identical(colnames(X_met), colnames(X_cyto)))
stopifnot(identical(colnames(X_met), meta$ColoCare_ID))

cat("\nMetabolite matrix:", nrow(X_met), "features x", ncol(X_met), "samples\n")
cat("Cytokine matrix  :", nrow(X_cyto), "features x", ncol(X_cyto), "samples\n")

# ------------------------------------------------------------
# 6. Bundle everything into ONE file
# ------------------------------------------------------------

mofa_input <- list(
  data = list(
    Metabolites = X_met,
    Cytokines   = X_cyto
  ),
  metadata = meta,
  info = list(
    created       = Sys.time(),
    n_patients    = ncol(X_met),
    n_metabolites = nrow(X_met),
    n_cytokines   = nrow(X_cyto),
    preprocessing = paste(
      "Metabolites: LOD/2 and LLOQ/2 imputed, log2, autoscaled per feature.",
      "Cytokines: QC applied per analyte, LLOD/2 substituted, ULOD truncated,",
      "KNN imputed,",
      if (CYTO_LOGGED_HERE) "log2 applied in script 14," else
        "log2 already applied upstream,",
      "autoscaled per feature.",
      "Matrices are features x samples, columns named by ColoCare_ID."
    ),
    cytokines_logged_in_script_14 = CYTO_LOGGED_HERE,
    r_version     = R.version.string
  )
)

saveRDS(mofa_input, "output/mofa_input_met_cyto.rds")

cat("\n------------------------------------------------------------\n")
cat("Written: output/mofa_input_met_cyto.rds\n")
cat("Size:", round(file.size("output/mofa_input_met_cyto.rds") / 1024, 1), "KB\n")
cat("Carry this ONE file to the other computer.\n")
cat("------------------------------------------------------------\n")
