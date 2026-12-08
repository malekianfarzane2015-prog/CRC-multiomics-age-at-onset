# =============================================================
# 06_transform_metabolites.R
# Project: Multi-omics analysis of colorectal cancer age at onset
#
#   1. Archives the dataset with metabolites on the raw concentration scale
#   2. log2-transforms the metabolites
#   3. Checks the effect of the transformation on skewness
#   4. Saves the analysis-ready dataset (both blocks log2, UNSCALED)
#
# Scaling (z-scores) is applied later, per block, at the point of
# analysis - so this file stays the single source of truth.
# =============================================================

library(ggplot2)

met_cy <- readRDS("output/met_cy_final.rds")
blocks <- readRDS("output/block_names.rds")

metab <- blocks$metabolites
cyto  <- blocks$cytokines

cat("Patients:   ", nrow(met_cy), "\n")
cat("Metabolites:", length(metab), "\n")
cat("Cytokines:  ", length(cyto), "\n\n")


# =============================================================
# 1. ARCHIVE THE RAW-SCALE VERSION
# =============================================================
# Metabolites on the original concentration scale, in case they are
# needed later (e.g. reporting concentrations, or a different transform).
saveRDS(met_cy, "output/met_cy_raw_metabolites.rds")
cat("Archived: output/met_cy_raw_metabolites.rds\n")
cat("  (metabolites on the raw concentration scale)\n\n")


# =============================================================
# 2. CHECK BEFORE TRANSFORMING
# =============================================================
mins <- sapply(met_cy[, metab], min)
maxs <- sapply(met_cy[, metab], max)

cat("--- Concentration ranges across the 142 metabolites ---\n")
cat("Smallest minimum:", signif(min(mins), 4), "\n")
cat("Largest maximum: ", signif(max(maxs), 4), "\n")
cat("Ratio:           ", signif(max(maxs) / min(mins), 4), "-fold\n\n")

if (any(mins <= 0)) {
  cat("!!! Non-positive values found in:\n")
  print(names(mins)[mins <= 0])
  stop("log2 cannot be applied - inspect these metabolites.")
}
cat("All values positive - log2 can be applied.\n\n")

# Skewness before (a quick moment-based estimate, no extra package)
skewness <- function(x) {
  n <- length(x)
  m <- mean(x)
  s <- sd(x)
  sum((x - m)^3) / (n * s^3)
}

skew_before <- sapply(met_cy[, metab], skewness)

cat("--- Skewness BEFORE log2 ---\n")
print(summary(skew_before))
cat("Metabolites with |skew| > 2:", sum(abs(skew_before) > 2), "of", length(metab), "\n\n")


# =============================================================
# 3. log2 TRANSFORM
# =============================================================
met_cy[metab] <- lapply(met_cy[metab], log2)

cat("log2 applied to", length(metab), "metabolites.\n")
cat("Infinite values:",
    sum(sapply(met_cy[, metab], function(x) sum(is.infinite(x)))), "\n")
cat("Missing values: ", sum(is.na(met_cy[, metab])), "\n\n")

skew_after <- sapply(met_cy[, metab], skewness)

cat("--- Skewness AFTER log2 ---\n")
print(summary(skew_after))
cat("Metabolites with |skew| > 2:", sum(abs(skew_after) > 2), "of", length(metab), "\n\n")

improved <- sum(abs(skew_after) < abs(skew_before))
cat("Skewness reduced for", improved, "of", length(metab), "metabolites",
    sprintf("(%.0f%%)\n\n", 100 * improved / length(metab)))


# =============================================================
# 4. WHICH METABOLITES ARE STILL SKEWED?
# =============================================================
# Worth knowing: heavily censored metabolites keep a spike of identical
# values at LOD/2, which no transformation can remove.
skew_table <- data.frame(
  metabolite  = metab,
  skew_before = round(skew_before, 2),
  skew_after  = round(skew_after, 2),
  stringsAsFactors = FALSE
)
skew_table <- skew_table[order(-abs(skew_table$skew_after)), ]
rownames(skew_table) <- NULL

cat("--- Most skewed metabolites after log2 ---\n")
print(head(skew_table, 15))
cat("\n")

write.csv(skew_table, "output/metabolite_skewness.csv", row.names = FALSE)


# =============================================================
# 5. DISTRIBUTION FIGURES (before and after)
# =============================================================
raw <- readRDS("output/met_cy_raw_metabolites.rds")

# Six metabolites spanning the abundance range, for a visual check
pick <- names(sort(sapply(raw[, metab], median)))
pick <- pick[round(seq(1, length(pick), length.out = 6))]

png("figures/metabolite_distributions_before_log2.png",
    width = 1200, height = 800, res = 120)
par(mfrow = c(2, 3))
for (m in pick) hist(raw[[m]], main = m, xlab = "concentration", col = "grey80", breaks = 30)
dev.off()

png("figures/metabolite_distributions_after_log2.png",
    width = 1200, height = 800, res = 120)
par(mfrow = c(2, 3))
for (m in pick) hist(met_cy[[m]], main = m, xlab = "log2 concentration", col = "grey80", breaks = 30)
dev.off()

cat("Saved distribution figures to figures/\n\n")


# =============================================================
# 6. SAVE THE ANALYSIS-READY DATASET
# =============================================================
saveRDS(met_cy, "output/met_cy_log2.rds")

cat("--- Saved ---\n")
cat("  output/met_cy_raw_metabolites.rds  <- metabolites on the raw scale\n")
cat("  output/met_cy_log2.rds             <- ANALYSIS-READY (both blocks log2)\n")
cat("  output/metabolite_skewness.csv\n\n")

cat("--- Final state ---\n")
cat("Patients:    ", nrow(met_cy), "\n")
cat("Metabolites: ", length(metab), "(log2, unscaled)\n")
cat("Cytokines:   ", length(cyto), "(log2, unscaled)\n")
cat("Missing:     ", sum(is.na(met_cy[, c(metab, cyto)])), "\n")
cat("\nBoth omics blocks are now on the same scale.\n")
cat("Apply z-scoring per block at the point of analysis.\n")
