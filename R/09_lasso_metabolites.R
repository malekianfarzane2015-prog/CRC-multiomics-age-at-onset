# =============================================================
# 09_lasso_metabolites.R
# Project: Multi-omics analysis of colorectal cancer age at onset
#
# LASSO logistic regression: which metabolites distinguish
# early-onset from late-onset CRC?
#
#   1. Cross-validated LASSO with stratified folds
#   2. Cross-validation and coefficient-path plots
#   3. Selected metabolites with direction
#   4. Model performance (cross-validated AUC)
#   5. Stability selection by bootstrap
#
# SCALING: metabolites are z-scored BEFORE fitting, and glmnet is run
# with standardize = FALSE. Coefficients are then expressed per standard
# deviation and are directly comparable between metabolites, which is
# what the coefficient bar plot invites the reader to do. (With
# standardize = TRUE, glmnet penalises on the standardised scale but
# returns coefficients on the original scale, so a metabolite with a
# small SD receives a large coefficient and bar lengths are not
# comparable.)
#
# Input: output/met_cy_log2.rds
# =============================================================

library(glmnet)
library(dplyr)
library(ggplot2)

set.seed(123)

met_cy <- readRDS("output/met_cy_log2.rds")
blocks <- readRDS("output/block_names.rds")
metab  <- blocks$metabolites

dir.create("figures", showWarnings = FALSE)
dir.create("output",  showWarnings = FALSE)


# -------------------------------------------------------------
# Helper: glmnet plots print the number of selected variables
# along the top axis, which collides with a title passed through
# main =. This draws the plot with a taller top margin and then
# places the title above those numbers.
# -------------------------------------------------------------
plot_with_title <- function(expr, title_text, line = 4) {
  old <- par(mar = c(5, 4.5, 7, 2) + 0.1)   # bottom, left, TOP, right
  on.exit(par(old), add = TRUE)
  eval(expr)
  title(main = title_text, line = line, font.main = 2, cex.main = 1.2)
}


# =============================================================
# 1. PREDICTORS AND OUTCOME
# =============================================================
# Columns are selected BY NAME, never by position.
X_raw <- as.matrix(met_cy[, metab])
storage.mode(X_raw) <- "double"

# ---- z-score the metabolites (autoscaling) ----
X_met <- scale(X_raw)

cat("--- Scaling check (should be ~0 and ~1) ---\n")
cat("mean range:", round(range(colMeans(X_met)), 8), "\n")
cat("sd range:  ", round(range(apply(X_met, 2, sd)), 8), "\n\n")

# Keep the scaling constants: needed to express a coefficient back on
# the log2 concentration scale if a reviewer asks.
scale_center <- attr(X_met, "scaled:center")
scale_sd     <- attr(X_met, "scaled:scale")

if (any(scale_sd == 0)) {
  stop("A metabolite has zero variance and cannot be scaled: ",
       paste(names(scale_sd)[scale_sd == 0], collapse = ", "))
}

# ---- Outcome, defined ONCE ----
#   0 = Early-onset CRC (<50 years)
#   1 = Late-onset  CRC (>=50 years)
# So a POSITIVE coefficient means higher in LATE-onset,
#    a NEGATIVE coefficient means higher in EARLY-onset.
y_age <- ifelse(met_cy$AgeAtDx3 < 50, 0, 1)

cat("--- Predictors and outcome ---\n")
cat("Metabolites:", ncol(X_met), "\n")
cat("Patients:   ", nrow(X_met), "\n")
cat("Missing:    ", sum(is.na(X_met)), "\n\n")

print(table(AgeGroup = ifelse(met_cy$AgeAtDx3 < 50, "Early-onset", "Late-onset"),
            LASSO_outcome = y_age))

cat("\nClass balance:", sum(y_age == 0), "early-onset vs",
    sum(y_age == 1), "late-onset",
    sprintf("(%.1f%% minority)\n\n", 100 * min(table(y_age)) / length(y_age)))


# =============================================================
# 2. STRATIFIED CROSS-VALIDATION FOLDS
# =============================================================
# Stratifying keeps roughly four early-onset patients in each fold.
# Without it, some folds could contain almost none.
K <- 10
foldid <- numeric(length(y_age))

for (g in unique(y_age)) {
  idx <- which(y_age == g)
  foldid[idx] <- sample(rep(1:K, length.out = length(idx)))
}

cat("--- Fold composition ---\n")
print(table(foldid, y_age))
cat("\n")


# =============================================================
# 3. CROSS-VALIDATED LASSO
# =============================================================
# standardize = FALSE because X is already z-scored above.
cvfit_met <- cv.glmnet(
  x = X_met, y = y_age,
  family = "binomial", alpha = 1,
  foldid = foldid, standardize = FALSE,
  type.measure = "deviance"
)

cat("--- Cross-validation ---\n")
cat("lambda.min:", signif(cvfit_met$lambda.min, 4),
    " -> ", sum(coef(cvfit_met, s = "lambda.min") != 0) - 1, "metabolites\n")
cat("lambda.1se:", signif(cvfit_met$lambda.1se, 4),
    " -> ", sum(coef(cvfit_met, s = "lambda.1se") != 0) - 1, "metabolites\n\n")


# ---- Plot: cross-validation curve ----
cv_plot <- quote(plot(cvfit_met))

png("figures/LASSO_metabolites_cross_validation.png",
    width = 2000, height = 1700, res = 250)
plot_with_title(cv_plot, "LASSO cross-validation - Metabolites")
dev.off()

plot_with_title(cv_plot, "LASSO cross-validation - Metabolites")


# ---- Plot: coefficient paths ----
path_plot <- quote({
  plot(cvfit_met$glmnet.fit, xvar = "lambda", label = FALSE)
  abline(v = log(cvfit_met$lambda.min), lty = 2)
  abline(v = log(cvfit_met$lambda.1se), lty = 3)
})

png("figures/LASSO_metabolites_coefficient_paths.png",
    width = 2000, height = 1700, res = 250)
plot_with_title(path_plot, "LASSO coefficient paths - Metabolites")
dev.off()

plot_with_title(path_plot, "LASSO coefficient paths - Metabolites")


# =============================================================
# 4. MODEL PERFORMANCE
# =============================================================
# Does the model predict better than chance? Feature selection is
# only meaningful if it does.
cvfit_auc <- cv.glmnet(
  x = X_met, y = y_age,
  family = "binomial", alpha = 1,
  foldid = foldid, standardize = FALSE,
  type.measure = "auc"
)

auc_min <- cvfit_auc$cvm[cvfit_auc$lambda == cvfit_auc$lambda.min]
auc_1se <- cvfit_auc$cvm[cvfit_auc$lambda == cvfit_auc$lambda.1se]
se_min  <- cvfit_auc$cvsd[cvfit_auc$lambda == cvfit_auc$lambda.min]

cat("--- Cross-validated AUC ---\n")
cat("At lambda.min:", sprintf("%.3f (SE %.3f)", auc_min, se_min), "\n")
cat("At lambda.1se:", sprintf("%.3f", auc_1se), "\n")
cat("(0.5 = no better than chance)\n\n")

if (auc_min - 1.96 * se_min < 0.5) {
  cat("!! The confidence interval includes 0.5. The selected metabolites\n")
  cat("   may not generalise - interpret them with caution and say so.\n\n")
}

auc_plot <- quote(plot(cvfit_auc))

png("figures/LASSO_metabolites_AUC.png", width = 2000, height = 1700, res = 250)
plot_with_title(auc_plot, "LASSO cross-validated AUC - Metabolites")
dev.off()


# =============================================================
# 5. SELECTED METABOLITES
# =============================================================
extract_coefs <- function(fit, s) {
  cf <- coef(fit, s = s)
  data.frame(
    Metabolite  = rownames(cf),
    Coefficient = as.numeric(cf),
    stringsAsFactors = FALSE
  ) %>%
    filter(Metabolite != "(Intercept)", Coefficient != 0) %>%
    arrange(Coefficient)
}

coef_min <- extract_coefs(cvfit_met, "lambda.min")
coef_1se <- extract_coefs(cvfit_met, "lambda.1se")

cat("--- Selected at lambda.min:", nrow(coef_min), "metabolites ---\n")
cat("--- Selected at lambda.1se:", nrow(coef_1se), "metabolites ---\n\n")

# Work with lambda.min, matching the original analysis
coef_met_df <- coef_min %>%
  mutate(
    Association = ifelse(Coefficient < 0, "Early-onset", "Late-onset"),
    # Odds ratio per 1 SD increase in the metabolite
    OR_per_SD = exp(Coefficient)
  )


# ---- Compare the LASSO direction with the observed group means ----
# A useful sanity check: a selected metabolite whose coefficient sign
# disagrees with its raw group difference is being driven by adjustment
# for the other selected metabolites, not by its own association.
coef_met_df <- coef_met_df %>%
  rowwise() %>%
  mutate(
    Mean_Early = mean(met_cy[[Metabolite]][met_cy$AgeAtDx3 <  50]),
    Mean_Late  = mean(met_cy[[Metabolite]][met_cy$AgeAtDx3 >= 50]),
    Observed_difference = Mean_Early - Mean_Late,   # log2 fold change
    Observed_higher = ifelse(Observed_difference > 0, "Early-onset", "Late-onset")
  ) %>%
  ungroup() %>%
  mutate(Agreement = Association == Observed_higher)

cat("--- Selected metabolites ---\n")
print(coef_met_df %>%
        select(Metabolite, Coefficient, OR_per_SD, Association,
               Observed_difference, Observed_higher, Agreement),
      n = 50)

cat("\n--- Direction agreement ---\n")
print(table(coef_met_df$Agreement))

if (any(!coef_met_df$Agreement)) {
  cat("\nNote: metabolites where the LASSO sign disagrees with the raw\n")
  cat("group difference are adjusted effects, conditional on the other\n")
  cat("selected metabolites. Describe them that way, not as simple\n")
  cat("'higher in' statements.\n")
}
cat("\n")


# =============================================================
# 6. STABILITY SELECTION
# =============================================================
# With only 39 early-onset patients, which metabolites are selected can
# change substantially from one resample to the next. This records how
# often each metabolite is chosen across bootstrap resamples.
n_boot <- 200
sel_count <- setNames(integer(length(metab)), metab)

cat("Running", n_boot, "bootstrap resamples for stability selection...\n")

for (b in seq_len(n_boot)) {

  # Stratified bootstrap, preserving the class balance
  idx <- c(sample(which(y_age == 0), replace = TRUE),
           sample(which(y_age == 1), replace = TRUE))

  fit_b <- try(
    glmnet(X_met[idx, ], y_age[idx], family = "binomial",
           alpha = 1, standardize = FALSE,
           lambda = cvfit_met$lambda.min),
    silent = TRUE
  )

  if (inherits(fit_b, "try-error")) next

  cf <- as.numeric(coef(fit_b))[-1]
  sel_count[metab[cf != 0]] <- sel_count[metab[cf != 0]] + 1
}

stability <- data.frame(
  Metabolite = metab,
  n_selected = as.integer(sel_count),
  pct_selected = round(100 * as.integer(sel_count) / n_boot, 1),
  stringsAsFactors = FALSE
) %>% arrange(-pct_selected)

cat("\n--- Stability: selection frequency across", n_boot, "resamples ---\n")
print(head(stability, 20), row.names = FALSE)

coef_met_df <- coef_met_df %>%
  left_join(stability, by = "Metabolite")

cat("\n--- Stability of the metabolites selected in the full data ---\n")
print(coef_met_df %>%
        select(Metabolite, Coefficient, Association, pct_selected) %>%
        arrange(-pct_selected), n = 50)

cat("\nMetabolites selected in >50% of resamples:",
    sum(stability$pct_selected > 50), "\n\n")

write.csv(stability, "output/LASSO_metabolite_stability.csv", row.names = FALSE)


# =============================================================
# 7. COEFFICIENT BAR PLOT
# =============================================================
# Coefficients are per standard deviation, so bar lengths ARE
# comparable between metabolites.
p_lasso_met <- ggplot(coef_met_df,
                      aes(x = reorder(Metabolite, Coefficient),
                          y = Coefficient, fill = Association)) +

  geom_col(width = 0.75) +
  geom_hline(yintercept = 0, linewidth = 0.5, color = "black") +
  coord_flip() +

  scale_fill_manual(values = c("Early-onset" = "#66B99A",
                               "Late-onset"  = "#F4A641")) +

  labs(
    title    = "Selected metabolites (LASSO)",
    subtitle = "Early-onset = 0; Late-onset = 1",
    x = "", y = "LASSO coefficient (per SD)", fill = "Association"
  ) +

  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", hjust = 0.5,
                                 margin = margin(b = 6)),
    plot.subtitle = element_text(hjust = 0.5, margin = margin(b = 10)),
    legend.position = "right"
  )

ggsave("figures/LASSO_selected_metabolites.png", p_lasso_met,
       width = 7, height = 6, dpi = 600)
ggsave("figures/LASSO_selected_metabolites.pdf", p_lasso_met,
       width = 7, height = 6)

print(p_lasso_met)


# ---- Same plot, with selection stability shown ----
p_lasso_stab <- ggplot(coef_met_df,
                       aes(x = reorder(Metabolite, Coefficient),
                           y = Coefficient, fill = pct_selected)) +

  geom_col(width = 0.75) +
  geom_hline(yintercept = 0, linewidth = 0.5, color = "black") +
  coord_flip() +

  scale_fill_gradient(low = "grey85", high = "#2C7FB8",
                      limits = c(0, 100), name = "Selected\nin % of\nresamples") +

  labs(
    title    = "Selected metabolites (LASSO), shaded by stability",
    subtitle = "Darker = selected more consistently across bootstrap resamples",
    x = "", y = "LASSO coefficient (per SD)"
  ) +

  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", hjust = 0.5,
                                 margin = margin(b = 6)),
    plot.subtitle = element_text(hjust = 0.5, size = 9,
                                 margin = margin(b = 10))
  )

ggsave("figures/LASSO_selected_metabolites_stability.png", p_lasso_stab,
       width = 7.5, height = 6, dpi = 600)

print(p_lasso_stab)


# =============================================================
# 8. SAVE
# =============================================================
if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(coef_met_df,
                       "output/LASSO_selected_metabolites.xlsx",
                       overwrite = TRUE)
}
write.csv(coef_met_df, "output/LASSO_selected_metabolites.csv", row.names = FALSE)
write.csv(coef_1se, "output/LASSO_selected_metabolites_lambda1se.csv", row.names = FALSE)

# Scaling constants, in case a coefficient must be returned to the
# log2 concentration scale: beta_log2 = beta_perSD / sd
write.csv(data.frame(Metabolite = names(scale_sd),
                     center = as.numeric(scale_center),
                     sd     = as.numeric(scale_sd)),
          "output/metabolite_scaling_constants.csv", row.names = FALSE)

cat("--- Saved ---\n")
cat("  figures/LASSO_metabolites_cross_validation.png\n")
cat("  figures/LASSO_metabolites_coefficient_paths.png\n")
cat("  figures/LASSO_metabolites_AUC.png\n")
cat("  figures/LASSO_selected_metabolites.png / .pdf\n")
cat("  figures/LASSO_selected_metabolites_stability.png\n")
cat("  output/LASSO_selected_metabolites.csv / .xlsx\n")
cat("  output/LASSO_metabolite_stability.csv\n")
cat("  output/metabolite_scaling_constants.csv\n")

cat("\n--- For your Results section ---\n")
cat("Selected at lambda.min:", nrow(coef_min), "metabolites\n")
cat("Selected at lambda.1se:", nrow(coef_1se), "metabolites\n")
cat("Cross-validated AUC:   ", sprintf("%.3f (SE %.3f)", auc_min, se_min), "\n")
cat("Stable (>50% of resamples):", sum(stability$pct_selected > 50), "metabolites\n")
