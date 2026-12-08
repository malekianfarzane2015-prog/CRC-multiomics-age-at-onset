# =============================================================
# 10_lasso_cytokines.R
# Project: Multi-omics analysis of colorectal cancer age at onset
#
# Which inflammatory markers distinguish early-onset from
# late-onset CRC?
#
#   PART A: multivariable logistic regression  (primary - with
#           odds ratios, confidence intervals and p-values)
#   PART B: LASSO logistic regression          (for consistency
#           with the metabolite analysis)
#
# NOTE ON METHOD CHOICE
# LASSO is designed for p >> n. With 5 predictors and 279 patients
# there are ~56 patients per predictor, so ordinary logistic
# regression is estimable and far more informative. It is therefore
# the primary analysis here; the LASSO is reported alongside it.
#
# Input: output/met_cy_log2.rds
# =============================================================

library(glmnet)
library(dplyr)
library(ggplot2)

set.seed(123)

met_cy <- readRDS("output/met_cy_log2.rds")
blocks <- readRDS("output/block_names.rds")
cyto   <- blocks$cytokines

nice <- c(IL6 = "IL-6", IL8 = "IL-8", MCP1 = "MCP-1",
          SDF1a = "SDF1-a", TNFa = "TNF-a")

dir.create("figures", showWarnings = FALSE)
dir.create("output",  showWarnings = FALSE)


# -------------------------------------------------------------
# Helper for base-R plot titles (keeps them clear of the
# variable-count axis that glmnet draws along the top)
# -------------------------------------------------------------
plot_with_title <- function(expr, title_text, line = 4) {
  old <- par(mar = c(5, 4.5, 7, 2) + 0.1)
  on.exit(par(old), add = TRUE)
  eval(expr)
  title(main = title_text, line = line, font.main = 2, cex.main = 1.2)
}


# =============================================================
# 1. PREDICTORS AND OUTCOME
# =============================================================
X_raw <- as.matrix(met_cy[, cyto])
storage.mode(X_raw) <- "double"

X_cyt <- scale(X_raw)          # z-scores, so coefficients are per SD

scale_sd     <- attr(X_cyt, "scaled:scale")
scale_center <- attr(X_cyt, "scaled:center")

#   0 = Early-onset CRC (<50 years)
#   1 = Late-onset  CRC (>=50 years)
# POSITIVE coefficient -> higher in LATE-onset
# NEGATIVE coefficient -> higher in EARLY-onset
y_age <- ifelse(met_cy$AgeAtDx3 < 50, 0, 1)

cat("--- Predictors and outcome ---\n")
cat("Cytokines:", ncol(X_cyt), "-", paste(nice[cyto], collapse = ", "), "\n")
cat("Patients: ", nrow(X_cyt), "\n")
cat("Missing:  ", sum(is.na(X_cyt)), "\n\n")

print(table(AgeGroup = ifelse(met_cy$AgeAtDx3 < 50, "Early-onset", "Late-onset"),
            outcome = y_age))

cat("\nPatients per predictor:", round(nrow(X_cyt) / ncol(X_cyt), 1), "\n")
cat("Events per predictor (minority class):",
    round(min(table(y_age)) / ncol(X_cyt), 1), "\n\n")


# =============================================================
# 2. CORRELATION BETWEEN THE MARKERS
# =============================================================
# Strongly correlated predictors make individual coefficients hard
# to interpret, so this is worth seeing before the models.
cor_mat <- cor(X_cyt, method = "spearman")
dimnames(cor_mat) <- list(nice[cyto], nice[cyto])

cat("--- Spearman correlation between markers ---\n")
print(round(cor_mat, 2))

max_cor <- max(abs(cor_mat[upper.tri(cor_mat)]))
cat("\nLargest absolute correlation:", round(max_cor, 2), "\n")
if (max_cor > 0.7) {
  cat("!! Two markers are strongly correlated - individual coefficients\n")
  cat("   in the multivariable model will be hard to separate.\n")
}
cat("\n")

write.csv(round(cor_mat, 3), "output/cytokine_correlation.csv")


# =============================================================
# PART A. MULTIVARIABLE LOGISTIC REGRESSION  (primary)
# =============================================================
model_df <- as.data.frame(X_cyt)
names(model_df) <- cyto
model_df$y <- y_age

fit_glm <- glm(y ~ ., data = model_df, family = binomial())

cat("=============================================================\n")
cat("PART A: Multivariable logistic regression\n")
cat("=============================================================\n")
print(summary(fit_glm))

glm_res <- data.frame(
  Cytokine    = nice[rownames(summary(fit_glm)$coefficients)[-1]],
  column      = rownames(summary(fit_glm)$coefficients)[-1],
  beta_per_SD = summary(fit_glm)$coefficients[-1, "Estimate"],
  SE          = summary(fit_glm)$coefficients[-1, "Std. Error"],
  p_value     = summary(fit_glm)$coefficients[-1, "Pr(>|z|)"],
  stringsAsFactors = FALSE
)

ci <- suppressMessages(confint(fit_glm))[-1, , drop = FALSE]

glm_res <- glm_res %>%
  mutate(
    OR_per_SD = exp(beta_per_SD),
    CI_low    = exp(ci[, 1]),
    CI_high   = exp(ci[, 2]),
    FDR       = p.adjust(p_value, method = "BH"),
    Association = ifelse(beta_per_SD > 0, "Late-onset", "Early-onset")
  ) %>%
  arrange(p_value)

cat("\n--- Adjusted odds ratios (per SD), late-onset vs early-onset ---\n")
print(glm_res %>%
        select(Cytokine, OR_per_SD, CI_low, CI_high, p_value, FDR, Association),
      row.names = FALSE, digits = 3)

write.csv(glm_res, "output/Cytokine_logistic_regression.csv", row.names = FALSE)


# ---- Univariable models, for comparison ----
# An adjusted estimate that differs markedly from the unadjusted one
# indicates confounding between the markers.
uni_res <- lapply(cyto, function(m) {
  f <- glm(y_age ~ X_cyt[, m], family = binomial())
  s <- summary(f)$coefficients[2, ]
  data.frame(
    Cytokine    = nice[[m]],
    column      = m,
    beta_per_SD = s["Estimate"],
    OR_per_SD   = exp(s["Estimate"]),
    p_value     = s["Pr(>|z|)"],
    stringsAsFactors = FALSE
  )
}) %>% bind_rows() %>%
  mutate(FDR = p.adjust(p_value, method = "BH")) %>%
  arrange(p_value)

cat("\n--- Univariable (unadjusted) models ---\n")
print(uni_res %>% select(Cytokine, OR_per_SD, p_value, FDR),
      row.names = FALSE, digits = 3)

write.csv(uni_res, "output/Cytokine_univariable_logistic.csv", row.names = FALSE)


# ---- Forest plot of the adjusted odds ratios ----
glm_res$Cytokine <- factor(glm_res$Cytokine,
                           levels = glm_res$Cytokine[order(glm_res$OR_per_SD)])

p_forest <- ggplot(glm_res, aes(x = OR_per_SD, y = Cytokine, color = Association)) +

  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.2, linewidth = 0.7) +
  geom_point(size = 3.5) +

  scale_x_log10() +

  scale_color_manual(values = c("Early-onset" = "#66B99A",
                                "Late-onset"  = "#F4A641")) +

  labs(
    title    = "Inflammatory markers and age at CRC onset",
    subtitle = "Adjusted odds of late-onset CRC, per SD increase (95% CI)",
    x = "Odds ratio (log scale)", y = "", color = "Higher in"
  ) +

  theme_classic(base_size = 12) +
  theme(
    plot.title    = element_text(face = "bold", hjust = 0.5, margin = margin(b = 6)),
    plot.subtitle = element_text(hjust = 0.5, size = 9, margin = margin(b = 10)),
    axis.text.y   = element_text(color = "black")
  )

ggsave("figures/Cytokine_forest_plot.png", p_forest,
       width = 7, height = 4, dpi = 600)
ggsave("figures/Cytokine_forest_plot.pdf", p_forest, width = 7, height = 4)

print(p_forest)


# =============================================================
# PART B. LASSO  (for consistency with the metabolite analysis)
# =============================================================
cat("\n=============================================================\n")
cat("PART B: LASSO logistic regression\n")
cat("=============================================================\n")

K <- 10
foldid <- numeric(length(y_age))
for (g in unique(y_age)) {
  idx <- which(y_age == g)
  foldid[idx] <- sample(rep(1:K, length.out = length(idx)))
}

cvfit_cyt <- cv.glmnet(
  x = X_cyt, y = y_age,
  family = "binomial", alpha = 1,
  foldid = foldid, standardize = FALSE,
  type.measure = "deviance"
)

cat("lambda.min:", signif(cvfit_cyt$lambda.min, 4),
    " -> ", sum(coef(cvfit_cyt, s = "lambda.min") != 0) - 1, "markers\n")
cat("lambda.1se:", signif(cvfit_cyt$lambda.1se, 4),
    " -> ", sum(coef(cvfit_cyt, s = "lambda.1se") != 0) - 1, "markers\n\n")

cv_plot <- quote(plot(cvfit_cyt))
png("figures/LASSO_cytokines_cross_validation.png",
    width = 2000, height = 1700, res = 250)
plot_with_title(cv_plot, "LASSO cross-validation - Cytokines")
dev.off()
plot_with_title(cv_plot, "LASSO cross-validation - Cytokines")

path_plot <- quote({
  plot(cvfit_cyt$glmnet.fit, xvar = "lambda", label = FALSE)
  abline(v = log(cvfit_cyt$lambda.min), lty = 2)
  abline(v = log(cvfit_cyt$lambda.1se), lty = 3)
})
png("figures/LASSO_cytokines_coefficient_paths.png",
    width = 2000, height = 1700, res = 250)
plot_with_title(path_plot, "LASSO coefficient paths - Cytokines")
dev.off()
plot_with_title(path_plot, "LASSO coefficient paths - Cytokines")


# ---- Cross-validated AUC ----
cvfit_auc <- cv.glmnet(
  x = X_cyt, y = y_age,
  family = "binomial", alpha = 1,
  foldid = foldid, standardize = FALSE,
  type.measure = "auc"
)

auc_min <- cvfit_auc$cvm[cvfit_auc$lambda == cvfit_auc$lambda.min]
se_min  <- cvfit_auc$cvsd[cvfit_auc$lambda == cvfit_auc$lambda.min]

cat("--- Cross-validated AUC ---\n")
cat("At lambda.min:", sprintf("%.3f (SE %.3f)", auc_min, se_min), "\n")
cat("(0.5 = no better than chance)\n")

if (auc_min - 1.96 * se_min < 0.5) {
  cat("!! The confidence interval includes 0.5 - the inflammatory markers\n")
  cat("   do not reliably distinguish the two groups.\n")
}
cat("\n")

png("figures/LASSO_cytokines_AUC.png", width = 2000, height = 1700, res = 250)
plot_with_title(quote(plot(cvfit_auc)), "LASSO cross-validated AUC - Cytokines")
dev.off()


# ---- Selected markers ----
cf <- coef(cvfit_cyt, s = "lambda.min")

coef_cyt_df <- data.frame(
  column      = rownames(cf),
  Coefficient = as.numeric(cf),
  stringsAsFactors = FALSE
) %>%
  filter(column != "(Intercept)", Coefficient != 0) %>%
  mutate(
    Cytokine    = nice[column],
    OR_per_SD   = exp(Coefficient),
    Association = ifelse(Coefficient < 0, "Early-onset", "Late-onset")
  ) %>%
  arrange(Coefficient)

if (nrow(coef_cyt_df) == 0) {

  cat("LASSO selected NO markers at lambda.min.\n")
  cat("That is a result: no inflammatory marker carries enough signal\n")
  cat("to survive penalisation. Report it rather than lowering lambda.\n\n")

} else {

  coef_cyt_df <- coef_cyt_df %>%
    rowwise() %>%
    mutate(
      Mean_Early = mean(met_cy[[column]][met_cy$AgeAtDx3 <  50]),
      Mean_Late  = mean(met_cy[[column]][met_cy$AgeAtDx3 >= 50]),
      Observed_difference = Mean_Early - Mean_Late,
      Observed_higher = ifelse(Observed_difference > 0, "Early-onset", "Late-onset")
    ) %>%
    ungroup() %>%
    mutate(Agreement = Association == Observed_higher)

  cat("--- Markers selected by LASSO ---\n")
  print(coef_cyt_df %>%
          select(Cytokine, Coefficient, OR_per_SD, Association,
                 Observed_higher, Agreement),
        row.names = FALSE, digits = 3)
  cat("\n")

  p_lasso_cyt <- ggplot(coef_cyt_df,
                        aes(x = reorder(Cytokine, Coefficient),
                            y = Coefficient, fill = Association)) +
    geom_col(width = 0.6) +
    geom_hline(yintercept = 0, linewidth = 0.5, color = "black") +
    coord_flip() +
    scale_fill_manual(values = c("Early-onset" = "#66B99A",
                                 "Late-onset"  = "#F4A641")) +
    labs(
      title    = "Selected inflammatory markers (LASSO)",
      subtitle = "Early-onset = 0; Late-onset = 1",
      x = "", y = "LASSO coefficient (per SD)", fill = "Association"
    ) +
    theme_classic(base_size = 12) +
    theme(
      plot.title    = element_text(face = "bold", hjust = 0.5, margin = margin(b = 6)),
      plot.subtitle = element_text(hjust = 0.5, margin = margin(b = 10))
    )

  ggsave("figures/LASSO_selected_cytokines.png", p_lasso_cyt,
         width = 7, height = 4, dpi = 600)
  ggsave("figures/LASSO_selected_cytokines.pdf", p_lasso_cyt,
         width = 7, height = 4)

  print(p_lasso_cyt)

  write.csv(coef_cyt_df, "output/LASSO_selected_cytokines.csv", row.names = FALSE)
}


# =============================================================
# 3. SUMMARY
# =============================================================
cat("=============================================================\n")
cat("SUMMARY\n")
cat("=============================================================\n")
cat("Logistic regression (primary):\n")
cat("  markers with p   < 0.05:", sum(glm_res$p_value < 0.05), "of", nrow(glm_res), "\n")
cat("  markers with FDR < 0.05:", sum(glm_res$FDR < 0.05), "of", nrow(glm_res), "\n")
cat("LASSO:\n")
cat("  markers selected at lambda.min:", nrow(coef_cyt_df), "\n")
cat("  cross-validated AUC:", sprintf("%.3f (SE %.3f)", auc_min, se_min), "\n")
cat("=============================================================\n")

cat("\n--- Saved ---\n")
cat("  figures/Cytokine_forest_plot.png / .pdf        <- primary figure\n")
cat("  figures/LASSO_cytokines_cross_validation.png\n")
cat("  figures/LASSO_cytokines_coefficient_paths.png\n")
cat("  figures/LASSO_cytokines_AUC.png\n")
cat("  output/Cytokine_logistic_regression.csv        <- primary result\n")
cat("  output/Cytokine_univariable_logistic.csv\n")
cat("  output/cytokine_correlation.csv\n")
