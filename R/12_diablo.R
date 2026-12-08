# =============================================================
# 13_diablo.R
# Project: Multi-omics analysis of colorectal cancer age at onset
#
#   PART A  DIABLO integration of metabolites and cytokines
#   PART B  Component 1 scores by age group
#   PART C  Selected features
#   PART D  Kaplan-Meier survival by component 1 (stage I-III)
#   PART E  Multivariable Cox regression, continuous AND dichotomised,
#           in one forest plot
#
# Input: output/met_cy_log2.rds
#
# NOTE ON COLUMN TYPES
# The clinical columns were read as text in script 02, so dates arrive
# as Excel serial numbers stored as character strings, and the coded
# variables (stage, sex, site, vital status) arrive as character. Both
# are converted explicitly below. Without that, factor() would silently
# produce all-NA columns and every patient would drop out of the models.
# =============================================================

library(mixOmics)
library(dplyr)
library(tidyr)
library(ggplot2)
library(survival)
library(survminer)
library(broom)

# mixOmics loads MASS, which masks dplyr::select
select <- dplyr::select
filter <- dplyr::filter
rename <- dplyr::rename

set.seed(123)

met_cy <- readRDS("output/met_cy_log2.rds")
blocks <- readRDS("output/block_names.rds")

dir.create("figures", showWarnings = FALSE)
dir.create("output",  showWarnings = FALSE)

cat("Patients:", nrow(met_cy), "\n")
print(table(met_cy$Age_Group))
cat("\n")


# =============================================================
# PART A. DIABLO
# =============================================================
Y_diablo <- factor(
  ifelse(met_cy$AgeAtDx3 < 50, "Early", "Late"),
  levels = c("Early", "Late")
)

# Columns selected BY NAME
X_met  <- as.matrix(met_cy[, blocks$metabolites])
X_cyto <- as.matrix(met_cy[, blocks$cytokines])
storage.mode(X_met)  <- "double"
storage.mode(X_cyto) <- "double"

cat("Metabolite block:", dim(X_met), "\n")
cat("Cytokine block:  ", dim(X_cyto), "\n")
cat("Missing values:  ", sum(is.na(X_met)) + sum(is.na(X_cyto)), "\n\n")

data_diablo <- list(Metabolites = X_met, Cytokines = X_cyto)

# Design matrix: 0.1 favours discrimination over block correlation
design_diablo <- matrix(0.1, nrow = 2, ncol = 2,
                        dimnames = list(names(data_diablo),
                                        names(data_diablo)))
diag(design_diablo) <- 0

cat("--- Design matrix ---\n")
print(design_diablo)
cat("\n")


# ---- Tune the number of features per block ----
# The slow step: 10-fold cross-validation, 10 repeats.
test_keepX <- list(
  Metabolites = c(5, 10, 15, 20, 25, 30, 40),
  Cytokines   = c(1, 2, 3, 4, 5)
)

cat("Tuning DIABLO (this takes several minutes)...\n")

tune_diablo <- tune.block.splsda(
  X = data_diablo, Y = Y_diablo,
  ncomp = 2, test.keepX = test_keepX,
  design = design_diablo,
  validation = "Mfold", folds = 10, nrepeat = 10,
  dist = "centroids.dist", measure = "BER",
  progressBar = TRUE
)

optimal_keepX <- tune_diablo$choice.keepX

cat("\n--- Features retained per component ---\n")
print(optimal_keepX)
cat("\n")


# ---- Final model ----
diablo_final <- block.splsda(
  X = data_diablo, Y = Y_diablo,
  ncomp = 2, keepX = optimal_keepX,
  design = design_diablo, scale = TRUE
)

saveRDS(diablo_final, "output/diablo_final.rds")


# ---- Sample plot ----
png("figures/DIABLO_sample_plot.png", width = 2200, height = 1300, res = 300)
plotIndiv(diablo_final, comp = c(1, 2), group = Y_diablo,
          ind.names = FALSE, ellipse = TRUE, legend = TRUE,
          title = "DIABLO sample plot")
dev.off()

plotIndiv(diablo_final, comp = c(1, 2), group = Y_diablo,
          ind.names = FALSE, ellipse = TRUE, legend = TRUE,
          title = "DIABLO sample plot")


# =============================================================
# PART B. COMPONENT 1 SCORES BY AGE GROUP
# =============================================================
diablo_scores <- data.frame(
  ColoCare_ID = as.character(met_cy$ColoCare_ID),
  AgeGroup    = Y_diablo,
  Cytokines   = diablo_final$variates$Cytokines[, 1],
  Metabolites = diablo_final$variates$Metabolites[, 1],
  stringsAsFactors = FALSE
)

scores_long <- diablo_scores %>%
  pivot_longer(c(Cytokines, Metabolites),
               names_to = "Block", values_to = "Component1")

score_pvalues <- scores_long %>%
  group_by(Block) %>%
  summarise(
    p_value = wilcox.test(Component1 ~ AgeGroup, exact = FALSE)$p.value,
    y_position = max(Component1) + 0.10 * diff(range(Component1)),
    .groups = "drop"
  ) %>%
  mutate(p_label = ifelse(p_value < 0.001, "p < 0.001",
                          paste0("p = ", signif(p_value, 3))))

cat("--- Component 1 scores, Early vs Late ---\n")
print(as.data.frame(score_pvalues[, c("Block", "p_value")]), row.names = FALSE)
cat("\n")

p_scores <- ggplot(scores_long, aes(x = AgeGroup, y = Component1, fill = AgeGroup)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.8, linewidth = 0.7) +
  geom_jitter(width = 0.12, size = 1.4, alpha = 0.55) +
  facet_wrap(~ Block, scales = "free_y") +
  geom_text(data = score_pvalues,
            aes(x = 1.5, y = y_position, label = p_label),
            inherit.aes = FALSE, size = 4.2) +
  scale_fill_manual(values = c("Early" = "#66B99A", "Late" = "#F4A641")) +
  labs(title = "DIABLO component 1 scores by age at onset",
       x = "", y = "Component 1 score") +
  theme_classic(base_size = 13) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5, size = 16),
        strip.text = element_text(size = 13, face = "bold"),
        axis.title.y = element_text(face = "bold"))

ggsave("figures/DIABLO_component1_scores.png", p_scores,
       width = 7, height = 5.5, dpi = 600)
ggsave("figures/DIABLO_component1_scores.pdf", p_scores,
       width = 7, height = 5.5, device = cairo_pdf)

print(p_scores)


# =============================================================
# PART C. SELECTED FEATURES
# =============================================================
get_selected <- function(block_name, label) {
  ld <- diablo_final$loadings[[block_name]][, 1]
  data.frame(Feature = names(ld), Loading = as.numeric(ld),
             stringsAsFactors = FALSE) %>%
    filter(Loading != 0) %>%
    mutate(Block = label,
           Association = ifelse(Loading < 0, "Early-onset", "Late-onset"))
}

features <- bind_rows(
  get_selected("Metabolites", "Metabolite"),
  get_selected("Cytokines",   "Cytokine")
) %>%
  mutate(Feature_label = ifelse(Block == "Cytokine",
                                paste0(Feature, " [Cytokine]"), Feature),
         Absolute_Loading = abs(Loading)) %>%
  arrange(Loading)

cat("--- Features selected on component 1 ---\n")
print(as.data.frame(features[, c("Feature", "Block", "Loading", "Association")]),
      row.names = FALSE)
cat("\n")

p_features <- ggplot(features,
                     aes(x = reorder(Feature_label, Loading),
                         y = Loading, fill = Association)) +
  geom_col(width = 0.70) +
  geom_hline(yintercept = 0, color = "black", linewidth = 0.5) +
  coord_flip() +
  scale_fill_manual(values = c("Early-onset" = "#66B99A",
                               "Late-onset"  = "#F4A641")) +
  labs(title = "Selected features (DIABLO)", x = "",
       y = "Loading coefficient", fill = "") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
        axis.text.y = element_text(size = 9))

ggsave("figures/DIABLO_selected_features.png", p_features,
       width = 7.5, height = 6, dpi = 600)
ggsave("figures/DIABLO_selected_features.pdf", p_features,
       width = 7.5, height = 6, device = cairo_pdf)

print(p_features)


# =============================================================
# PART D. SURVIVAL DATA
# =============================================================
# Excel stores dates as the number of days since 1899-12-30, and the
# clinical columns were read as text, so they arrive as character
# strings of those serial numbers.
excel_date <- function(x) as.Date(as.numeric(x), origin = "1899-12-30")

surv_data <- met_cy %>%
  mutate(ColoCare_ID = as.character(ColoCare_ID)) %>%
  left_join(diablo_scores[, c("ColoCare_ID", "Cytokines", "Metabolites")],
            by = "ColoCare_ID") %>%
  rename(Cytokine_C1 = Cytokines, Metabolite_C1 = Metabolites) %>%
  mutate(
    surgery_date = excel_date(mr_surgery_date),
    death_date   = excel_date(o_death_date),
    alive_date   = excel_date(o_lastalivedate),

    OS_event = ifelse(as.numeric(o_vital_status) == 1, 1, 0),
    end_date = dplyr::if_else(OS_event == 1, death_date, alive_date),
    OS_days  = as.numeric(end_date - surgery_date),
    OS_years = OS_days / 365.25,

    Stage = factor(as.numeric(stage_at_dx_new), levels = 1:4,
                   labels = c("Stage I", "Stage II", "Stage III", "Stage IV")),
    Sex = factor(as.numeric(a_gender), levels = c(1, 2),
                 labels = c("Female", "Male")),
    TumorSite = factor(as.numeric(rectum), levels = c(0, 1),
                       labels = c("Colon", "Rectum"))
  )

# ---- Date conversion checks ----
cat("--- Date ranges (surgery dates should be plausible, ~2010-2020) ---\n")
cat("Surgery:    "); print(range(surv_data$surgery_date, na.rm = TRUE))
cat("Death:      "); print(range(surv_data$death_date,   na.rm = TRUE))
cat("Last alive: "); print(range(surv_data$alive_date,   na.rm = TRUE))
cat("\n")

# ---- Factor conversion checks: none should be all-NA ----
cat("--- Clinical variables after conversion ---\n")
print(table(surv_data$Stage,     useNA = "ifany"))
print(table(surv_data$Sex,       useNA = "ifany"))
print(table(surv_data$TumorSite, useNA = "ifany"))
print(table(surv_data$OS_event,  useNA = "ifany"))
cat("\n")

stopifnot(!all(is.na(surv_data$Stage)))
stopifnot(!all(is.na(surv_data$Sex)))
stopifnot(!all(is.na(surv_data$TumorSite)))

cat("--- Survival time ---\n")
print(summary(surv_data$OS_years))
cat("Missing OS_years:", sum(is.na(surv_data$OS_years)), "\n")
cat("OS_years <= 0:   ", sum(surv_data$OS_years <= 0, na.rm = TRUE), "\n\n")

surv_data <- surv_data %>%
  filter(!is.na(OS_years), !is.na(OS_event), OS_years > 0,
         !is.na(Cytokine_C1), !is.na(Metabolite_C1))

cat("Patients with usable survival data:", nrow(surv_data), "\n")
print(table(surv_data$Stage))
cat("\n")


# ---- Stage I-III cohort ----
km_data <- surv_data %>%
  filter(Stage %in% c("Stage I", "Stage II", "Stage III")) %>%
  droplevels()

km_data <- km_data %>%
  mutate(
    Cytokine_Group = factor(ifelse(Cytokine_C1 > median(Cytokine_C1),
                                   "High", "Low"), levels = c("Low", "High")),
    Metabolite_Group = factor(ifelse(Metabolite_C1 > median(Metabolite_C1),
                                     "High", "Low"), levels = c("Low", "High"))
  )

cat("--- Stage I-III cohort ---\n")
cat("n =", nrow(km_data), " events =", sum(km_data$OS_event), "\n")
print(table(km_data$Cytokine_Group))
cat("\n")


# ---- Kaplan-Meier ----
make_km <- function(fit, title) {
  ggsurvplot(
    fit, data = km_data,
    risk.table = TRUE, risk.table.height = 0.23,
    pval = TRUE, pval.method = TRUE, conf.int = FALSE,
    censor = TRUE, censor.shape = 124, censor.size = 3,
    palette = c("#66B99A", "#F4A641"),
    legend.title = "Component 1", legend.labs = c("Low", "High"),
    xlab = "Time (years)", ylab = "Overall survival probability",
    title = title, break.time.by = 1,
    ggtheme = theme_classic(base_size = 12)
  )
}

fit_cyto <- survfit(Surv(OS_years, OS_event) ~ Cytokine_Group, data = km_data)
fit_met  <- survfit(Surv(OS_years, OS_event) ~ Metabolite_Group, data = km_data)

km_cyto <- make_km(fit_cyto, "Overall survival by DIABLO cytokine component 1")
km_met  <- make_km(fit_met,  "Overall survival by DIABLO metabolite component 1")

png("figures/KM_cytokine_component1.png", width = 2000, height = 1800, res = 250)
print(km_cyto); dev.off()

png("figures/KM_metabolite_component1.png", width = 2000, height = 1800, res = 250)
print(km_met); dev.off()

print(km_cyto)
print(km_met)

cat("--- Log-rank tests ---\n")
print(survdiff(Surv(OS_years, OS_event) ~ Cytokine_Group, data = km_data))
print(survdiff(Surv(OS_years, OS_event) ~ Metabolite_Group, data = km_data))
cat("\n")


# =============================================================
# PART E. COX REGRESSION - CONTINUOUS AND DICHOTOMISED
# =============================================================
# A continuous score and its own median split carry the same
# information and cannot enter one model, so two models are fitted
# and shown together in a single forest plot.

fit_cox_models <- function(d, label) {

  d <- d %>%
    mutate(
      Cytokine_C1_z   = as.numeric(scale(Cytokine_C1)),
      Metabolite_C1_z = as.numeric(scale(Metabolite_C1)),
      Cytokine_Group = factor(ifelse(Cytokine_C1 > median(Cytokine_C1),
                                     "High", "Low"), levels = c("Low", "High")),
      Metabolite_Group = factor(ifelse(Metabolite_C1 > median(Metabolite_C1),
                                       "High", "Low"), levels = c("Low", "High"))
    ) %>%
    droplevels()

  m_cont <- coxph(Surv(OS_years, OS_event) ~ Cytokine_C1_z + Metabolite_C1_z +
                    Stage + TumorSite + Sex, data = d)

  m_cat  <- coxph(Surv(OS_years, OS_event) ~ Cytokine_Group + Metabolite_Group +
                    Stage + TumorSite + Sex, data = d)

  cat("\n=== ", label, " ===\n", sep = "")
  cat("n =", nrow(d), " events =", sum(d$OS_event), "\n\n")
  cat("--- Continuous (per SD) ---\n"); print(summary(m_cont))
  cat("\n--- Dichotomised (High vs Low) ---\n"); print(summary(m_cat))

  cat("\n--- Proportional hazards assumption (continuous model) ---\n")
  print(cox.zph(m_cont))

  list(cont = m_cont, cat = m_cat, data = d)
}

tidy_cox <- function(model, parameterisation) {
  broom::tidy(model, exponentiate = TRUE, conf.int = TRUE) %>%
    mutate(
      Parameterisation = parameterisation,
      Variable = recode(term,
        "Cytokine_C1_z"        = "Cytokine component 1",
        "Metabolite_C1_z"      = "Metabolite component 1",
        "Cytokine_GroupHigh"   = "Cytokine component 1",
        "Metabolite_GroupHigh" = "Metabolite component 1",
        "StageStage II"        = "Stage II",
        "StageStage III"       = "Stage III",
        "StageStage IV"        = "Stage IV",
        "TumorSiteRectum"      = "Tumour site",
        "SexMale"              = "Sex"),
      Comparison = recode(term,
        "Cytokine_C1_z"        = "per 1-SD increase",
        "Metabolite_C1_z"      = "per 1-SD increase",
        "Cytokine_GroupHigh"   = "High vs low",
        "Metabolite_GroupHigh" = "High vs low",
        "StageStage II"        = "vs Stage I",
        "StageStage III"       = "vs Stage I",
        "StageStage IV"        = "vs Stage I",
        "TumorSiteRectum"      = "Rectum vs colon",
        "SexMale"              = "Male vs female"),
      HR_CI = sprintf("%.2f (%.2f-%.2f)", estimate, conf.low, conf.high),
      P_value = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
    )
}

res_all <- fit_cox_models(surv_data, "Stage I-IV")
res_no4 <- fit_cox_models(km_data,   "Stage I-III")


# ---- Combine both parameterisations ----
combine_for_forest <- function(res) {
  comp_cont <- tidy_cox(res$cont, "Continuous") %>%
    filter(grepl("component", Variable))
  comp_cat  <- tidy_cox(res$cat, "Dichotomised") %>%
    filter(grepl("component", Variable))
  covars    <- tidy_cox(res$cont, "Continuous") %>%
    filter(!grepl("component", Variable))

  bind_rows(comp_cont, comp_cat, covars)
}

forest_all <- combine_for_forest(res_all)
forest_no4 <- combine_for_forest(res_no4)

cat("\n--- Stage I-IV, combined ---\n")
print(as.data.frame(forest_all[, c("Parameterisation", "Variable",
                                   "Comparison", "HR_CI", "P_value")]),
      row.names = FALSE)

cat("\n--- Stage I-III, combined ---\n")
print(as.data.frame(forest_no4[, c("Parameterisation", "Variable",
                                   "Comparison", "HR_CI", "P_value")]),
      row.names = FALSE)


# ---- Forest plot ----
make_forest <- function(df, title) {

  df <- df %>%
    mutate(
      label = paste0(Variable, " (", Comparison, ")"),
      panel = case_when(
        grepl("component", Variable) & Parameterisation == "Continuous"
          ~ "DIABLO scores:\ncontinuous",
        grepl("component", Variable) & Parameterisation == "Dichotomised"
          ~ "DIABLO scores:\nmedian split",
        TRUE ~ "Clinical\ncovariates"
      )
    )

  df$panel <- factor(df$panel, levels = c("DIABLO scores:\ncontinuous",
                                          "DIABLO scores:\nmedian split",
                                          "Clinical\ncovariates"))
  df$label <- factor(df$label, levels = rev(df$label))

  ggplot(df, aes(x = estimate, y = label)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
    geom_errorbarh(aes(xmin = conf.low, xmax = conf.high),
                   height = 0.2, linewidth = 0.7) +
    geom_point(size = 3, shape = 15) +
    geom_text(aes(x = Inf, label = paste0(HR_CI, "   p = ", P_value)),
              hjust = 1.02, size = 3) +
    facet_grid(panel ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_log10() +
    coord_cartesian(clip = "off") +
    labs(title = title, x = "Hazard ratio (log scale)", y = "") +
    theme_classic(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, margin = margin(b = 10)),
      strip.placement = "outside",
      strip.background = element_rect(fill = "grey93", color = NA),
      strip.text.y.left = element_text(angle = 0, face = "bold", size = 8),
      axis.text.y = element_text(color = "black"),
      plot.margin = margin(10, 95, 10, 10)
    )
}

p_forest_all <- make_forest(forest_all, "Multivariable Cox regression, stage I-IV")
p_forest_no4 <- make_forest(forest_no4, "Multivariable Cox regression, stage I-III")

ggsave("figures/Cox_forest_StageI-IV.png", p_forest_all,
       width = 10, height = 6, dpi = 600)
ggsave("figures/Cox_forest_StageI-III.png", p_forest_no4,
       width = 10, height = 6, dpi = 600)
ggsave("figures/Cox_forest_StageI-IV.pdf", p_forest_all,
       width = 10, height = 6, device = cairo_pdf)
ggsave("figures/Cox_forest_StageI-III.pdf", p_forest_no4,
       width = 10, height = 6, device = cairo_pdf)

print(p_forest_all)
print(p_forest_no4)


# =============================================================
# SAVE
# =============================================================
export <- function(df) {
  as.data.frame(df[, c("Parameterisation", "Variable", "Comparison",
                       "estimate", "conf.low", "conf.high",
                       "HR_CI", "P_value")]) %>%
    rename(HR = estimate, CI_low = conf.low, CI_high = conf.high)
}

if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(
    list("DIABLO_features"   = as.data.frame(
           features[, c("Feature", "Block", "Loading",
                        "Association", "Absolute_Loading")]),
         "Component1_scores" = diablo_scores,
         "Score_tests"       = as.data.frame(score_pvalues[, c("Block", "p_value")]),
         "Cox_StageI-IV"     = export(forest_all),
         "Cox_StageI-III"    = export(forest_no4)),
    file = "output/DIABLO_analysis.xlsx", overwrite = TRUE)
}

cat("\n--- Saved ---\n")
cat("  figures/DIABLO_sample_plot.png\n")
cat("  figures/DIABLO_component1_scores.png / .pdf\n")
cat("  figures/DIABLO_selected_features.png / .pdf\n")
cat("  figures/KM_cytokine_component1.png\n")
cat("  figures/KM_metabolite_component1.png\n")
cat("  figures/Cox_forest_StageI-IV.png / .pdf\n")
cat("  figures/Cox_forest_StageI-III.png / .pdf\n")
cat("  output/DIABLO_analysis.xlsx\n")
cat("  output/diablo_final.rds\n")
