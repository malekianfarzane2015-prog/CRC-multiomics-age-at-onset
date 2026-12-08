# =============================================================
# 12_supplementary_tables.R
# Project: Multi-omics analysis of colorectal cancer age at onset
#
# Table S1: metabolites selected by LASSO
# Table S2: inflammatory markers, multivariable logistic regression
#
# Saves each as Word (.docx) and Excel (.xlsx).
#
# Run AFTER 09_lasso_metabolites.R and 10_lasso_cytokines.R
# =============================================================

library(dplyr)
library(flextable)
library(officer)

dir.create("output", showWarnings = FALSE)

# Greek letters render reliably in Word
to_greek <- function(x) {
  x <- gsub("SDF1-a", "SDF1-α", x, fixed = TRUE)
  x <- gsub("TNF-a",  "TNF-α",  x, fixed = TRUE)
  x
}


# =============================================================
# TABLE S1: METABOLITES SELECTED BY LASSO
# =============================================================
lasso_met <- read.csv("output/LASSO_selected_metabolites.csv",
                      stringsAsFactors = FALSE)

cat("Metabolites selected:", nrow(lasso_met), "\n")

tabS1 <- lasso_met %>%
  mutate(Abs_Coefficient = abs(Coefficient)) %>%
  arrange(-Abs_Coefficient) %>%
  transmute(
    Metabolite,
    Coefficient         = round(Coefficient, 4),
    `OR per SD`         = round(OR_per_SD, 3),
    Association,
    `Mean (early-onset)` = round(Mean_Early, 3),
    `Mean (late-onset)`  = round(Mean_Late, 3),
    `Observed difference` = round(Observed_difference, 3),
    `Observed higher`    = Observed_higher,
    `Selection stability (%)` = pct_selected
  )

print(tabS1, row.names = FALSE)

ftS1 <- flextable(tabS1) %>%
  theme_booktabs() %>%
  align(align = "center", part = "all") %>%
  align(j = 1, align = "left", part = "all") %>%
  bold(part = "header") %>%
  fontsize(size = 9, part = "all") %>%
  autofit()

ftS1 <- add_footer_lines(ftS1, values = c(
  paste0("LASSO logistic regression with the outcome coded as early-onset (0) ",
         "versus late-onset (1) colorectal cancer. POSITIVE coefficients ",
         "indicate higher levels in late-onset CRC; NEGATIVE coefficients ",
         "indicate higher levels in early-onset CRC."),
  paste0("Coefficients are expressed per standard deviation of the log2-",
         "transformed metabolite concentration and are therefore comparable ",
         "between metabolites. OR per SD = odds ratio of late-onset CRC per ",
         "one standard deviation increase."),
  paste0("Means are log2-transformed concentrations. Observed difference = ",
         "mean (early-onset) − mean (late-onset), i.e. the log2 fold change."),
  paste0("Selection stability is the percentage of 200 stratified bootstrap ",
         "resamples in which the metabolite was selected; higher values ",
         "indicate a more robust selection."),
  paste0("Rows are ordered by absolute coefficient.")
))

ftS1 <- ftS1 %>%
  fontsize(size = 8, part = "footer") %>%
  italic(part = "footer")

save_as_docx("Table S1" = ftS1, path = "output/TableS1_LASSO_metabolites.docx")

if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(tabS1, "output/TableS1_LASSO_metabolites.xlsx",
                       overwrite = TRUE)
}

cat("Saved Table S1\n\n")


# =============================================================
# TABLE S2: INFLAMMATORY MARKERS
# =============================================================
# The LASSO retained no marker at the penalty minimising cross-validated
# deviance, so this table reports the multivariable logistic regression,
# which estimates every marker.
glm_cyt <- read.csv("output/Cytokine_logistic_regression.csv",
                    stringsAsFactors = FALSE)

tabS2 <- glm_cyt %>%
  arrange(p_value) %>%
  transmute(
    Cytokine     = to_greek(Cytokine),
    `Coefficient (per SD)` = round(beta_per_SD, 4),
    `OR per SD`  = round(OR_per_SD, 3),
    `95% CI`     = sprintf("%.2f–%.2f", CI_low, CI_high),
    `p-value`    = ifelse(p_value < 0.001, "<0.001", sprintf("%.3f", p_value)),
    FDR          = ifelse(FDR < 0.001, "<0.001", sprintf("%.3f", FDR)),
    Association
  )

print(tabS2, row.names = FALSE)

ftS2 <- flextable(tabS2) %>%
  theme_booktabs() %>%
  align(align = "center", part = "all") %>%
  align(j = 1, align = "left", part = "all") %>%
  bold(part = "header") %>%
  fontsize(size = 9, part = "all") %>%
  autofit()

ftS2 <- add_footer_lines(ftS2, values = c(
  paste0("Multivariable logistic regression with all five markers entered ",
         "simultaneously, outcome coded as early-onset (0) versus late-onset ",
         "(1) colorectal cancer. POSITIVE coefficients indicate higher levels ",
         "in late-onset CRC."),
  paste0("Values were log2-transformed and standardized; odds ratios are ",
         "therefore expressed per standard deviation increase."),
  paste0("p-values were adjusted for multiple testing across the five markers ",
         "using the Benjamini-Hochberg procedure."),
  paste0("LASSO regularization retained no marker at the penalty minimizing ",
         "cross-validated deviance, consistent with the absence of an overall ",
         "difference in inflammatory profile between age groups ",
         "(PERMANOVA p = 0.55).")
))

ftS2 <- ftS2 %>%
  fontsize(size = 8, part = "footer") %>%
  italic(part = "footer")

save_as_docx("Table S2" = ftS2, path = "output/TableS2_cytokine_regression.docx")

if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(tabS2, "output/TableS2_cytokine_regression.xlsx",
                       overwrite = TRUE)
}

cat("Saved Table S2\n\n")


# =============================================================
# BOTH TABLES IN ONE WORD FILE
# =============================================================
doc <- read_docx() %>%
  body_add_par("Table S1. Metabolite features selected by LASSO regression distinguishing early-onset from late-onset colorectal cancer.",
               style = "Normal") %>%
  body_add_par("") %>%
  body_add_flextable(ftS1) %>%
  body_add_break() %>%
  body_add_par("Table S2. Associations between serum inflammatory markers and age at colorectal cancer onset.",
               style = "Normal") %>%
  body_add_par("") %>%
  body_add_flextable(ftS2)

print(doc, target = "output/Supplementary_Tables.docx")

cat("--- Saved ---\n")
cat("  output/TableS1_LASSO_metabolites.docx / .xlsx\n")
cat("  output/TableS2_cytokine_regression.docx / .xlsx\n")
cat("  output/Supplementary_Tables.docx          <- both tables\n")
