# =============================================================
# 07_metabolite_pca_volcano.R
# Project: Multi-omics analysis of colorectal cancer age at onset
#
#   1. PCA of the metabolome by age at onset, with PERMANOVA
#   2. Volcano plot of metabolite differences (Wilcoxon + BH FDR)
#
# Input:  output/met_cy_log2.rds   (metabolites log2, unscaled)
# Output: figures/ and output/
# =============================================================

library(dplyr)
library(ggplot2)
library(ggrepel)
library(vegan)

set.seed(123)

met_cy <- readRDS("output/met_cy_log2.rds")
blocks <- readRDS("output/block_names.rds")
metab  <- blocks$metabolites

cat("Patients:   ", nrow(met_cy), "\n")
cat("Metabolites:", length(metab), "\n")
print(table(met_cy$Age_Group))
cat("\n")

age_group <- factor(
  ifelse(met_cy$AgeAtDx3 < 50, "<50", "≥50"),
  levels = c("<50", "≥50")
)


# =============================================================
# 1. PCA
# =============================================================
# Autoscaling (z-scores) within the metabolite block, so that metabolites
# contribute comparably irrespective of their concentration range.
metab_scaled <- scale(as.matrix(met_cy[, metab]))

cat("--- Scaling check (should be ~0 and ~1) ---\n")
cat("mean range:", round(range(colMeans(metab_scaled)), 6), "\n")
cat("sd range:  ", round(range(apply(metab_scaled, 2, sd)), 6), "\n\n")

metab_pca <- prcomp(metab_scaled, center = FALSE, scale. = FALSE)

var_exp <- 100 * metab_pca$sdev^2 / sum(metab_pca$sdev^2)

cat("--- Variance explained by the first 10 components (%) ---\n")
print(round(var_exp[1:10], 2))
cat("\n")


# ---- PERMANOVA: does age group explain any of the variation? ----
metab_dist <- dist(metab_scaled, method = "euclidean")

metab_permanova <- adonis2(metab_dist ~ age_group, permutations = 9999)

cat("--- PERMANOVA ---\n")
print(metab_permanova)

perm_p  <- metab_permanova$`Pr(>F)`[1]
perm_R2 <- metab_permanova$R2[1]

# ---- Dispersion test ----
# PERMANOVA can be significant because groups differ in SPREAD rather than
# in LOCATION. This test distinguishes the two, and must be reported.
metab_disp <- betadisper(metab_dist, age_group)
disp_test  <- permutest(metab_disp, permutations = 9999)

cat("\n--- Dispersion test (betadisper) ---\n")
print(disp_test)

disp_p <- disp_test$tab$`Pr(>F)`[1]

cat("\nInterpretation:\n")
if (perm_p < 0.05 && disp_p >= 0.05) {
  cat("  PERMANOVA significant, dispersion not - consistent with a\n")
  cat("  genuine difference in metabolite profile between age groups.\n")
} else if (perm_p < 0.05 && disp_p < 0.05) {
  cat("  BOTH significant - the PERMANOVA result may reflect unequal\n")
  cat("  within-group spread rather than a shift in profile. Report this.\n")
} else {
  cat("  PERMANOVA not significant - no detectable overall difference.\n")
}
cat("\n")


# ---- Plot ----
pca_scores <- data.frame(
  ColoCare_ID = met_cy$ColoCare_ID,
  PC1 = metab_pca$x[, 1],
  PC2 = metab_pca$x[, 2],
  AgeGroup = age_group
)

perm_label <- paste0(
  "PERMANOVA p = ", format.pval(perm_p, digits = 2, eps = 0.001),
  "\nR² = ", sprintf("%.3f", perm_R2)
)

p_pca <- ggplot(pca_scores,
                aes(x = PC1, y = PC2,
                    color = AgeGroup, fill = AgeGroup, shape = AgeGroup)) +

  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +

  geom_point(size = 2.2, alpha = 0.65) +

  stat_ellipse(geom = "polygon", type = "norm", level = 0.95,
               alpha = 0.12, linewidth = 0.8) +

  annotate("text", x = Inf, y = Inf, label = perm_label,
           hjust = 1.1, vjust = 1.4, size = 3.4) +

  scale_color_manual(values = c("<50" = "#66C2A5", "≥50" = "#FDB462")) +
  scale_fill_manual( values = c("<50" = "#66C2A5", "≥50" = "#FDB462")) +
  scale_shape_manual(values = c("<50" = 16, "≥50" = 17)) +

  labs(
    title = "PCA of Metabolomics by Age Group",
    x = paste0("Dim1 (", round(var_exp[1], 1), "%)"),
    y = paste0("Dim2 (", round(var_exp[2], 1), "%)"),
    color = "Age group", fill = "Age group", shape = "Age group"
  ) +

  theme_classic() +
  theme(
    plot.title   = element_text(face = "bold", hjust = 0.5),
    axis.title   = element_text(face = "bold"),
    legend.title = element_text(face = "bold")
  )

ggsave("figures/PCA_metabolites_by_age.png", p_pca,
       width = 7, height = 5.5, dpi = 300)
ggsave("figures/PCA_metabolites_by_age.pdf", p_pca,
       width = 7, height = 5.5)

print(p_pca)


# =============================================================
# 2. DIFFERENTIAL ANALYSIS
# =============================================================
# Wilcoxon rank-sum test per metabolite, on log2 values.
#
# Because the data are log2, the difference in means IS the log2 fold
# change - directly comparable across metabolites, unlike a difference
# of raw concentrations.

group <- factor(
  ifelse(met_cy$AgeAtDx3 < 50, "Early-onset", "Late-onset"),
  levels = c("Early-onset", "Late-onset")
)

results <- lapply(metab, function(m) {

  x  <- met_cy[[m]]
  eo <- x[group == "Early-onset"]
  lo <- x[group == "Late-onset"]

  tt <- wilcox.test(eo, lo, exact = FALSE)

  data.frame(
    Metabolite    = m,
    n_EOCRC       = length(eo),
    n_LOCRC       = length(lo),
    median_EOCRC  = median(eo),
    median_LOCRC  = median(lo),
    log2FC        = mean(eo) - mean(lo),      # log2 fold change
    fold_change   = 2^(mean(eo) - mean(lo)),  # on the original scale
    p_value       = tt$p.value,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

results <- results %>%
  mutate(
    FDR        = p.adjust(p_value, method = "BH"),
    negLog10P  = -log10(p_value),
    negLog10FDR = -log10(FDR),
    Direction_FDR = case_when(
      FDR < 0.05 & log2FC > 0 ~ "Higher in early-onset",
      FDR < 0.05 & log2FC < 0 ~ "Higher in late-onset",
      TRUE                    ~ "Not significant"
    ),
    Label_FDR = ifelse(FDR < 0.05, Metabolite, "")
  ) %>%
  arrange(p_value)

cat("--- Differential metabolites ---\n")
cat("p < 0.05 (unadjusted):", sum(results$p_value < 0.05), "\n")
cat("FDR < 0.05:           ", sum(results$FDR < 0.05), "\n\n")

print(table(results$Direction_FDR))
cat("\n--- Top 20 by p-value ---\n")
print(results %>%
        select(Metabolite, median_EOCRC, median_LOCRC, log2FC,
               fold_change, p_value, FDR) %>%
        head(20), row.names = FALSE)

write.csv(results, "output/Metabolite_Wilcoxon_EOCRC_vs_LOCRC.csv",
          row.names = FALSE)


# =============================================================
# 3. VOLCANO PLOT
# =============================================================
p_volcano <- ggplot(results,
                    aes(x = log2FC, y = negLog10FDR, color = Direction_FDR)) +

  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +

  geom_point(size = 2.6, alpha = 0.75) +

  geom_text_repel(aes(label = Label_FDR),
                  size = 3.0, max.overlaps = Inf,
                  box.padding = 0.4, point.padding = 0.3,
                  segment.color = "grey60", show.legend = FALSE) +

  scale_color_manual(values = c(
    "Higher in early-onset" = "#4F81BD",
    "Higher in late-onset"  = "#D6604D",
    "Not significant"       = "grey75"
  )) +

  labs(
    title    = "Metabolomic differences by age at CRC onset",
    subtitle = "FDR-adjusted Wilcoxon analysis",
    x = expression(log[2]~"fold change (Early-onset / Late-onset)"),
    y = expression(-log[10]("FDR")),
    color = ""
  ) +

  theme_classic(base_size = 13) +
  theme(
    plot.title    = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    legend.position = "top"
  )

ggsave("figures/Volcano_metabolites_by_age.png", p_volcano,
       width = 8, height = 6.5, dpi = 300)
ggsave("figures/Volcano_metabolites_by_age.pdf", p_volcano,
       width = 8, height = 6.5)

print(p_volcano)


# =============================================================
# 4. SUMMARY
# =============================================================
cat("\n--- Saved ---\n")
cat("  figures/PCA_metabolites_by_age.png / .pdf\n")
cat("  figures/Volcano_metabolites_by_age.png / .pdf\n")
cat("  output/Metabolite_Wilcoxon_EOCRC_vs_LOCRC.csv\n\n")

cat("--- For your Results section ---\n")
cat("PERMANOVA: R2 =", sprintf("%.3f", perm_R2),
    ", p =", format.pval(perm_p, digits = 3), "\n")
cat("Dispersion test p =", format.pval(disp_p, digits = 3), "\n")
cat("PC1 explains", sprintf("%.1f%%", var_exp[1]),
    "and PC2", sprintf("%.1f%%", var_exp[2]), "of the variance\n")
cat("Metabolites with FDR < 0.05:", sum(results$FDR < 0.05), "of", length(metab), "\n")
