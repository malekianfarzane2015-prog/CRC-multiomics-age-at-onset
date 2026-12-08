# =============================================================
# 08_cytokine_pca_dotplot.R
# Project: Multi-omics analysis of colorectal cancer age at onset
#
#   1. PCA of the five inflammatory markers by age at onset, with PERMANOVA
#   2. Differential testing (Wilcoxon + BH FDR)
#   3. Dot plot of the difference between age groups
#
# Input:  output/met_cy_log2.rds   (cytokines log2, unscaled)
# =============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(vegan)

set.seed(123)

met_cy <- readRDS("output/met_cy_log2.rds")
blocks <- readRDS("output/block_names.rds")
cyto   <- blocks$cytokines

cat("Patients: ", nrow(met_cy), "\n")
cat("Cytokines:", length(cyto), "-", paste(cyto, collapse = ", "), "\n")
print(table(met_cy$Age_Group))
cat("\n")

# Display names for the figures
nice <- c(IL6 = "IL-6", IL8 = "IL-8", MCP1 = "MCP-1",
          SDF1a = "SDF1-a", TNFa = "TNF-a")

age_group <- factor(
  ifelse(met_cy$AgeAtDx3 < 50, "<50", "≥50"),
  levels = c("<50", "≥50")
)


# =============================================================
# 1. PCA
# =============================================================
cyto_scaled <- scale(as.matrix(met_cy[, cyto]))

cat("--- Scaling check (should be ~0 and ~1) ---\n")
cat("mean range:", round(range(colMeans(cyto_scaled)), 6), "\n")
cat("sd range:  ", round(range(apply(cyto_scaled, 2, sd)), 6), "\n\n")

cyto_pca <- prcomp(cyto_scaled, center = FALSE, scale. = FALSE)
var_exp  <- 100 * cyto_pca$sdev^2 / sum(cyto_pca$sdev^2)

cat("--- Variance explained (%) ---\n")
print(round(var_exp, 2))
cat("\n")

# Loadings: which markers drive each component
cat("--- PCA loadings (PC1 and PC2) ---\n")
print(round(cyto_pca$rotation[, 1:2], 3))
cat("\n")


# ---- PERMANOVA ----
cyto_dist <- dist(cyto_scaled, method = "euclidean")
cyto_permanova <- adonis2(cyto_dist ~ age_group, permutations = 9999)

cat("--- PERMANOVA ---\n")
print(cyto_permanova)

perm_p  <- cyto_permanova$`Pr(>F)`[1]
perm_R2 <- cyto_permanova$R2[1]

# ---- Dispersion test ----
cyto_disp <- betadisper(cyto_dist, age_group)
disp_test <- permutest(cyto_disp, permutations = 9999)

cat("\n--- Dispersion test (betadisper) ---\n")
print(disp_test)
disp_p <- disp_test$tab$`Pr(>F)`[1]

cat("\nInterpretation:\n")
if (perm_p < 0.05 && disp_p >= 0.05) {
  cat("  PERMANOVA significant, dispersion not - consistent with a genuine\n")
  cat("  difference in inflammatory profile between age groups.\n")
} else if (perm_p < 0.05 && disp_p < 0.05) {
  cat("  BOTH significant - the result may reflect unequal within-group\n")
  cat("  spread rather than a shift in profile. Report this.\n")
} else {
  cat("  PERMANOVA not significant - no detectable overall difference in\n")
  cat("  the inflammatory marker profile between age groups.\n")
}
cat("\n")


# ---- Plot ----
pca_scores <- data.frame(
  ColoCare_ID = met_cy$ColoCare_ID,
  PC1 = cyto_pca$x[, 1],
  PC2 = cyto_pca$x[, 2],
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

  geom_point(size = 2.3, alpha = 0.7) +

  stat_ellipse(geom = "polygon", type = "norm", level = 0.95,
               alpha = 0.12, linewidth = 0.8) +

  annotate("text", x = Inf, y = Inf, label = perm_label,
           hjust = 1.1, vjust = 1.5, size = 3.5) +

  scale_color_manual(values = c("<50" = "#66C2A5", "≥50" = "#FDB462")) +
  scale_fill_manual( values = c("<50" = "#66C2A5", "≥50" = "#FDB462")) +
  scale_shape_manual(values = c("<50" = 16, "≥50" = 17)) +

  labs(
    title = "PCA of Cytokines by Age Group",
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

ggsave("figures/PCA_cytokines_by_age.png", p_pca, width = 7, height = 5.5, dpi = 300)
ggsave("figures/PCA_cytokines_by_age.pdf", p_pca, width = 7, height = 5.5)

print(p_pca)


# =============================================================
# 2. DIFFERENTIAL TESTING
# =============================================================
# Only five markers, so every one can be tested and reported with a
# p-value - unlike the original dot plot, which showed differences
# with no indication of whether any of them were distinguishable
# from noise.

group <- factor(
  ifelse(met_cy$AgeAtDx3 < 50, "Early-onset", "Late-onset"),
  levels = c("Early-onset", "Late-onset")
)

cyto_results <- lapply(cyto, function(m) {

  x  <- met_cy[[m]]
  eo <- x[group == "Early-onset"]
  lo <- x[group == "Late-onset"]

  tt <- wilcox.test(eo, lo, exact = FALSE)

  data.frame(
    Cytokine      = nice[[m]],
    column        = m,
    n_EOCRC       = length(eo),
    n_LOCRC       = length(lo),
    median_EOCRC  = median(eo),
    median_LOCRC  = median(lo),
    # Positive = higher in LATE-onset, matching the dot plot orientation
    diff_LO_minus_EO = mean(lo) - mean(eo),
    fold_change_LO_vs_EO = 2^(mean(lo) - mean(eo)),
    p_value       = tt$p.value,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

cyto_results <- cyto_results %>%
  mutate(
    FDR = p.adjust(p_value, method = "BH"),
    Direction = ifelse(diff_LO_minus_EO > 0,
                       "Higher in late-onset", "Higher in early-onset"),
    sig_label = case_when(
      FDR  < 0.05 ~ sprintf("FDR = %.3f", FDR),
      p_value < 0.05 ~ sprintf("p = %.3f", p_value),
      TRUE ~ ""
    )
  ) %>%
  arrange(p_value)

cat("--- Cytokine differences by age at onset ---\n")
print(cyto_results %>%
        select(Cytokine, median_EOCRC, median_LOCRC,
               diff_LO_minus_EO, fold_change_LO_vs_EO, p_value, FDR),
      row.names = FALSE)

cat("\np < 0.05:  ", sum(cyto_results$p_value < 0.05), "of", nrow(cyto_results), "\n")
cat("FDR < 0.05:", sum(cyto_results$FDR < 0.05), "of", nrow(cyto_results), "\n\n")

write.csv(cyto_results, "output/Cytokine_Wilcoxon_EOCRC_vs_LOCRC.csv",
          row.names = FALSE)


# =============================================================
# 3. DOT PLOT
# =============================================================
p_dot <- ggplot(cyto_results,
                aes(x = diff_LO_minus_EO,
                    y = reorder(Cytokine, diff_LO_minus_EO),
                    color = Direction)) +

  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +

  geom_point(size = 4) +

  geom_text(aes(label = sig_label), hjust = -0.25, vjust = -0.9,
            size = 3, show.legend = FALSE) +

  scale_color_manual(values = c(
    "Higher in late-onset"  = "#E69F00",
    "Higher in early-onset" = "#66A61E"
  )) +

  scale_x_continuous(expand = expansion(mult = 0.25)) +

  labs(
    title = "Cytokine changes in late-onset vs early-onset CRC",
    x = expression(log[2]~"difference (Late-onset − Early-onset)"),
    y = "", color = ""
  ) +

  theme_classic(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "right",
    axis.text.y = element_text(color = "black")
  )

ggsave("figures/Cytokine_difference_by_age.png", p_dot,
       width = 8, height = 4.5, dpi = 300)
ggsave("figures/Cytokine_difference_by_age.pdf", p_dot,
       width = 8, height = 4.5)

print(p_dot)


# =============================================================
# 4. BOXPLOTS - the honest view of five markers
# =============================================================
# A dot plot shows only the difference in means. With five markers there
# is room to show the distributions, which is what a reader needs to
# judge whether a difference is meaningful.
long <- met_cy %>%
  select(ColoCare_ID, Age_Group, all_of(cyto)) %>%
  pivot_longer(all_of(cyto), names_to = "column", values_to = "value") %>%
  left_join(cyto_results[, c("column", "Cytokine", "p_value", "FDR")],
            by = "column")

long$Cytokine <- factor(long$Cytokine, levels = nice[cyto])

p_box <- ggplot(long, aes(x = Age_Group, y = value, fill = Age_Group)) +
  geom_boxplot(outlier.size = 0.8, alpha = 0.75, width = 0.6) +
  facet_wrap(~ Cytokine, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = c("Early-onset" = "#66C2A5",
                               "Late-onset"  = "#FDB462")) +
  labs(
    title = "Inflammatory markers by age at CRC onset",
    x = "", y = expression(log[2]~"concentration"), fill = "Age group"
  ) +
  theme_bw(base_size = 12) +
  theme(
    plot.title  = element_text(face = "bold", hjust = 0.5),
    axis.text.x = element_text(angle = 30, hjust = 1),
    strip.background = element_rect(fill = "grey92"),
    legend.position = "none"
  )

ggsave("figures/Cytokine_boxplots_by_age.png", p_box,
       width = 10, height = 4, dpi = 300)
ggsave("figures/Cytokine_boxplots_by_age.pdf", p_box,
       width = 10, height = 4)

print(p_box)


# =============================================================
# 5. SUMMARY
# =============================================================
cat("\n--- Saved ---\n")
cat("  figures/PCA_cytokines_by_age.png / .pdf\n")
cat("  figures/Cytokine_difference_by_age.png / .pdf\n")
cat("  figures/Cytokine_boxplots_by_age.png / .pdf\n")
cat("  output/Cytokine_Wilcoxon_EOCRC_vs_LOCRC.csv\n\n")

cat("--- For your Results section ---\n")
cat("PERMANOVA: R2 =", sprintf("%.3f", perm_R2),
    ", p =", format.pval(perm_p, digits = 3), "\n")
cat("Dispersion test p =", format.pval(disp_p, digits = 3), "\n")
cat("PC1", sprintf("%.1f%%", var_exp[1]),
    "/ PC2", sprintf("%.1f%%", var_exp[2]), "of variance\n")
cat("Markers with p < 0.05:  ", sum(cyto_results$p_value < 0.05), "\n")
cat("Markers with FDR < 0.05:", sum(cyto_results$FDR < 0.05), "\n")
