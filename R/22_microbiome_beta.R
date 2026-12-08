# ============================================================
# 27_beta_diversity.R
# Beta diversity by age at onset: PCoA with PERMANOVA.
#
# Bray-Curtis on relative abundances and Aitchison distance on
# centred log-ratios are both produced. Bray-Curtis is the
# convention in the microbiome literature; Aitchison is the
# compositionally correct choice. Reporting both costs nothing.
#
# Input: output/microbiome_prepared.rds, output/genus_counts_all.rds
# ============================================================

library(dplyr); library(tidyr); library(ggplot2); library(vegan)
select <- dplyr::select; filter <- dplyr::filter

set.seed(123)
dir.create("figures", showWarnings = FALSE)
dir.create("output",  showWarnings = FALSE)

COL_EARLY <- "#66B99A"; COL_LATE <- "#F4A641"
N_PERM    <- 9999
PREV      <- 0.10
PSEUDO    <- 0.5

# Show the dispersion test on the figure. PERMANOVA cannot
# distinguish a location shift from a dispersion difference when
# groups are unbalanced, so the two belong together.
SHOW_DISPERSION <- TRUE

# Prevalence rule: keep a genus reaching PREV in EITHER group
GROUPWISE_PREVALENCE <- TRUE

# ============================================================
# 1. Data
# ============================================================

micro  <- readRDS("output/microbiome_prepared.rds")
meta   <- micro$meta
gc_all <- readRDS("output/genus_counts_all.rds")

counts <- gc_all[as.character(meta$ColoCare_ID), , drop = FALSE]
stopifnot(identical(rownames(counts), as.character(meta$ColoCare_ID)))

meta$Onset <- factor(ifelse(as.numeric(meta$AgeAtDx3) < 50, "Early", "Late"),
                     levels = c("Early", "Late"))

prev_grp <- sapply(levels(meta$Onset), function(g)
  colMeans(counts[meta$Onset == g, , drop = FALSE] > 0))

keep <- if (GROUPWISE_PREVALENCE) {
  apply(prev_grp, 1, max) >= PREV
} else {
  colMeans(counts > 0) >= PREV
}
keep <- keep & colSums(counts) > 0

cm   <- counts[, keep, drop = FALSE]
rel  <- sweep(cm, 1, rowSums(cm), "/")
logc <- log(cm + PSEUDO)
clr  <- sweep(logc, 1, rowMeans(logc), "-")

cat("Patients:", nrow(cm), "  Genera:", ncol(cm), "\n")
print(table(meta$Onset))
stopifnot(all(abs(rowSums(rel) - 1) < 1e-8), all(is.finite(clr)))

# ============================================================
# 2. PERMANOVA and dispersion
# ============================================================

analyse <- function(dm, label) {
  ad <- adonis2(dm ~ Onset, data = meta, permutations = N_PERM)
  bd <- betadisper(dm, meta$Onset)
  pt <- permutest(bd, permutations = N_PERM)

  cat("\n================ ", label, " ================\n", sep = "")
  print(ad)
  cat("\n--- Homogeneity of dispersion ---\n")
  print(pt)
  cat("Mean distance to centroid:\n")
  print(round(tapply(bd$distances, meta$Onset, mean), 3))

  list(R2 = ad$R2[1], F = ad$F[1],
       p_permanova = ad$`Pr(>F)`[1],
       p_dispersion = pt$tab$`Pr(>F)`[1],
       label = label)
}

d_bray  <- vegdist(rel, method = "bray")
d_aitch <- dist(clr, method = "euclidean")

res_bray  <- analyse(d_bray,  "Bray-Curtis")
res_aitch <- analyse(d_aitch, "Aitchison")

# ============================================================
# 3. PCoA figure
# ============================================================

pcoa_plot <- function(dm, res, title_text) {

  pc <- cmdscale(dm, k = 2, eig = TRUE)
  ev <- 100 * pc$eig[1:2] / sum(pc$eig[pc$eig > 0])

  df <- data.frame(PCo1 = pc$points[, 1], PCo2 = pc$points[, 2],
                   Onset = meta$Onset)

  ann <- sprintf("PERMANOVA p = %.3f\nR² = %.3f",
                 res$p_permanova, res$R2)
  if (SHOW_DISPERSION)
    ann <- paste0(ann, sprintf("\nDispersion p = %.3f", res$p_dispersion))

  ggplot(df, aes(PCo1, PCo2, colour = Onset, fill = Onset)) +
    geom_vline(xintercept = 0, linetype = "dashed",
               colour = "grey75", linewidth = 0.4) +
    geom_hline(yintercept = 0, linetype = "dashed",
               colour = "grey75", linewidth = 0.4) +
    stat_ellipse(geom = "polygon", level = 0.95,
                 alpha = 0.12, linewidth = 0.6) +
    geom_point(size = 2.2, alpha = 0.9) +
    annotate("text", x = Inf, y = Inf, label = ann,
             hjust = 1.05, vjust = 1.25, size = 3.1, lineheight = 1.05) +
    scale_colour_manual(values = c(Early = COL_EARLY, Late = COL_LATE),
                        name = "Age group") +
    scale_fill_manual(values = c(Early = COL_EARLY, Late = COL_LATE),
                      name = "Age group") +
    labs(title = title_text,
         x = sprintf("PCoA1 (%.1f%%)", ev[1]),
         y = sprintf("PCoA2 (%.1f%%)", ev[2])) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey94", linewidth = 0.3),
          plot.title = element_text(face = "bold", hjust = 0.5, size = 11),
          legend.position = "right",
          legend.title = element_text(face = "bold", size = 9),
          legend.key = element_blank())
}

p_bray  <- pcoa_plot(d_bray,  res_bray,
                     "Microbiome beta diversity by age at onset")
p_aitch <- pcoa_plot(d_aitch, res_aitch,
                     "Microbiome beta diversity by age at onset")

ggsave("figures/Micro_beta_bray.png",  p_bray,  width = 6, height = 5, dpi = 600)
ggsave("figures/Micro_beta_bray.pdf",  p_bray,  width = 6, height = 5)
ggsave("figures/Micro_beta_aitchison.png", p_aitch, width = 6, height = 5, dpi = 600)
ggsave("figures/Micro_beta_aitchison.pdf", p_aitch, width = 6, height = 5)

if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  both <- (p_bray + labs(title = "Bray-Curtis")) |
          (p_aitch + labs(title = "Aitchison"))
  both <- both + plot_annotation(
    title = "Microbiome beta diversity by age at onset",
    theme = theme(plot.title = element_text(face = "bold", hjust = 0.5)))
  ggsave("figures/Micro_beta_combined.png", both, width = 11, height = 5, dpi = 600)
  ggsave("figures/Micro_beta_combined.pdf", both, width = 11, height = 5)
}

# ============================================================
# 4. Save
# ============================================================

summ <- bind_rows(
  data.frame(Distance = "Bray-Curtis", R2 = res_bray$R2, F = res_bray$F,
             P_permanova = res_bray$p_permanova,
             P_dispersion = res_bray$p_dispersion),
  data.frame(Distance = "Aitchison",  R2 = res_aitch$R2, F = res_aitch$F,
             P_permanova = res_aitch$p_permanova,
             P_dispersion = res_aitch$p_dispersion))

cat("\n=== Summary ===\n"); print(summ, row.names = FALSE, digits = 3)
write.csv(summ, "output/beta_diversity_results.csv", row.names = FALSE)

saveRDS(list(summary = summ, d_bray = d_bray, d_aitch = d_aitch,
             meta = meta, clr = clr, rel = rel),
        "output/beta_diversity_results.rds")

cat("\n============================================\n")
cat("Figures: Micro_beta_bray, Micro_beta_aitchison, Micro_beta_combined\n")
cat("Table  : output/beta_diversity_results.csv\n")
cat("============================================\n")
