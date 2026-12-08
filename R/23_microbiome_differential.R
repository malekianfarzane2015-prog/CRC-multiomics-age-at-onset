# ============================================================
# 23_microbiome_differential.R
# Differential genus abundance by age at onset, and by tumour
# stage.
#
# Wilcoxon rank-sum on CLR values with Benjamini-Hochberg
# correction, plus Fisher's exact on presence/absence for
# sparse genera, where the CLR test is effectively testing
# carriage rather than abundance.
#
# Input: output/microbiome_prepared.rds, output/genus_counts_all.rds
# ============================================================

library(dplyr); library(tidyr); library(ggplot2)
select <- dplyr::select; filter <- dplyr::filter

set.seed(123)
dir.create("figures", showWarnings = FALSE)
dir.create("output",  showWarnings = FALSE)

COL_A <- "#66B99A"; COL_B <- "#F4A641"
PREV  <- 0.10
PSEUDO <- 0.5
GROUPWISE_PREVALENCE <- TRUE

micro  <- readRDS("output/microbiome_prepared.rds")
meta   <- micro$meta
counts <- readRDS("output/genus_counts_all.rds")[
  as.character(micro$meta$ColoCare_ID), , drop = FALSE]
stopifnot(identical(rownames(counts), as.character(meta$ColoCare_ID)))

meta$Onset <- factor(ifelse(as.numeric(meta$AgeAtDx3) < 50, "Early", "Late"),
                     levels = c("Early", "Late"))
meta$StageGroup <- factor(
  ifelse(as.character(meta$Stage) == "Stage IV", "Stage IV", "Stage I-III"),
  levels = c("Stage I-III", "Stage IV"))

# ------------------------------------------------------------
# Differential abundance for a given grouping
# ------------------------------------------------------------

run_da <- function(grp, lab_hi, lab_lo, tag) {

  prev_grp <- sapply(levels(grp), function(g)
    colMeans(counts[grp == g, , drop = FALSE] > 0))
  keep <- if (GROUPWISE_PREVALENCE) {
    apply(prev_grp, 1, max) >= PREV
  } else {
    colMeans(counts > 0) >= PREV
  }
  keep <- keep & colSums(counts) > 0

  cm   <- counts[, keep, drop = FALSE]
  cm   <- cm[rowSums(cm) > 0, , drop = FALSE]
  g2   <- droplevels(grp[rownames(counts) %in% rownames(cm)])
  rel  <- sweep(cm, 1, rowSums(cm), "/")
  logc <- log(cm + PSEUDO)
  clr  <- sweep(logc, 1, rowMeans(logc), "-")

  lv <- levels(g2)
  da <- lapply(colnames(clr), function(gn) {
    x  <- clr[, gn]
    tt <- wilcox.test(x ~ g2, exact = FALSE)
    n1 <- sum(cm[g2 == lv[1], gn] > 0); t1 <- sum(g2 == lv[1])
    n2 <- sum(cm[g2 == lv[2], gn] > 0); t2 <- sum(g2 == lv[2])
    ft <- fisher.test(matrix(c(n2, t2 - n2, n1, t1 - n1), nrow = 2))
    data.frame(Genus = gn,
               Diff_CLR = mean(x[g2 == lv[2]]) - mean(x[g2 == lv[1]]),
               Carriers_ref = n1, Total_ref = t1,
               Carriers_alt = n2, Total_alt = t2,
               MeanRelAb = mean(rel[, gn]),
               P = tt$p.value, Fisher_P = ft$p.value,
               stringsAsFactors = FALSE)
  }) %>% bind_rows()

  da$FDR <- p.adjust(da$P, "BH")
  da$Fisher_FDR <- p.adjust(da$Fisher_P, "BH")
  da <- da %>% arrange(P)

  cat("\n=== Differential abundance:", tag, "===\n")
  cat("Genera tested:", nrow(da), " | p < 0.05:", sum(da$P < 0.05),
      " | FDR < 0.05:", sum(da$FDR < 0.05), "\n\n")
  print(head(da[, c("Genus","Diff_CLR","Carriers_ref","Total_ref",
                    "Carriers_alt","Total_alt","P","FDR")], 12),
        row.names = FALSE, digits = 3)

  write.csv(da, paste0("output/microbiome_DA_", tag, ".csv"), row.names = FALSE)

  # Volcano
  any_fdr <- sum(da$FDR < 0.05) > 0
  da <- da %>% mutate(Status = case_when(
    FDR < 0.05 & Diff_CLR > 0 ~ paste0("Higher in ", lab_hi, " (FDR < 0.05)"),
    FDR < 0.05 & Diff_CLR < 0 ~ paste0("Higher in ", lab_lo, " (FDR < 0.05)"),
    P   < 0.05 & Diff_CLR > 0 ~ paste0("Higher in ", lab_hi, " (p < 0.05)"),
    P   < 0.05 & Diff_CLR < 0 ~ paste0("Higher in ", lab_lo, " (p < 0.05)"),
    TRUE ~ "Not significant"))

  pal <- setNames(
    c("#2E7D5B", "#C87A1E", COL_A, COL_B, "grey78"),
    c(paste0("Higher in ", lab_hi, " (FDR < 0.05)"),
      paste0("Higher in ", lab_lo, " (FDR < 0.05)"),
      paste0("Higher in ", lab_hi, " (p < 0.05)"),
      paste0("Higher in ", lab_lo, " (p < 0.05)"),
      "Not significant"))
  pal <- pal[names(pal) %in% unique(da$Status)]

  lab <- da %>% filter(P < 0.05) %>% arrange(P) %>% slice_head(n = 15) %>%
    mutate(lbl = sprintf("%s\n(%d/%d vs %d/%d)", Genus,
                         Carriers_alt, Total_alt, Carriers_ref, Total_ref))

  p <- ggplot(da, aes(Diff_CLR, -log10(P), colour = Status)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey70") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = "grey70") +
    geom_point(aes(size = MeanRelAb), alpha = 0.8) +
    scale_colour_manual(values = pal, name = NULL) +
    scale_size_continuous(range = c(1, 6), name = "Mean relative\nabundance",
                          labels = scales::percent) +
    labs(title = paste("Differential genus abundance:", tag),
         subtitle = paste0(nrow(da), " genera tested. ",
                           if (any_fdr) "Benjamini-Hochberg corrected."
                           else "No genus survived FDR correction."),
         x = paste0("Difference in mean CLR  (", lab_hi, " − ", lab_lo, ")"),
         y = expression(-log[10](italic(p)))) +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5, size = 8.5))

  if (nrow(lab) && requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(
      data = lab, aes(label = lbl), size = 2.5, lineheight = 0.9,
      max.overlaps = 40, show.legend = FALSE, seed = 1,
      segment.colour = "grey60", segment.size = 0.3)
  }

  ggsave(paste0("figures/Micro_volcano_", tag, ".png"), p,
         width = 9, height = 6, dpi = 600)
  ggsave(paste0("figures/Micro_volcano_", tag, ".pdf"), p,
         width = 9, height = 6)

  da
}

da_age   <- run_da(meta$Onset,      "EOCRC", "LOCRC",       "age")
da_stage <- run_da(meta$StageGroup, "stage IV", "stage I-III", "stage")

saveRDS(list(age = da_age, stage = da_stage),
        "output/microbiome_differential_results.rds")

cat("\n============================================\n")
cat("Figures: Micro_volcano_age, Micro_volcano_stage\n")
cat("Tables : output/microbiome_DA_age.csv, _DA_stage.csv\n")
cat("============================================\n")
