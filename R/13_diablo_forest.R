# ============================================================
# 20_diablo_forest_restyled.R
# DIABLO forest plots in the same layout as the MOFA figure.
#
# Rebuilds the component scores from the saved DIABLO object,
# so it does not depend on objects left in the workspace.
# ============================================================

library(dplyr); library(ggplot2); library(survival)
select <- dplyr::select; filter <- dplyr::filter

dir.create("figures", showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Component 1 scores + clinical data
# ------------------------------------------------------------

find_file <- function(fname) {
  hits <- c(file.path("output", fname), fname)
  hits <- hits[file.exists(hits)]
  if (!length(hits)) stop("Cannot find ", fname, " from ", getwd())
  cat("Reading:", hits[1], "\n"); hits[1]
}

dia <- readRDS(find_file("diablo_final.rds"))

v <- dia$variates
cat("Blocks in the DIABLO object:", paste(names(v), collapse = ", "), "\n")

blk_met  <- grep("metab", names(v), ignore.case = TRUE, value = TRUE)[1]
blk_cyto <- grep("cyto",  names(v), ignore.case = TRUE, value = TRUE)[1]
stopifnot(!is.na(blk_met), !is.na(blk_cyto))

# mixOmics dropped the patient IDs and left row numbers, so the IDs are
# restored from the input data by position. This was verified: DIABLO's
# input row i correlates at 1.00 with met_cy_log2.rds row i for all 279
# patients, and met_cy row order matches the MOFA metadata exactly.
met_cy_ids <- readRDS(find_file("met_cy_log2.rds"))$ColoCare_ID

stopifnot(nrow(v[[blk_met]]) == length(met_cy_ids))

scores <- data.frame(
  ColoCare_ID   = as.character(met_cy_ids),
  Metabolite_C1 = as.numeric(v[[blk_met]][, 1]),
  Cytokine_C1   = as.numeric(v[[blk_cyto]][, 1]),
  stringsAsFactors = FALSE)

# Re-verify the order here, so the script cannot silently pair the wrong
# patients if either input is ever regenerated
local({
  met_cy <- readRDS(find_file("met_cy_log2.rds"))
  bn     <- readRDS(find_file("block_names.rds"))
  common <- intersect(colnames(dia$X[[blk_met]]), bn$metabolites)
  M  <- scale(as.matrix(met_cy[, common]))
  Xs <- as.matrix(dia$X[[blk_met]][, common])
  rc <- sapply(seq_len(nrow(Xs)), function(i) cor(Xs[i, ], M[i, ]))
  cat("Row-order check - minimum row correlation:", round(min(rc), 4), "\n")
  if (min(rc) < 0.99)
    stop("DIABLO row order does not match met_cy_log2.rds. ",
         "Do not match positionally.")
})

# Clinical data: reuse the MOFA metadata, which already has OS derived
meta <- readRDS(find_file("MOFA_final_scores.rds")) %>%
  select(ColoCare_ID, AgeAtDx3, Onset, Stage, Sex, TumorSite,
         OS_years, OS_event) %>%
  mutate(ColoCare_ID = as.character(ColoCare_ID))

dat <- inner_join(scores, meta, by = "ColoCare_ID")
cat("Matched patients:", nrow(dat), "of", nrow(scores), "\n")
stopifnot(nrow(dat) > 0)

d3 <- dat %>% filter(Stage %in% c("Stage I", "Stage II", "Stage III")) %>%
  droplevels()

cat("Stage I-III:", nrow(d3), "patients,", sum(d3$OS_event), "deaths\n")
cat("All stages :", nrow(dat), "patients,", sum(dat$OS_event), "deaths\n\n")

# ------------------------------------------------------------
# 2. Cox models - both components in one model, as before
# ------------------------------------------------------------

build_rows <- function(dd) {

  dd$Cyto_z <- as.numeric(scale(dd$Cytokine_C1))
  dd$Met_z  <- as.numeric(scale(dd$Metabolite_C1))
  dd$Cyto_G <- factor(ifelse(dd$Cytokine_C1   > median(dd$Cytokine_C1),
                             "High", "Low"), levels = c("Low", "High"))
  dd$Met_G  <- factor(ifelse(dd$Metabolite_C1 > median(dd$Metabolite_C1),
                             "High", "Low"), levels = c("Low", "High"))

  m_c <- coxph(Surv(OS_years, OS_event) ~ Cyto_z + Met_z +
                 Stage + TumorSite + Sex, dd)
  m_b <- coxph(Surv(OS_years, OS_event) ~ Cyto_G + Met_G +
                 Stage + TumorSite + Sex, dd)

  pull1 <- function(m, row, lab, grp) {
    s <- summary(m)
    data.frame(Group = grp, Label = lab,
               HR = unname(s$conf.int[row, "exp(coef)"]),
               lo = unname(s$conf.int[row, "lower .95"]),
               hi = unname(s$conf.int[row, "upper .95"]),
               p  = unname(s$coefficients[row, "Pr(>|z|)"]),
               stringsAsFactors = FALSE)
  }

  rows <- bind_rows(
    pull1(m_c, "Cyto_z", "Cytokine component 1 (per 1-SD increase)",
          "Multi-omics score\ncontinuous"),
    pull1(m_c, "Met_z",  "Metabolite component 1 (per 1-SD increase)",
          "Multi-omics score\ncontinuous"),
    pull1(m_b, "Cyto_GHigh", "Cytokine component 1 (high vs low, median split)",
          "Multi-omics score\nmedian split"),
    pull1(m_b, "Met_GHigh",  "Metabolite component 1 (high vs low, median split)",
          "Multi-omics score\nmedian split")
  )

  s <- summary(m_b)
  for (r in rownames(s$conf.int)) {
    if (r %in% c("Cyto_GHigh", "Met_GHigh")) next
    lab <- if (grepl("^Stage", r)) paste0(sub("^Stage", "", r), " vs Stage I") else
           if (grepl("^TumorSite", r)) "Rectal vs Colon" else
           if (grepl("^Sex", r)) "Male vs Female" else r
    rows <- bind_rows(rows, data.frame(
      Group = "Clinical\ncovariates", Label = lab,
      HR = unname(s$conf.int[r, "exp(coef)"]),
      lo = unname(s$conf.int[r, "lower .95"]),
      hi = unname(s$conf.int[r, "upper .95"]),
      p  = unname(s$coefficients[r, "Pr(>|z|)"]),
      stringsAsFactors = FALSE))
  }
  rows
}

# ------------------------------------------------------------
# 3. Draw - identical styling to the MOFA figure
# ------------------------------------------------------------

forest_panel <- function(rows, title_text) {

  rows$Group <- factor(rows$Group,
                       levels = c("Multi-omics score\ncontinuous",
                                  "Multi-omics score\nmedian split",
                                  "Clinical\ncovariates"))
  rows$Label <- factor(rows$Label, levels = rev(rows$Label))

  rows$txt <- paste0(sprintf("%.2f", rows$HR), " (",
                     sprintf("%.2f", rows$lo), "-",
                     sprintf("%.2f", rows$hi), ")   p = ",
                     ifelse(rows$p < 0.001, "<0.001", sprintf("%.3f", rows$p)))

  x_text <- max(rows$hi, na.rm = TRUE) * 1.35
  x_lim  <- c(min(rows$lo, na.rm = TRUE) * 0.75, x_text * 9)

  ggplot(rows, aes(x = HR, y = Label)) +
    geom_vline(xintercept = 1, linetype = "dashed",
               colour = "grey55", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18,
                   linewidth = 0.5, colour = "grey25") +
    geom_point(size = 2.6, shape = 16, colour = "grey15") +
    geom_text(aes(x = x_text, label = txt), hjust = 0, size = 2.9) +
    facet_grid(Group ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_x_log10(limits = x_lim,
                  breaks = c(0.25, 0.5, 1, 2, 4, 8, 16, 32),
                  labels = c("0.25", "0.5", "1", "2", "4", "8", "16", "32")) +
    labs(title = title_text, x = "Hazard ratio (log scale)", y = NULL) +
    theme_bw(base_size = 10) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor   = element_blank(),
      panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
      panel.border       = element_rect(colour = "grey70", linewidth = 0.4),
      strip.placement    = "outside",
      strip.background.y = element_rect(fill = "grey92", colour = "grey70",
                                        linewidth = 0.4),
      strip.text.y.left  = element_text(angle = 0, size = 8, face = "bold",
                                        lineheight = 1.05),
      axis.text.y        = element_text(size = 8.5, colour = "grey10"),
      axis.text.x        = element_text(size = 8.5),
      axis.title.x       = element_text(size = 9),
      plot.title         = element_text(face = "bold", size = 11, hjust = 0.5),
      plot.margin        = margin(6, 10, 6, 6)
    )
}

rows_i  <- build_rows(d3)
rows_ii <- build_rows(dat)

p_i  <- forest_panel(rows_i,
          paste0("Multivariable Cox regression, stage I-III (n = ", nrow(d3),
                 ", ", sum(d3$OS_event), " deaths)"))
p_ii <- forest_panel(rows_ii,
          paste0("Multivariable Cox regression, all stages (n = ", nrow(dat),
                 ", ", sum(dat$OS_event), " deaths)"))

ggsave("figures/DIABLO_forest_stageI-III.png", p_i,  width = 9.5, height = 4.2, dpi = 600)
ggsave("figures/DIABLO_forest_stageI-III.pdf", p_i,  width = 9.5, height = 4.2)
ggsave("figures/DIABLO_forest_allstages.png",  p_ii, width = 9.5, height = 4.6, dpi = 600)
ggsave("figures/DIABLO_forest_allstages.pdf",  p_ii, width = 9.5, height = 4.6)

if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  p_both <- p_i / p_ii + plot_layout(heights = c(8, 9))
  ggsave("figures/DIABLO_forest_combined.png", p_both, width = 9.5, height = 8.8, dpi = 600)
  ggsave("figures/DIABLO_forest_combined.pdf", p_both, width = 9.5, height = 8.8)
  cat("Combined figure written.\n")
}

out <- bind_rows(mutate(rows_i, Cohort = "Stage I-III"),
                 mutate(rows_ii, Cohort = "All stages")) %>%
  mutate(HR_CI = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi),
         p_val = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))) %>%
  select(Cohort, Group, Label, HR_CI, p_val)

write.csv(out, "figures/DIABLO_forest_table.csv", row.names = FALSE)
print(out)

cat("\nCheck these against your current DIABLO numbers.\n")
cat("Stage I-III dichotomised cytokine HR was 2.64 (1.19-5.90), p = 0.017.\n")
