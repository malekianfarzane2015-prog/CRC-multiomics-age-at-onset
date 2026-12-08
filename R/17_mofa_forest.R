# ============================================================
# 19c_forest_diablo_style.R
# MOFA forest plots in the same style as the DIABLO figure:
# grouped facet strips on the left, labels on the y axis,
# HR text on the right, log hazard axis.
#
# Run after 19_mofa_figures.R, or standalone.
# ============================================================

library(dplyr); library(ggplot2); library(survival)

select <- dplyr::select; filter <- dplyr::filter

if (!exists("TOP")) TOP <- "Factor8"

if (!exists("f")) {
  find_file <- function(fname) {
    hits <- c(file.path("output", fname), fname)
    hits <- hits[file.exists(hits)]
    if (!length(hits)) stop("Cannot find ", fname, " from ", getwd())
    cat("Reading:", hits[1], "\n"); hits[1]
  }
  f <- readRDS(find_file("MOFA_final_scores.rds"))
}

if (!exists("d")) {
  d <- f %>% filter(Stage %in% c("Stage I", "Stage II", "Stage III")) %>%
    droplevels()
}

dir.create("figures", showWarnings = FALSE)

# ------------------------------------------------------------
# Extract Cox results, tagged by display group
# ------------------------------------------------------------

build_rows <- function(dat) {

  dat$Factor_z  <- as.numeric(scale(dat[[TOP]]))
  dat$Factor_Gr <- factor(ifelse(dat[[TOP]] > median(dat[[TOP]]), "High", "Low"),
                          levels = c("Low", "High"))

  m_c <- coxph(Surv(OS_years, OS_event) ~ Factor_z  + Stage + TumorSite + Sex, dat)
  m_b <- coxph(Surv(OS_years, OS_event) ~ Factor_Gr + Stage + TumorSite + Sex, dat)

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
    pull1(m_c, "Factor_z",
          paste0("MOFA ", TOP, " (per 1-SD increase)"),
          "MOFA factor\ncontinuous"),
    pull1(m_b, "Factor_GrHigh",
          paste0("MOFA ", TOP, " (high vs low, median split)"),
          "MOFA factor\nmedian split")
  )

  s <- summary(m_b)
  for (r in rownames(s$conf.int)) {
    if (r == "Factor_GrHigh") next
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
# Draw
# ------------------------------------------------------------

forest_diablo <- function(rows, title_text) {

  rows$Group <- factor(rows$Group,
                       levels = c("MOFA factor\ncontinuous",
                                  "MOFA factor\nmedian split",
                                  "Clinical\ncovariates"))
  rows$Label <- factor(rows$Label, levels = rev(rows$Label))

  rows$txt <- paste0(sprintf("%.2f", rows$HR), " (",
                     sprintf("%.2f", rows$lo), "-",
                     sprintf("%.2f", rows$hi), ")   p = ",
                     ifelse(rows$p < 0.001, "<0.001", sprintf("%.3f", rows$p)))

  xmax_ci <- max(rows$hi, na.rm = TRUE)
  x_text  <- xmax_ci * 1.35
  x_lim   <- c(min(rows$lo, na.rm = TRUE) * 0.75, x_text * 9)

  ggplot(rows, aes(x = HR, y = Label)) +
    geom_vline(xintercept = 1, linetype = "dashed",
               colour = "grey55", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18, linewidth = 0.5,
                   colour = "grey25") +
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

rows_i  <- build_rows(d)
rows_ii <- build_rows(f)

cat("\nStage I-III:", nrow(d), "patients,", sum(d$OS_event), "deaths\n")
cat("All stages :", nrow(f), "patients,", sum(f$OS_event), "deaths\n\n")

p_i  <- forest_diablo(rows_i,
          paste0("Multivariable Cox regression, stage I-III (n = ", nrow(d),
                 ", ", sum(d$OS_event), " deaths)"))
p_ii <- forest_diablo(rows_ii,
          paste0("Multivariable Cox regression, all stages (n = ", nrow(f),
                 ", ", sum(f$OS_event), " deaths)"))

ggsave("figures/MOFA_forest_stageI-III.png", p_i,  width = 9, height = 3.6, dpi = 600)
ggsave("figures/MOFA_forest_stageI-III.pdf", p_i,  width = 9, height = 3.6)
ggsave("figures/MOFA_forest_allstages.png",  p_ii, width = 9, height = 4.0, dpi = 600)
ggsave("figures/MOFA_forest_allstages.pdf",  p_ii, width = 9, height = 4.0)

if (requireNamespace("patchwork", quietly = TRUE)) {
  library(patchwork)
  p_both <- p_i / p_ii + plot_layout(heights = c(6, 7))
  ggsave("figures/MOFA_forest_combined.png", p_both, width = 9, height = 7.6, dpi = 600)
  ggsave("figures/MOFA_forest_combined.pdf", p_both, width = 9, height = 7.6)
  cat("Combined figure written.\n")
} else {
  cat("For the combined figure: install.packages(\"patchwork\")\n")
}

out <- bind_rows(mutate(rows_i, Cohort = "Stage I-III"),
                 mutate(rows_ii, Cohort = "All stages")) %>%
  mutate(HR_CI = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi),
         p_val = ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))) %>%
  select(Cohort, Group, Label, HR_CI, p_val)

write.csv(out, "figures/MOFA_forest_table.csv", row.names = FALSE)
print(out)
