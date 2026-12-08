# ============================================================
# 19_mofa_figures.R
# All MOFA figures for the manuscript
#
# No MOFA refitting, no Python: reads the saved model outputs. no HDF5.
#
# Needs:
#   MOFA_final_scores.rds     factor scores + clinical data
#   MOFA_final_weights.rds    Factor 8 weights
#   MOFA_final_variance.rds   variance explained
#
# Produces, in figures/:
#   A  variance explained heatmap
#   B  all factors by age group
#   C  cytokine weights
#   D  metabolite weights
#   E  Kaplan-Meier
#
# Forest plots are produced by 17_mofa_forest.R
# The feature network by 18_mofa_network.R
# ============================================================

library(dplyr); library(tidyr); library(ggplot2)
library(survival); library(survminer)

select <- dplyr::select; filter <- dplyr::filter

TOP <- "Factor8"
COL_EARLY <- "#66B99A"; COL_LATE <- "#F4A641"

find_file <- function(fname) {
  hits <- c(file.path("output", fname), fname)
  hits <- hits[file.exists(hits)]
  if (!length(hits)) stop("Cannot find ", fname, " from ", getwd())
  cat("Reading:", hits[1], "\n"); hits[1]
}

f  <- readRDS(find_file("MOFA_final_scores.rds"))
w  <- readRDS(find_file("MOFA_final_weights.rds"))
ve <- readRDS(find_file("MOFA_final_variance.rds"))

dir.create("figures", showWarnings = FALSE)

fn    <- grep("^Factor", names(f), value = TRUE)
n_fac <- length(fn)
cat("Patients:", nrow(f), " Factors:", n_fac, "\n")

# ============================================================
# A. Variance explained heatmap
# ============================================================

r2 <- as.data.frame(ve$r2_per_factor[[1]])
r2$Factor <- rownames(r2)

r2_long <- r2 %>%
  pivot_longer(-Factor, names_to = "View", values_to = "R2") %>%
  mutate(Factor = factor(Factor, levels = rev(paste0("Factor", 1:n_fac))))

pA <- ggplot(r2_long, aes(View, Factor, fill = R2)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  scale_fill_gradient(low = "white", high = "#2B1B8C", name = "Var. (%)") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(face = "bold"))

ggsave("figures/MOFA_A_variance.png", pA, width = 4, height = 7, dpi = 600)
ggsave("figures/MOFA_A_variance.pdf", pA, width = 4, height = 7,
       device = cairo_pdf)

# ============================================================
# B. All factors by age group
# ============================================================

onset <- lapply(fn, function(x) {
  tt <- wilcox.test(f[[x]] ~ f$Onset, exact = FALSE)
  data.frame(Factor = x, P_value = tt$p.value)
}) %>% bind_rows()
onset$FDR <- p.adjust(onset$P_value, "BH")

long <- f %>%
  select(ColoCare_ID, Onset, all_of(fn)) %>%
  pivot_longer(all_of(fn), names_to = "Factor", values_to = "Score") %>%
  mutate(Factor = factor(Factor, levels = paste0("Factor", 1:n_fac)))

labs_df <- onset %>%
  mutate(Factor = factor(Factor, levels = paste0("Factor", 1:n_fac)),
         p_label = ifelse(P_value < 0.001, "p < 0.001",
                          paste0("p = ", formatC(P_value, format = "f", digits = 3)))) %>%
  left_join(long %>% group_by(Factor) %>%
              summarise(y = max(Score, na.rm = TRUE) +
                          0.14 * diff(range(Score, na.rm = TRUE)),
                        .groups = "drop"), by = "Factor")

pB <- ggplot(long, aes(Onset, Score, fill = Onset)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85, linewidth = 0.5) +
  geom_jitter(width = 0.13, size = 0.9, alpha = 0.4) +
  facet_wrap(~ Factor, scales = "free_y", ncol = 5) +
  geom_text(data = labs_df, aes(x = 1.5, y = y, label = p_label),
            inherit.aes = FALSE, size = 3) +
  scale_fill_manual(values = c(Early = COL_EARLY, Late = COL_LATE)) +
  labs(title = "MOFA factors by age at CRC onset", x = NULL, y = "Factor score") +
  theme_classic(base_size = 11) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5, size = 14),
        strip.text = element_text(face = "bold", size = 9))

ggsave("figures/MOFA_B_all_factors.png", pB,
       width = 13, height = 2.6 * ceiling(n_fac / 5), dpi = 600, limitsize = FALSE)
ggsave("figures/MOFA_B_all_factors.pdf", pB,
       width = 13, height = 2.6 * ceiling(n_fac / 5),
       device = cairo_pdf, limitsize = FALSE)

# ============================================================
# C and D. Weight barplots
# ============================================================

hi   <- names(which.max(tapply(f[[TOP]], f$Onset, mean)))
lo_g <- names(which.min(tapply(f[[TOP]], f$Onset, mean)))

w <- w %>%
  mutate(Higher_in = ifelse(value > 0, paste0(hi, "-onset"),
                                       paste0(lo_g, "-onset")))

pal <- setNames(c(COL_EARLY, COL_LATE), c("Early-onset", "Late-onset"))

weight_plot <- function(df, ttl) {
  df <- df %>% arrange(value)
  df$feature <- factor(df$feature, levels = df$feature)
  ggplot(df, aes(feature, value, fill = Higher_in)) +
    geom_col(width = 0.72) +
    geom_hline(yintercept = 0, linewidth = 0.4) +
    coord_flip() +
    scale_fill_manual(values = pal) +
    labs(title = ttl, x = NULL, y = "Loading coefficient", fill = "") +
    theme_classic(base_size = 11) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
          legend.position = "right")
}

pC <- weight_plot(w %>% filter(view == "Cytokines"),
                  paste("Selected cytokines (MOFA", TOP, ")"))
ggsave("figures/MOFA_C_cytokine_weights.png", pC, width = 5.5, height = 3.5, dpi = 600)
ggsave("figures/MOFA_C_cytokine_weights.pdf", pC, width = 5.5, height = 3.5,
       device = cairo_pdf)

top_metab <- w %>% filter(view == "Metabolites") %>%
  arrange(desc(abs(value))) %>% slice_head(n = 20)

pD <- weight_plot(top_metab, paste("Selected metabolites (MOFA", TOP, ")"))
ggsave("figures/MOFA_D_metabolite_weights.png", pD, width = 5.5, height = 6, dpi = 600)
ggsave("figures/MOFA_D_metabolite_weights.pdf", pD, width = 5.5, height = 6,
       device = cairo_pdf)

# ============================================================
# E. Kaplan-Meier, stage I-III
# ============================================================

d <- f %>% filter(Stage %in% c("Stage I", "Stage II", "Stage III")) %>% droplevels()
d$Factor_Group <- factor(ifelse(d[[TOP]] > median(d[[TOP]]), "High", "Low"),
                         levels = c("Low", "High"))

cat("\nStage I-III:", nrow(d), "patients,", sum(d$OS_event), "deaths\n")
print(table(d$Factor_Group))

km <- survfit(Surv(OS_years, OS_event) ~ Factor_Group, data = d)
sd_fit <- survdiff(Surv(OS_years, OS_event) ~ Factor_Group, data = d)
cat("Log-rank p =", signif(1 - pchisq(sd_fit$chisq, 1), 3), "\n")

pE <- ggsurvplot(km, data = d, pval = TRUE, risk.table = TRUE, conf.int = FALSE,
                 palette = c("#4C9A8E", "#E8A33D"),
                 legend.title = TOP, legend.labs = c("Low", "High"),
                 xlab = "Time (years)", ylab = "Overall survival probability",
                 title = paste("Overall survival by MOFA", TOP),
                 risk.table.height = 0.3, ggtheme = theme_classic(base_size = 11))

png("figures/MOFA_E_KM.png", width = 1700, height = 1900, res = 250)
print(pE); dev.off()
pdf("figures/MOFA_E_KM.pdf", width = 6.5, height = 7.5); print(pE); dev.off()

cat("\n============================================\n")
cat("Figures A-E written to figures/MOFA_[A-E]_*\n")
cat("Forest plots: run 17_mofa_forest.R\n")
cat("Network     : run 18_mofa_network.R\n")
cat("============================================\n")
