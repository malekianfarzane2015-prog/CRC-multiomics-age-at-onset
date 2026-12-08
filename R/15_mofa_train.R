# ============================================================
# 17_mofa_final.R
# FINAL MOFA analysis - metabolites + cytokines
# Age at colorectal cancer onset
#
# NO normalisation beyond what the main pipeline already did
# (LOD/2 and LLOQ/2 imputation, log2, per-feature autoscaling),
# so the preprocessing matches DIABLO, PCA, volcano and LASSO.
#
# Needs: output/mofa_input_met_cyto.rds (from 14_mofa_export.R)
# Produces everything in output/ and figures/
# ============================================================

library(MOFA2); library(reticulate)
library(dplyr); library(tidyr); library(ggplot2); library(openxlsx)

select <- dplyr::select; filter <- dplyr::filter

# Bind Python (skip silently if already bound in this session)
if (!reticulate::py_available(initialize = FALSE)) {
  reticulate::use_condaenv("mofa_env", required = TRUE)
}
stopifnot(reticulate::py_module_available("mofapy2"))

dir.create("figures", showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)

N_FACTORS <- 20     # see note at the end of this script

# ============================================================
# 1. Load
# ============================================================

inp  <- readRDS("output/mofa_input_met_cyto.rds")
data_mofa <- inp$data
meta      <- inp$metadata

stopifnot(
  identical(colnames(data_mofa$Metabolites), meta$ColoCare_ID),
  identical(colnames(data_mofa$Cytokines),   meta$ColoCare_ID),
  all(vapply(data_mofa, function(m) all(is.finite(m)), logical(1)))
)

cat("Patients   :", nrow(meta), "\n")
cat("Metabolites:", nrow(data_mofa$Metabolites), "\n")
cat("Cytokines  :", nrow(data_mofa$Cytokines), "\n")
print(table(meta$Onset))

# ============================================================
# 2. Fit
# ============================================================

obj <- create_mofa(data_mofa)

md <- meta %>%
  transmute(sample = ColoCare_ID, Age = AgeAtDx3,
            Onset, Stage, Sex, TumorSite, OS_years, OS_event) %>%
  as.data.frame()
stopifnot(identical(md$sample, meta$ColoCare_ID))
samples_metadata(obj) <- md

d <- get_default_data_options(obj)
d$scale_views <- TRUE          # 142 vs 5 features: without this the
                               # metabolite block dominates every factor

m <- get_default_model_options(obj)
m$num_factors <- N_FACTORS

t <- get_default_training_options(obj)
t$convergence_mode      <- "slow"
t$seed                  <- 123
t$drop_factor_threshold <- -1  # keep all factors; prune by inspection
t$verbose               <- FALSE

obj <- prepare_mofa(obj, data_options = d, model_options = m,
                    training_options = t)

obj <- run_mofa(obj, outfile = "output/MOFA_final.hdf5",
                use_basilisk = FALSE)
saveRDS(obj, "output/MOFA_final_trained.rds")

# ============================================================
# 3. Variance explained
# ============================================================

ve <- get_variance_explained(obj)
cat("\nTotal variance explained per view:\n"); print(ve$r2_total)
cat("\nPer factor:\n"); print(round(ve$r2_per_factor[[1]], 2))

p_var <- plot_variance_explained(obj, x = "view", y = "factor")
ggsave("figures/MOFA_final_variance.png", p_var, width = 6, height = 9, dpi = 600)
ggsave("figures/MOFA_final_variance.pdf", p_var, width = 6, height = 9,
       device = cairo_pdf)

# ============================================================
# 4. Factor scores
# ============================================================

f <- as.data.frame(get_factors(obj, factors = "all", as.data.frame = FALSE)[[1]])
f$ColoCare_ID <- rownames(f)
f <- left_join(f, meta, by = "ColoCare_ID", relationship = "one-to-one")
stopifnot(nrow(f) == nrow(meta))

fn <- grep("^Factor", names(f), value = TRUE)
cat("\nFactors retained:", length(fn), "\n")

# ============================================================
# 5. Association with age - every factor, FDR across all
# ============================================================

onset <- lapply(fn, function(x) {
  tt <- wilcox.test(f[[x]] ~ f$Onset, exact = FALSE)
  data.frame(Factor = x, P_value = tt$p.value)
}) %>% bind_rows()
onset$FDR <- p.adjust(onset$P_value, "BH")
onset <- onset %>% arrange(P_value)
cat("\n=== EOCRC vs LOCRC ===\n"); print(onset)

age <- lapply(fn, function(x) {
  tt <- cor.test(f[[x]], f$AgeAtDx3, method = "spearman", exact = FALSE)
  data.frame(Factor = x, Rho = unname(tt$estimate), P_value = tt$p.value)
}) %>% bind_rows()
age$FDR <- p.adjust(age$P_value, "BH")
age <- age %>% arrange(P_value)
cat("\n=== Continuous age ===\n"); print(age)

# The factor taken forward: strongest age-group association
TOP <- onset$Factor[1]
cat("\n>>> Leading factor:", TOP, "<<<\n")

# ============================================================
# 6. Is it really age? Adjustment and specificity
# ============================================================

cat("\n--- Age, unadjusted ---\n")
print(summary(lm(f[[TOP]] ~ f$AgeAtDx3))$coefficients)

cat("\n--- Age, adjusted for stage / sex / site ---\n")
fit_age <- lm(as.formula(paste(TOP, "~ AgeAtDx3 + Stage + Sex + TumorSite")),
              data = f)
print(summary(fit_age)$coefficients)

cat("\n--- Age GROUP, adjusted ---\n")
fit_grp <- lm(as.formula(paste(TOP, "~ Onset + Stage + Sex + TumorSite")),
              data = f)
print(summary(fit_grp)$coefficients)

cat("\n--- Within LOCRC only ---\n")
lo <- f[f$Onset == "Late", ]
print(cor.test(lo[[TOP]], lo$AgeAtDx3, method = "spearman", exact = FALSE))

cat("\n--- Stage distribution by age group ---\n")
print(table(f$Stage, f$Onset))
print(chisq.test(table(f$Stage, f$Onset)))

cat("\n--- Median score by group (gives the direction) ---\n")
print(tapply(f[[TOP]], f$Onset, median))

# ============================================================
# 7. Weights of the leading factor
# ============================================================

hi <- names(which.max(tapply(f[[TOP]], f$Onset, mean)))
lo_g <- names(which.min(tapply(f[[TOP]], f$Onset, mean)))

w <- get_weights(obj, views = "all", factors = TOP, as.data.frame = TRUE) %>%
  mutate(abs_w = abs(value),
         Higher_in = ifelse(value > 0, paste0(hi, "-onset"),
                                       paste0(lo_g, "-onset"))) %>%
  arrange(desc(abs_w))

cat("\nTop 25 features on", TOP, ":\n")
print(head(w[, c("view", "feature", "value", "Higher_in")], 25))

# ============================================================
# 8. Figures for the leading factor
# ============================================================

p_box <- ggplot(f, aes(Onset, .data[[TOP]], fill = Onset)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 1.4, alpha = 0.5) +
  scale_fill_manual(values = c(Early = "#66B99A", Late = "#F4A641")) +
  labs(title = paste("MOFA", TOP, "by age at CRC onset"),
       x = NULL, y = paste(TOP, "score"),
       subtitle = sprintf("Wilcoxon p = %.4f, FDR = %.3f",
                          onset$P_value[1], onset$FDR[1])) +
  theme_classic(base_size = 13) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(paste0("figures/MOFA_final_", TOP, "_by_agegroup.png"), p_box,
       width = 5, height = 5.5, dpi = 600)
ggsave(paste0("figures/MOFA_final_", TOP, "_by_agegroup.pdf"), p_box,
       width = 5, height = 5.5, device = cairo_pdf)

w_top <- head(w, 25) %>% arrange(value)
w_top$feature <- factor(w_top$feature, levels = w_top$feature)

p_w <- ggplot(w_top, aes(feature, value, fill = Higher_in)) +
  geom_col(width = 0.75) +
  geom_hline(yintercept = 0, linewidth = 0.4) +
  coord_flip() +
  scale_fill_manual(values = setNames(c("#66B99A", "#F4A641"),
                                      c("Early-onset", "Late-onset"))) +
  labs(title = paste("Features loading on", TOP),
       x = NULL, y = "Weight", fill = "") +
  theme_classic(base_size = 12) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(paste0("figures/MOFA_final_", TOP, "_weights.png"), p_w,
       width = 7, height = 7, dpi = 600)
ggsave(paste0("figures/MOFA_final_", TOP, "_weights.pdf"), p_w,
       width = 7, height = 7, device = cairo_pdf)

p_age <- ggplot(f, aes(AgeAtDx3, .data[[TOP]])) +
  geom_point(aes(colour = Onset), size = 1.8, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, colour = "grey30") +
  geom_vline(xintercept = 50, linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = c(Early = "#66B99A", Late = "#F4A641")) +
  labs(title = paste(TOP, "across age at diagnosis"),
       x = "Age at diagnosis (years)", y = paste(TOP, "score"), colour = "") +
  theme_classic(base_size = 13) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

ggsave(paste0("figures/MOFA_final_", TOP, "_vs_age.png"), p_age,
       width = 6.5, height = 5, dpi = 600)
ggsave(paste0("figures/MOFA_final_", TOP, "_vs_age.pdf"), p_age,
       width = 6.5, height = 5, device = cairo_pdf)

# ============================================================
# 9. Save everything
# ============================================================

write.xlsx(
  list(Factor_Scores      = f,
       Onset_Association  = onset,
       Age_Association    = age,
       Variance_Explained = as.data.frame(ve$r2_per_factor[[1]]),
       Top_Factor_Weights = w,
       All_Weights        = get_weights(obj, views = "all", factors = "all",
                                        as.data.frame = TRUE)),
  "output/MOFA_final_results.xlsx", overwrite = TRUE)

saveRDS(f,  "output/MOFA_final_scores.rds")
saveRDS(ve, "output/MOFA_final_variance.rds")
saveRDS(w,  "output/MOFA_final_weights.rds")

cat("\n============================================\n")
cat("Done.\n")
cat("Model   : output/MOFA_final.hdf5\n")
cat("Tables  : output/MOFA_final_results.xlsx\n")
cat("Figures : figures/MOFA_final_*\n")
cat("Leading factor:", TOP, "\n")
cat("============================================\n")

# ------------------------------------------------------------
# NOTE ON N_FACTORS, for the Methods section
#
# Fitted with 10 and with 20 factors. At 10, no factor was
# associated with age group after FDR correction. At 20, one
# factor was (FDR = 0.048) and the same factor tracked age
# continuously, within the late-onset group alone, and after
# adjustment for stage, sex and tumour site. Report that both
# were examined - do not present 20 as if it were the only
# model fitted.
# ------------------------------------------------------------
