# ============================================================
# 26b_alpha_diversity_3metrics.R
# Alpha diversity by age at onset: observed richness, Shannon
# and Simpson.
#
# ASV level, rarefied, averaged over repeated draws. Genus-level
# values and an adjusted model are reported alongside as checks.
# ============================================================

library(dplyr); library(tidyr); library(ggplot2); library(vegan)
select <- dplyr::select; filter <- dplyr::filter

set.seed(123)
dir.create("figures", showWarnings = FALSE)
dir.create("output",  showWarnings = FALSE)

COL_EARLY <- "#66B99A"; COL_LATE <- "#F4A641"
N_RAREF   <- 100

# ============================================================
# 1. ASV table for the analysis cohort
# ============================================================

micro <- readRDS("output/microbiome_prepared.rds")
meta  <- micro$meta
ids   <- as.character(meta$ColoCare_ID)

seqtab <- readRDS("output/seqtab_nochim.rds")
taxa   <- readRDS("output/taxa.rds")
stopifnot(identical(rownames(taxa), colnames(seqtab)))

tx <- as.data.frame(taxa, stringsAsFactors = FALSE)
keep_asv <- !is.na(tx$Kingdom) & tx$Kingdom == "Bacteria" &
            !(!is.na(tx$Order)  & tx$Order  == "Chloroplast") &
            !(!is.na(tx$Family) & tx$Family == "Mitochondria")

asv <- seqtab[ids, keep_asv, drop = FALSE]
asv <- asv[, colSums(asv) > 0, drop = FALSE]

meta$Onset <- factor(ifelse(as.numeric(meta$AgeAtDx3) < 50, "Early", "Late"),
                     levels = c("Early", "Late"))

depth <- rowSums(asv)
cat("Cohort:", nrow(asv), "patients,", ncol(asv), "ASVs\n")
print(table(meta$Onset))
cat("Depth: min", format(min(depth), big.mark = ","),
    " median", format(median(depth), big.mark = ","),
    " max", format(max(depth), big.mark = ","), "\n")

# ============================================================
# 2. Alpha diversity, rarefied and averaged
# ============================================================

dmin <- min(depth)
cat("\nRarefying to", format(dmin, big.mark = ","), "reads,",
    N_RAREF, "draws averaged\n")

acc <- matrix(0, nrow(asv), 3,
              dimnames = list(rownames(asv),
                              c("Observed", "Shannon", "Simpson")))
for (i in seq_len(N_RAREF)) {
  r <- rrarefy(asv, sample = dmin)
  acc[, "Observed"] <- acc[, "Observed"] + rowSums(r > 0)
  acc[, "Shannon"]  <- acc[, "Shannon"]  + diversity(r, "shannon")
  acc[, "Simpson"]  <- acc[, "Simpson"]  + diversity(r, "simpson")
}
acc <- acc / N_RAREF

alpha <- data.frame(ColoCare_ID = rownames(asv),
                    Onset = meta$Onset, Depth = depth,
                    Observed = acc[, "Observed"],
                    Shannon  = acc[, "Shannon"],
                    Simpson  = acc[, "Simpson"],
                    stringsAsFactors = FALSE)

METRICS <- c("Observed", "Shannon", "Simpson")

# ============================================================
# 3. Tests
# ============================================================

tests <- lapply(METRICS, function(m) {
  tt <- wilcox.test(alpha[[m]] ~ alpha$Onset, exact = FALSE)
  e <- alpha[[m]][alpha$Onset == "Early"]
  l <- alpha[[m]][alpha$Onset == "Late"]
  data.frame(Metric = m,
             Early_median = median(e), Early_IQR = IQR(e),
             Late_median  = median(l), Late_IQR  = IQR(l),
             P = tt$p.value)
}) %>% bind_rows()

cat("\n=== Wilcoxon rank-sum ===\n")
print(tests, row.names = FALSE, digits = 3)

cat("\n=== Adjusted for depth, stage, sex, tumour site ===\n")
adj <- lapply(METRICS, function(m) {
  d <- alpha
  d$y <- d[[m]]; d$Stage <- meta$Stage; d$Sex <- meta$Sex; d$Site <- meta$TumorSite
  s <- summary(lm(y ~ Onset + log10(Depth) + Stage + Sex + Site,
                  data = d))$coefficients["OnsetLate", ]
  data.frame(Metric = m, Beta = s["Estimate"], SE = s["Std. Error"],
             P_adjusted = s["Pr(>|t|)"])
}) %>% bind_rows()
print(adj, row.names = FALSE, digits = 3)

# ============================================================
# 4. Genus level, as a check
# ============================================================

gen <- readRDS("output/genus_counts_all.rds")[ids, , drop = FALSE]
gen <- gen[, colSums(gen) > 0, drop = FALSE]
gr  <- rrarefy(gen, sample = min(rowSums(gen)))

gen_tests <- lapply(METRICS, function(m) {
  v <- switch(m,
              Observed = rowSums(gr > 0),
              Shannon  = diversity(gr, "shannon"),
              Simpson  = diversity(gr, "simpson"))
  data.frame(Metric = m, Level = "Genus",
             Early = median(v[meta$Onset == "Early"]),
             Late  = median(v[meta$Onset == "Late"]),
             P = wilcox.test(v ~ meta$Onset, exact = FALSE)$p.value)
}) %>% bind_rows()

cat("\n=== Genus level ===\n")
print(gen_tests, row.names = FALSE, digits = 3)

# ============================================================
# 5. Figure
# ============================================================

long <- alpha %>%
  select(Onset, all_of(METRICS)) %>%
  pivot_longer(-Onset, names_to = "Metric", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = METRICS))

labs_df <- tests %>%
  mutate(Metric = factor(Metric, levels = METRICS),
         lab = ifelse(P < 0.001, "p < 0.001",
                      paste0("p = ", formatC(P, format = "f", digits = 3)))) %>%
  left_join(long %>% group_by(Metric) %>%
              summarise(y = max(Value) + 0.10 * diff(range(Value)),
                        .groups = "drop"), by = "Metric")

p_alpha <- ggplot(long, aes(Onset, Value, fill = Onset)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.85, linewidth = 0.5) +
  geom_jitter(width = 0.13, size = 1.4, alpha = 0.55) +
  facet_wrap(~ Metric, scales = "free_y", nrow = 1) +
  geom_text(data = labs_df, aes(x = 1.5, y = y, label = lab),
            inherit.aes = FALSE, size = 3.3) +
  scale_fill_manual(values = c(Early = COL_EARLY, Late = COL_LATE)) +
  labs(title = "Alpha diversity by age at CRC onset",
       subtitle = paste0("ASV level, rarefied to ", format(dmin, big.mark = ","),
                         " reads (", N_RAREF, " draws averaged)"),
       x = NULL, y = "Alpha diversity") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, size = 9),
        strip.text = element_text(face = "bold", size = 11),
        strip.background = element_rect(colour = "grey30", linewidth = 0.4))

ggsave("figures/Micro_alpha_diversity.png", p_alpha, width = 8, height = 4, dpi = 600)
ggsave("figures/Micro_alpha_diversity.pdf", p_alpha, width = 8, height = 4)

# ============================================================
# 6. Save
# ============================================================

saveRDS(list(alpha = alpha, tests = tests, adjusted = adj,
             genus_level = gen_tests),
        "output/alpha_diversity_results.rds")
write.csv(alpha, "output/alpha_diversity_values.csv", row.names = FALSE)

if (requireNamespace("openxlsx", quietly = TRUE)) {
  openxlsx::write.xlsx(list(Values = alpha, Wilcoxon = tests,
                            Adjusted = adj, Genus_level = gen_tests),
                       "output/alpha_diversity_results.xlsx", overwrite = TRUE)
}

cat("\n============================================\n")
cat("Figure: figures/Micro_alpha_diversity.png / .pdf\n")
cat("Tables: output/alpha_diversity_results.xlsx\n")
cat("============================================\n")
