# ============================================================
# 24_microbiome_survival.R
# Table 1 for the microbiome cohort, plus Kaplan-Meier and
# multivariable Cox analyses for the genera associated with
# age at onset, and for alpha diversity.
#
# Input : output/microbiome_diversity_results.rds
# ============================================================

library(dplyr); library(tidyr); library(ggplot2)
library(survival); library(survminer)
select <- dplyr::select; filter <- dplyr::filter

set.seed(123)
dir.create("figures", showWarnings = FALSE)
dir.create("output",  showWarnings = FALSE)

COL_LOW <- "#4C9A8E"; COL_HIGH <- "#E8A33D"

# Genera taken forward to survival analysis. FDR if anything
# survives it, otherwise the nominally significant ones - which
# must then be described as exploratory.
P_RULE    <- "nominal"    # "fdr" or "nominal"
P_CUT     <- 0.05
MAX_TAXA  <- 6

res   <- readRDS("output/microbiome_diversity_results.rds")
clr   <- res$clr
meta  <- res$meta
da    <- res$da
alpha <- res$alpha

stopifnot(identical(as.character(meta$ColoCare_ID), rownames(clr)))

cat("Cohort:", nrow(clr), "patients,", ncol(clr), "genera\n")
print(table(meta$Onset))

# ============================================================
# 1. Table 1
# ============================================================

t1 <- meta %>%
  transmute(
    Onset,
    `Age at diagnosis (years)` = as.numeric(AgeAtDx3),
    Sex,
    `Tumour stage` = Stage,
    `Tumour site`  = TumorSite,
    `Vital status` = factor(ifelse(OS_event == 1, "Deceased", "Alive"),
                            levels = c("Alive", "Deceased")),
    `Follow-up (years)` = OS_years
  )

if (requireNamespace("gtsummary", quietly = TRUE)) {
  library(gtsummary)

  tab1 <- t1 %>%
    tbl_summary(
      by = Onset,
      missing = "no",
      statistic = list(all_continuous()  ~ "{median} ({p25}, {p75})",
                       all_categorical() ~ "{n} ({p}%)"),
      digits = all_continuous() ~ 1) %>%
    add_p(test = list(all_continuous()  ~ "wilcox.test",
                      all_categorical() ~ "fisher.test")) %>%
    add_overall() %>%
    modify_header(label ~ "**Characteristic**") %>%
    modify_caption(paste0("**Table 1. Characteristics of the ", nrow(meta),
                          " patients with microbiome, metabolomic and ",
                          "inflammatory marker data**"))

  print(tab1)

  if (requireNamespace("flextable", quietly = TRUE)) {
    ft <- as_flex_table(tab1)
    flextable::save_as_docx(ft, path = "output/Table1_microbiome_cohort.docx")
    cat("\nWritten: output/Table1_microbiome_cohort.docx\n")
  }
  saveRDS(tab1, "output/Table1_microbiome.rds")
} else {
  cat("\ninstall.packages('gtsummary') for the formatted table.\n")
  print(summary(t1))
}

# ============================================================
# 2. Select the genera to carry forward
# ============================================================

sel <- if (P_RULE == "fdr") {
  da %>% filter(FDR < P_CUT)
} else {
  da %>% filter(P < P_CUT)
}
sel <- sel %>% arrange(P) %>% slice_head(n = MAX_TAXA)

cat("\n=== Genera taken to survival analysis ===\n")
cat("Rule:", P_RULE, "<", P_CUT, "  Selected:", nrow(sel), "\n")
if (nrow(sel)) {
  print(sel[, c("Genus", "Diff_CLR", "Carriers_Early", "Carriers_Late",
                "P", "FDR")], row.names = FALSE, digits = 3)
} else {
  cat("None. Only alpha diversity is carried forward.\n")
}

if (P_RULE == "nominal") {
  cat("\nNOTE: selected on uncorrected p-values. These survival\n")
  cat("analyses are exploratory and must be reported as such.\n")
}

# ============================================================
# 3. Survival data, stage I-III
# ============================================================

sdat <- meta
sdat$Shannon <- alpha$Shannon[match(sdat$ColoCare_ID, alpha$ColoCare_ID)]
for (g in sel$Genus) sdat[[g]] <- clr[, g]

d3 <- sdat %>% filter(Stage %in% c("Stage I", "Stage II", "Stage III")) %>%
  droplevels()

cat("\nStage I-III:", nrow(d3), "patients,", sum(d3$OS_event), "deaths\n")
cat("All stages :", nrow(sdat), "patients,", sum(sdat$OS_event), "deaths\n")

if (sum(d3$OS_event) < 10)
  cat("\nWARNING: fewer than 10 events. Cox estimates will be unstable.\n")

# ============================================================
# 4. Kaplan-Meier
# ============================================================

km_one <- function(dat, var, label) {
  dat$Grp <- factor(ifelse(dat[[var]] > median(dat[[var]]), "High", "Low"),
                    levels = c("Low", "High"))
  sd_ <- survdiff(Surv(OS_years, OS_event) ~ Grp, data = dat)
  p   <- 1 - pchisq(sd_$chisq, 1)

  fit <- survfit(Surv(OS_years, OS_event) ~ Grp, data = dat)
  pl <- ggsurvplot(fit, data = dat, pval = TRUE, risk.table = TRUE,
                   conf.int = FALSE, palette = c(COL_LOW, COL_HIGH),
                   legend.title = label, legend.labs = c("Low", "High"),
                   xlab = "Time (years)", ylab = "Overall survival probability",
                   title = paste("Overall survival by", label),
                   risk.table.height = 0.3,
                   ggtheme = theme_classic(base_size = 11))

  stem <- paste0("figures/Micro_KM_", gsub("[^A-Za-z0-9]", "_", label))
  png(paste0(stem, ".png"), width = 1700, height = 1900, res = 250)
  print(pl); dev.off()
  pdf(paste0(stem, ".pdf"), width = 6.5, height = 7.5); print(pl); dev.off()

  data.frame(Variable = label, logrank_p = p,
             n = nrow(dat), events = sum(dat$OS_event))
}

km_res <- bind_rows(
  km_one(d3, "Shannon", "Shannon diversity"),
  if (nrow(sel)) bind_rows(lapply(sel$Genus, function(g) km_one(d3, g, g)))
)
cat("\n=== Kaplan-Meier, stage I-III ===\n")
print(km_res, row.names = FALSE, digits = 3)

# ============================================================
# 5. Multivariable Cox
#
# One model per feature, each adjusted for stage, tumour site
# and sex. With this few events a joint model would be
# overfitted, so the features are not modelled together.
# ============================================================

cox_one <- function(dat, var, label) {
  dat$z   <- as.numeric(scale(dat[[var]]))
  dat$Grp <- factor(ifelse(dat[[var]] > median(dat[[var]]), "High", "Low"),
                    levels = c("Low", "High"))

  m_c <- coxph(Surv(OS_years, OS_event) ~ z   + Stage + TumorSite + Sex, dat)
  m_b <- coxph(Surv(OS_years, OS_event) ~ Grp + Stage + TumorSite + Sex, dat)

  grab <- function(m, row, comp) {
    s <- summary(m)
    data.frame(Variable = label, Comparison = comp,
               HR = unname(s$conf.int[row, "exp(coef)"]),
               lo = unname(s$conf.int[row, "lower .95"]),
               hi = unname(s$conf.int[row, "upper .95"]),
               p  = unname(s$coefficients[row, "Pr(>|z|)"]),
               stringsAsFactors = FALSE)
  }
  bind_rows(grab(m_c, "z", "Per 1-SD increase"),
            grab(m_b, "GrpHigh", "High vs low (median split)"))
}

cox_res <- bind_rows(
  cox_one(d3, "Shannon", "Shannon diversity"),
  if (nrow(sel)) bind_rows(lapply(sel$Genus, function(g) cox_one(d3, g, g)))
)

cox_res$HR_CI <- sprintf("%.2f (%.2f-%.2f)", cox_res$HR, cox_res$lo, cox_res$hi)
cox_res$p_lab <- ifelse(cox_res$p < 0.001, "<0.001", sprintf("%.3f", cox_res$p))

cat("\n=== Multivariable Cox, stage I-III ===\n")
cat("Adjusted for tumour stage, tumour site and sex\n\n")
print(cox_res[, c("Variable", "Comparison", "HR_CI", "p_lab")],
      row.names = FALSE)

# Clinical covariates, from the Shannon model, for the forest panel
m_ref <- coxph(Surv(OS_years, OS_event) ~
                 factor(ifelse(Shannon > median(Shannon), "High", "Low")) +
                 Stage + TumorSite + Sex, data = d3)
s_ref <- summary(m_ref)
clin <- lapply(rownames(s_ref$conf.int)[-1], function(r) {
  lab <- if (grepl("^Stage", r)) paste0(sub("^Stage", "", r), " vs Stage I")
         else if (grepl("TumorSite", r)) "Rectal vs Colon"
         else if (grepl("Sex", r)) "Male vs Female" else r
  grp <- if (grepl("^Stage", r)) "Tumour stage"
         else if (grepl("TumorSite", r)) "Tumour site"
         else if (grepl("Sex", r)) "Sex" else r
  data.frame(Variable = grp, Comparison = lab,
             HR = unname(s_ref$conf.int[r, "exp(coef)"]),
             lo = unname(s_ref$conf.int[r, "lower .95"]),
             hi = unname(s_ref$conf.int[r, "upper .95"]),
             p  = unname(s_ref$coefficients[r, "Pr(>|z|)"]),
             stringsAsFactors = FALSE)
}) %>% bind_rows()

# ============================================================
# 6. Forest plot, same layout as the DIABLO and MOFA figures
# ============================================================

fo <- bind_rows(
  cox_res %>% filter(Comparison == "Per 1-SD increase") %>%
    mutate(Group = "Microbiome feature\ncontinuous") %>%
    select(Group, Variable, Comparison, HR, lo, hi, p),
  cox_res %>% filter(Comparison != "Per 1-SD increase") %>%
    mutate(Group = "Microbiome feature\nmedian split") %>%
    select(Group, Variable, Comparison, HR, lo, hi, p),
  clin %>% mutate(Group = "Clinical\ncovariates") %>%
    select(Group, Variable, Comparison, HR, lo, hi, p)
)

fo$Group <- factor(fo$Group,
                   levels = c("Microbiome feature\ncontinuous",
                              "Microbiome feature\nmedian split",
                              "Clinical\ncovariates"))
fo$Label <- ifelse(fo$Group == "Clinical\ncovariates",
                   paste0(fo$Variable, ": ", fo$Comparison), fo$Variable)
fo$Label <- factor(fo$Label, levels = rev(unique(fo$Label)))
fo$txt <- paste0(sprintf("%.2f", fo$HR), " (", sprintf("%.2f", fo$lo), "-",
                 sprintf("%.2f", fo$hi), ")   p = ",
                 ifelse(fo$p < 0.001, "<0.001", sprintf("%.3f", fo$p)))

x_text <- max(fo$hi, na.rm = TRUE) * 1.35
x_lim  <- c(min(fo$lo, na.rm = TRUE) * 0.7, x_text * 9)

p_for <- ggplot(fo, aes(HR, Label)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.18,
                 linewidth = 0.5, colour = "grey25") +
  geom_point(size = 2.5, colour = "grey15") +
  geom_text(aes(x = x_text, label = txt), hjust = 0, size = 2.8) +
  facet_grid(Group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_x_log10(limits = x_lim,
                breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 8, 16),
                labels = c("0.1","0.25","0.5","1","2","4","8","16")) +
  labs(title = paste0("Multivariable Cox regression, stage I-III (n = ",
                      nrow(d3), ", ", sum(d3$OS_event), " deaths)"),
       x = "Hazard ratio (log scale)", y = NULL) +
  theme_bw(base_size = 10) +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.grid.major.x = element_line(colour = "grey92", linewidth = 0.3),
        panel.border = element_rect(colour = "grey70", linewidth = 0.4),
        strip.placement = "outside",
        strip.background.y = element_rect(fill = "grey92", colour = "grey70"),
        strip.text.y.left = element_text(angle = 0, size = 8, face = "bold"),
        axis.text.y = element_text(size = 8.5),
        plot.title = element_text(face = "bold", size = 11, hjust = 0.5))

h <- 2.2 + 0.32 * nrow(fo)
ggsave("figures/Micro_forest_survival.png", p_for, width = 9.5, height = h, dpi = 600)
ggsave("figures/Micro_forest_survival.pdf", p_for, width = 9.5, height = h)

# ============================================================
# 7. Proportional hazards check
# ============================================================

cat("\n=== Proportional hazards (Shannon model) ===\n")
print(cox.zph(m_ref))

# ============================================================
# 8. Save
# ============================================================

write.csv(cox_res[, c("Variable","Comparison","HR_CI","p_lab")],
          "output/microbiome_cox_results.csv", row.names = FALSE)
write.csv(km_res, "output/microbiome_km_results.csv", row.names = FALSE)

saveRDS(list(table1_data = t1, selected = sel, km = km_res,
             cox = cox_res, clinical = clin, survdata = d3),
        "output/microbiome_survival_results.rds")

cat("\n============================================\n")
cat("Table 1 : output/Table1_microbiome_cohort.docx\n")
cat("Figures : figures/Micro_KM_*, Micro_forest_survival\n")
cat("Tables  : output/microbiome_cox_results.csv, _km_results.csv\n")
cat("============================================\n")
