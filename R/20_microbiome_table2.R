# ============================================================
# 25_table_microbiome_cohort.R
# Table 2: characteristics of the patients with cytokine,
# metabolomic AND microbiome data.
#
# Clinical variables are re-derived from the source file and
# cross-checked against the stored metadata, so a mismatch is
# reported rather than silently carried forward.
# ============================================================

library(dplyr)
select <- dplyr::select; filter <- dplyr::filter

dir.create("output", showWarnings = FALSE)

# ============================================================
# 1. The microbiome cohort
# ============================================================

micro <- readRDS("output/microbiome_prepared.rds")
ids   <- as.character(micro$meta$ColoCare_ID)

cat("Microbiome cohort:", length(ids), "patients\n")
stopifnot(!anyDuplicated(ids), !anyNA(ids), nzchar(ids))
cat("IDs unique and complete: OK\n")

# ============================================================
# 2. Clinical data, re-derived from the source
# ============================================================

src <- readRDS("output/met_cy_log2.rds")
src$ColoCare_ID <- as.character(src$ColoCare_ID)

stopifnot(!anyDuplicated(src$ColoCare_ID))

missing <- setdiff(ids, src$ColoCare_ID)
if (length(missing))
  stop("These microbiome IDs are not in met_cy_log2.rds:\n  ",
       paste(missing, collapse = ", "))
cat("All microbiome IDs found in the clinical source: OK\n")

cl <- src[match(ids, src$ColoCare_ID), ]
stopifnot(identical(as.character(cl$ColoCare_ID), ids))
cat("Row order aligned to the microbiome cohort: OK\n")

# Codings, as verified for this dataset:
#   a_gender          1 = Female, 2 = Male
#   stage_at_dx_new   1-4 = stage I-IV
#   rectum            0 = Colon, 1 = Rectum
#   o_vital_status    0 = Alive, 1 = Deceased
dat <- data.frame(
  ColoCare_ID = ids,
  Age   = as.numeric(cl$AgeAtDx3),
  Sex   = factor(as.numeric(cl$a_gender), levels = c(1, 2),
                 labels = c("Female", "Male")),
  Stage = factor(as.numeric(cl$stage_at_dx_new), levels = 1:4,
                 labels = c("I", "II", "III", "IV")),
  Site  = factor(as.numeric(cl$rectum), levels = c(0, 1),
                 labels = c("Colon", "Rectum")),
  Vital = factor(as.numeric(cl$o_vital_status), levels = c(0, 1),
                 labels = c("Alive", "Deceased")),
  stringsAsFactors = FALSE)

dat$Onset <- factor(ifelse(dat$Age < 50, "Early-onset CRC", "Late-onset CRC"),
                    levels = c("Early-onset CRC", "Late-onset CRC"))

# ------------------------------------------------------------
# Cross-check against the stored metadata
# ------------------------------------------------------------

m <- micro$meta
chk <- data.frame(
  variable = c("Age", "Sex", "Stage", "Site", "Onset"),
  agrees = c(
    isTRUE(all.equal(dat$Age, as.numeric(m$AgeAtDx3))),
    all(as.character(dat$Sex)  == as.character(m$Sex)),
    all(paste("Stage", dat$Stage) == as.character(m$Stage)),
    all(as.character(dat$Site) == as.character(m$TumorSite)),
    all((dat$Age < 50) == (as.character(m$Onset) == "Early"))
  ))
cat("\n--- Cross-check against stored metadata ---\n")
print(chk, row.names = FALSE)
if (any(!chk$agrees))
  warning("A clinical variable disagrees between the source file and the ",
          "stored metadata. Resolve before using this table.")

# Missing values
cat("\nMissing values per variable:\n")
print(colSums(is.na(dat[, c("Age", "Sex", "Stage", "Site", "Vital")])))

cat("\nGroup sizes:\n"); print(table(dat$Onset))

# ============================================================
# 3. Table
# ============================================================

tab_dat <- dat %>%
  transmute(
    Onset,
    `Age at diagnosis` = Age,
    `Sex`              = Sex,
    `Tumor stage`      = Stage,
    `Tumor site`       = Site,
    `Vital status`     = Vital)

if (requireNamespace("gtsummary", quietly = TRUE)) {
  library(gtsummary)

  n_e <- sum(dat$Onset == "Early-onset CRC")
  n_l <- sum(dat$Onset == "Late-onset CRC")

  tab <- tab_dat %>%
    tbl_summary(
      by = Onset,
      missing = "no",
      statistic = list(all_continuous()  ~ "{mean} ± {sd}",
                       all_categorical() ~ "{n} ({p}%)"),
      digits = list(all_continuous()  ~ 1,
                    all_categorical() ~ c(0, 1))) %>%
    add_p(test = list(all_continuous()  ~ "wilcox.test",
                      all_categorical() ~ "fisher.test"),
          pvalue_fun = function(x) style_pvalue(x, digits = 1)) %>%
    modify_header(label ~ "**Characteristic**") %>%
    modify_caption(paste0(
      "**Table 2. Demographic and clinical characteristics of the cohort ",
      "with available cytokine, metabolomic, and microbiome data**")) %>%
    modify_footnote(all_stat_cols() ~ "Mean ± SD; n (%)") %>%
    modify_table_styling(
      columns = p.value,
      footnote = "Wilcoxon rank sum test; Fisher's exact test")

  print(tab)

  if (requireNamespace("flextable", quietly = TRUE)) {
    ft <- gtsummary::as_flex_table(tab)
    ft <- flextable::add_footer_lines(ft, values = c(
      "CRC = colorectal cancer.",
      "Data are presented as mean ± standard deviation or number (percentage).",
      paste("Early-onset colorectal cancer was defined as age at diagnosis",
            "<50 years; late-onset colorectal cancer as ≥50 years."),
      paste("P-values were calculated using the Wilcoxon rank-sum test for age",
            "and Fisher's exact test for categorical variables.")))
    ft <- flextable::fontsize(ft, size = 9, part = "footer")
    flextable::save_as_docx(ft, path = "output/Table2_microbiome_cohort.docx")
    cat("\nWritten: output/Table2_microbiome_cohort.docx\n")
  }

  saveRDS(tab, "output/Table2_microbiome.rds")

  # Plain-text version, for checking the numbers by eye
  cat("\n--- Numbers behind the table ---\n")
  cat(sprintf("Age, mean (SD): Early %.1f (%.1f)   Late %.1f (%.1f)\n",
              mean(dat$Age[dat$Onset == "Early-onset CRC"]),
              sd(dat$Age[dat$Onset   == "Early-onset CRC"]),
              mean(dat$Age[dat$Onset == "Late-onset CRC"]),
              sd(dat$Age[dat$Onset   == "Late-onset CRC"])))
  for (v in c("Sex", "Stage", "Site", "Vital")) {
    cat("\n", v, ":\n", sep = "")
    print(table(dat[[v]], dat$Onset))
    print(round(100 * prop.table(table(dat[[v]], dat$Onset), 2), 1))
  }

} else {
  cat("\ninstall.packages(c('gtsummary','flextable'))\n")
}

write.csv(dat, "output/microbiome_cohort_clinical.csv", row.names = FALSE)
cat("\nPatient-level data: output/microbiome_cohort_clinical.csv\n")
