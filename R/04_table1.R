# =============================================================
# 05_table1.R
# Project: Multi-omics analysis of colorectal cancer age at onset
#
# Builds Table 1 (patient demographic and clinical characteristics)
# by age at onset, and saves it as Word and Excel.
#
# Expected: n = 279  (39 early-onset, 240 late-onset)
# =============================================================

library(dplyr)
library(gtsummary)
library(flextable)
library(officer)

met_cy <- readRDS("output/met_cy_final.rds")

cat("Patients:", nrow(met_cy), "\n")
print(table(met_cy$Age_Group))
cat("\n")


# =============================================================
# 1. LABEL THE CLINICAL VARIABLES
# =============================================================
# Codings verified against the data:
#   a_gender          1 = Female, 2 = Male
#   rectum            0 = Colon,  1 = Rectum
#   o_vital_status    0 = Alive,  1 = Deceased
#   stage_at_dx_new   1 = I, 2 = II, 3 = III, 4 = IV   (0 excluded earlier)

tab_data <- met_cy %>%
  mutate(
    AgeAtDx3 = as.numeric(AgeAtDx3),

    Sex = factor(a_gender,
                 levels = c(1, 2),
                 labels = c("Female", "Male")),

    Stage = factor(stage_at_dx_new,
                   levels = c(1, 2, 3, 4),
                   labels = c("I", "II", "III", "IV")),

    Site = factor(rectum,
                  levels = c(0, 1),
                  labels = c("Colon", "Rectum")),

    Vital = factor(o_vital_status,
                   levels = c(0, 1),
                   labels = c("Alive", "Deceased"))
  )

# ---- Check nothing became NA through mis-coding ----
cat("--- NA check after labelling (all should be 0) ---\n")
print(sapply(tab_data[, c("Sex", "Stage", "Site", "Vital")],
             function(x) sum(is.na(x))))
cat("\n")


# =============================================================
# 2. BUILD THE TABLE
# =============================================================
table1 <- tab_data %>%
  select(Age_Group, AgeAtDx3, Sex, Stage, Site, Vital) %>%
  tbl_summary(
    by = Age_Group,

    label = list(
      AgeAtDx3 ~ "Age at diagnosis",
      Sex      ~ "Sex",
      Stage    ~ "Tumor stage",
      Site     ~ "Tumor site",
      Vital    ~ "Vital status"
    ),

    statistic = list(
      AgeAtDx3          ~ "{mean} ± {sd}",
      all_categorical() ~ "{n} ({p}%)"
    ),

    digits = list(
      AgeAtDx3          ~ 1,
      all_categorical() ~ c(0, 0)
    ),

    missing = "no"
  ) %>%

  add_p(
    test = list(
      AgeAtDx3 ~ "wilcox.test",
      Sex      ~ "fisher.test",
      Stage    ~ "fisher.test",
      Site     ~ "fisher.test",
      Vital    ~ "fisher.test"
    ),
    pvalue_fun = function(x) style_pvalue(x, digits = 2)
  ) %>%

  modify_header(
    label   ~ "**Characteristic**",
    stat_1  ~ "**Early-onset CRC**  \nN = {n}",
    stat_2  ~ "**Late-onset CRC**  \nN = {n}",
    p.value ~ "**p-value**"
  ) %>%

  bold_labels()

print(table1)


# =============================================================
# 3. SAVE AS WORD
# =============================================================
table1_ft <- as_flex_table(table1)

table1_ft <- add_footer_lines(
  table1_ft,
  values = c(
    "CRC = colorectal cancer.",
    "Data are presented as mean ± standard deviation or number (percentage).",
    "Early-onset colorectal cancer was defined as age at diagnosis <50 years; late-onset colorectal cancer was defined as age at diagnosis ≥50 years.",
    "P-values were calculated using the Wilcoxon rank-sum test for continuous variables and Fisher's exact test for categorical variables."
  )
)

table1_ft <- fontsize(table1_ft, size = 9, part = "footer")
table1_ft <- italic(table1_ft, part = "footer")
table1_ft <- autofit(table1_ft)

save_as_docx("Table 1" = table1_ft, path = "output/Table1_EOCRC_LOCRC.docx")

# Also save as a plain table for checking
write.csv(as_tibble(table1), "output/Table1_EOCRC_LOCRC.csv", row.names = FALSE)

cat("\nSaved:\n")
cat("  output/Table1_EOCRC_LOCRC.docx\n")
cat("  output/Table1_EOCRC_LOCRC.csv\n")


# =============================================================
# 4. RAW COUNTS, FOR CHECKING AGAINST THE FORMATTED TABLE
# =============================================================
cat("\n--- Raw counts by group ---\n")
for (v in c("Sex", "Stage", "Site", "Vital")) {
  cat("\n", v, ":\n", sep = "")
  print(table(tab_data[[v]], tab_data$Age_Group))
}

cat("\nAge at diagnosis:\n")
print(tapply(tab_data$AgeAtDx3, tab_data$Age_Group,
             function(x) sprintf("%.1f ± %.1f", mean(x), sd(x))))
