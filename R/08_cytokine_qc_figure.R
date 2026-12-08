# =============================================================
# 11_cytokine_qc_figure.R
# Project: Multi-omics analysis of colorectal cancer age at onset
#
# Supplementary figure: quality control of the serum inflammatory
# marker measurements.
#
# Every (patient, analyte) measurement is assigned to exactly one
# category:
#
#   Above detection  - flagged above the upper limit of detection
#   Below detection  - flagged below the lower limit of detection
#   Singlet          - one of the two replicates failed
#   Lost             - discarded by the laboratory, or lost to
#                      assay error (blank with no flag)
#   Duplicate        - valid duplicate measurement
#
# Where a measurement carries more than one flag, precedence is
# Lost > Above detection > Below detection > Singlet, matching the
# order in which the QC rules were applied in script 04.
# =============================================================

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)

# ---- SETTINGS -----------------------------------------------
cyto_file <- "~/Desktop/cytokines_metaboCCC_CAW (1).xlsx"

# "cohort" = the 279 patients analysed
# "assay"  = all 368 patients measured
scope <- "cohort"
# -------------------------------------------------------------

dir.create("figures", showWarnings = FALSE)
dir.create("output",  showWarnings = FALSE)


# =============================================================
# 1. ANALYTES
# =============================================================
limits <- data.frame(
  Analyte = c("IL-6",  "IL-8",  "MCP-1", "SDF1-a", "TNF-a"),
  column  = c("IL6",   "IL8",   "MCP1",  "SDF1a",  "TNFa"),
  label   = c("IL-6",  "IL-8",  "MCP-1", "SDF1-α", "TNF-α"),
  stringsAsFactors = FALSE
)


# =============================================================
# 2. READ THE WORKBOOK
# =============================================================
conc  <- as.data.frame(read_excel(cyto_file, sheet = "Sheet 1"))
below <- as.data.frame(read_excel(cyto_file, sheet = "Below Curve"))
above <- as.data.frame(read_excel(cyto_file, sheet = "Above curve"))
disc  <- as.data.frame(read_excel(cyto_file, sheet = "Discarded Samples"))
sing  <- as.data.frame(read_excel(cyto_file, sheet = "Singlet"))

names(conc) <- sub("^LBL_", "", names(conc))
conc$ColoCare_ID <- as.character(conc$ColoCare_ID)


# =============================================================
# 3. RESTRICT TO THE CHOSEN SCOPE
# =============================================================
if (scope == "cohort") {
  met_cy <- readRDS("output/met_cy_final.rds")
  keep_ids <- as.character(met_cy$ColoCare_ID)
  scope_label <- paste0("n = ", length(keep_ids), " patients analysed")
} else {
  keep_ids <- conc$ColoCare_ID
  scope_label <- paste0("n = ", length(keep_ids), " patients measured")
}

conc <- conc[conc$ColoCare_ID %in% keep_ids, ]

cat("Scope:", scope, "-", nrow(conc), "patients\n\n")


# =============================================================
# 4. CLASSIFY EVERY MEASUREMENT
# =============================================================
qc_long <- lapply(seq_len(nrow(limits)), function(i) {

  analyte <- limits$Analyte[i]
  col     <- limits$column[i]

  ids_below <- as.character(below$ColoCare_ID[below$Analyte == analyte])
  ids_above <- as.character(above$ColoCare_ID[above$Analyte == analyte])
  ids_disc  <- as.character(disc$ColoCare_ID[disc$Analyte  == analyte])
  ids_sing  <- as.character(sing$ColoCare_ID[sing$Analyte  == analyte])

  value <- suppressWarnings(as.numeric(as.character(conc[[col]])))

  category <- dplyr::case_when(
    conc$ColoCare_ID %in% ids_disc  ~ "Lost",
    conc$ColoCare_ID %in% ids_above ~ "Above detection",
    conc$ColoCare_ID %in% ids_below ~ "Below detection",
    conc$ColoCare_ID %in% ids_sing  ~ "Singlet",
    is.na(value)                    ~ "Lost",   # blank with no flag
    TRUE                            ~ "Duplicate"
  )

  data.frame(
    ColoCare_ID = conc$ColoCare_ID,
    Analyte     = limits$label[i],
    Category    = category,
    stringsAsFactors = FALSE
  )
}) %>% bind_rows()

# Every measurement must land in exactly one category
stopifnot(nrow(qc_long) == nrow(conc) * nrow(limits))
stopifnot(!any(is.na(qc_long$Category)))


# =============================================================
# 5. SUMMARISE
# =============================================================
qc_summary <- qc_long %>%
  count(Analyte, Category) %>%
  group_by(Analyte) %>%
  mutate(pct = 100 * n / sum(n)) %>%
  ungroup()

cat("--- Counts ---\n")
print(qc_summary %>%
        select(Analyte, Category, n) %>%
        pivot_wider(names_from = Category, values_from = n, values_fill = 0),
      n = 20)

cat("\n--- Percentages ---\n")
print(qc_summary %>%
        mutate(pct = round(pct, 1)) %>%
        select(Analyte, Category, pct) %>%
        pivot_wider(names_from = Category, values_from = pct, values_fill = 0),
      n = 20)
cat("\n")

write.csv(qc_summary, "output/cytokine_QC_overview.csv", row.names = FALSE)


# =============================================================
# 6. FIGURE
# =============================================================
# Stacking order: valid measurements at the bottom, problems above.
cat_levels <- c("Above detection", "Below detection", "Duplicate",
                "Lost", "Singlet")

qc_summary$Category <- factor(qc_summary$Category, levels = cat_levels)
qc_summary$Analyte  <- factor(qc_summary$Analyte, levels = limits$label)

qc_colors <- c(
  "Above detection" = "#8DA0CB",
  "Below detection" = "#E78AC3",
  "Duplicate"       = "#66C2A5",
  "Lost"            = "#C9252C",
  "Singlet"         = "#FC8D62"
)

p_qc <- ggplot(qc_summary, aes(x = Analyte, y = pct, fill = Category)) +

  geom_col(width = 0.7) +

  scale_fill_manual(values = qc_colors, name = NULL) +

  scale_y_continuous(
    breaks = seq(0, 100, 25),
    labels = function(x) paste0(x, "%"),
    expand = expansion(mult = c(0, 0.02))
  ) +

  labs(
    title = "Cytokine assay quality-control overview",
    x = NULL, y = "Samples (%)"
  ) +

  theme_classic(base_size = 12) +
  theme(
    plot.title   = element_text(face = "bold", hjust = 0.5,
                                margin = margin(b = 10)),
    axis.text.x  = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y  = element_text(color = "black"),
    axis.title.y = element_text(margin = margin(r = 8)),
    legend.position = "right",
    legend.key.size = unit(0.8, "lines")
  )

ggsave("figures/FigureS1_cytokine_QC.png", p_qc,
       width = 8, height = 5.5, dpi = 600)
ggsave("figures/FigureS1_cytokine_QC.pdf", p_qc,
       width = 8, height = 5.5)

print(p_qc)


# =============================================================
# 7. NUMBERS FOR THE FIGURE LEGEND
# =============================================================
cat("--- For the figure legend ---\n")
cat(scope_label, "\n\n")

dup <- qc_summary %>% filter(Category == "Duplicate")
cat("Valid duplicate measurements: ",
    sprintf("%.1f%% to %.1f%%", min(dup$pct), max(dup$pct)),
    " across analytes\n", sep = "")

bd <- qc_summary %>% filter(Category == "Below detection") %>% arrange(-pct)
if (nrow(bd) > 0) {
  cat("Below detection, highest: ",
      paste(sprintf("%s (%.1f%%)", bd$Analyte[1:min(2, nrow(bd))],
                    bd$pct[1:min(2, nrow(bd))]), collapse = ", "), "\n", sep = "")
}

sg <- qc_summary %>% filter(Category == "Singlet")
cat("Singlet measurements: ",
    sprintf("%.1f%% to %.1f%%", min(sg$pct), max(sg$pct)), "\n", sep = "")

cat("\nSaved:\n")
cat("  figures/FigureS1_cytokine_QC.png / .pdf\n")
cat("  output/cytokine_QC_overview.csv\n")
