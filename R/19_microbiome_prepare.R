# ============================================================
# 19_microbiome_prepare.R
# 16S processing to a genus table, matched to the prepared
# metabolite and cytokine data.
#
# Settings follow the pipeline used for the earlier 16S
# analysis of this cohort, so the two papers stay consistent:
#   - samples dropped only if empty (>= 1 read)
#   - genus level, unassigned ASVs pooled as "Unclassified"
#   - prevalence >= 10% within the matched cohort
#   - CLR with a pseudocount of 0.5 on counts, then z-scaling
#   - SILVA 138.1 via dada2::assignTaxonomy
#
# Input : data/Untrimmed_seqtab_center7_1.rds
#         data/silva_nr99_v138.1_train_set.fa.gz
#         output/met_cy_log2.rds
# ============================================================

library(dada2); library(dplyr); library(tidyr); library(ggplot2)
select <- dplyr::select; filter <- dplyr::filter

set.seed(123)
dir.create("output",  showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

SEQTAB_FILE <- "data/Untrimmed_seqtab_center7_1.rds"
SILVA_TRAIN <- "data/silva_nr99_v138.1_train_set.fa.gz"

LEN_MIN    <- 440    # retains both length modes; ~99% of reads
LEN_MAX    <- 470
MIN_READS  <- 1000   # minimum sequencing depth per sample
PREVALENCE <- 0.10
PSEUDO     <- 0.5

# Taxonomy is assigned in batches with limited threads. This is
# a memory accommodation only - assignTaxonomy classifies each
# sequence independently, so batching gives identical results.
TAX_CHUNK   <- 2000
TAX_THREADS <- 2

track <- data.frame()
add_step <- function(label, m) {
  track <<- rbind(track, data.frame(step = label, samples = nrow(m),
                                    features = ncol(m), reads = sum(m)))
}

# ============================================================
# 1. Load
# ============================================================

seqtab <- readRDS(SEQTAB_FILE)
cat("Raw sequence table:", nrow(seqtab), "samples x", ncol(seqtab), "ASVs\n")
cat("Total reads:", format(sum(seqtab), big.mark = ","), "\n")
add_step("raw", seqtab)

len_tab <- data.frame(length = nchar(colnames(seqtab)),
                      reads  = colSums(seqtab)) %>%
  group_by(length) %>% summarise(reads = sum(reads), .groups = "drop")

p_len <- ggplot(len_tab, aes(length, reads)) +
  geom_col(width = 1, fill = "grey35") +
  geom_vline(xintercept = c(LEN_MIN, LEN_MAX), linetype = "dashed",
             colour = "#C44E52") +
  labs(title = "ASV length distribution, weighted by read count",
       subtitle = paste0("Retained window: ", LEN_MIN, "-", LEN_MAX, " bp"),
       x = "ASV length (bp)", y = "Reads") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

ggsave("figures/S_ASV_length_distribution.png", p_len, width = 7, height = 4, dpi = 600)
ggsave("figures/S_ASV_length_distribution.pdf", p_len, width = 7, height = 4)

# ============================================================
# 2. Length filter
# ============================================================

keep_len   <- nchar(colnames(seqtab)) >= LEN_MIN &
              nchar(colnames(seqtab)) <= LEN_MAX
seqtab_len <- seqtab[, keep_len, drop = FALSE]

cat("\nAfter length filter:", ncol(seqtab_len), "ASVs,",
    sprintf("%.2f%%", 100 * sum(seqtab_len) / sum(seqtab)), "of reads\n")
add_step(paste0("length ", LEN_MIN, "-", LEN_MAX), seqtab_len)

# ============================================================
# 3. Chimera removal
# ============================================================

if (file.exists("output/seqtab_nochim.rds")) {
  cat("\nReusing output/seqtab_nochim.rds\n")
  seqtab_nochim <- readRDS("output/seqtab_nochim.rds")
} else {
  seqtab_nochim <- removeBimeraDenovo(seqtab_len, method = "consensus",
                                      multithread = TRUE, verbose = TRUE)
  saveRDS(seqtab_nochim, "output/seqtab_nochim.rds")
}

cat("\nNon-chimeric ASVs:", ncol(seqtab_nochim), "\n")
cat("Reads retained:",
    sprintf("%.2f%%", 100 * sum(seqtab_nochim) / sum(seqtab_len)), "\n")
add_step("non-chimeric", seqtab_nochim)

# ============================================================
# 4. Taxonomy, SILVA 138.1
# ============================================================

if (file.exists("output/taxa.rds")) {
  cat("\nReusing output/taxa.rds\n")
  taxa <- readRDS("output/taxa.rds")
} else {
  if (!file.exists(SILVA_TRAIN))
    stop("SILVA training set not found at ", SILVA_TRAIN,
         "\nDownload from https://zenodo.org/records/4587955")

  seqs   <- colnames(seqtab_nochim)
  chunks <- split(seqs, ceiling(seq_along(seqs) / TAX_CHUNK))
  cat("\nAssigning taxonomy:", length(seqs), "ASVs in",
      length(chunks), "batches\n")

  tax_list <- vector("list", length(chunks))
  for (i in seq_along(chunks)) {
    cat("  batch", i, "of", length(chunks), "... ")
    t0 <- Sys.time()
    set.seed(123 + i)
    tax_list[[i]] <- assignTaxonomy(chunks[[i]], SILVA_TRAIN,
                                    multithread = TAX_THREADS)
    cat(round(difftime(Sys.time(), t0, units = "mins"), 1), "min\n")
    saveRDS(tax_list, "output/taxa_partial.rds")
    gc()
  }

  taxa <- do.call(rbind, tax_list)
  taxa <- taxa[seqs, , drop = FALSE]
  saveRDS(taxa, "output/taxa.rds")
  if (file.exists("output/taxa_partial.rds")) unlink("output/taxa_partial.rds")
}

stopifnot(identical(rownames(taxa), colnames(seqtab_nochim)))

cat("\nAssignment rate by rank:\n")
for (r in colnames(taxa))
  cat(sprintf("  %-8s %5.1f%%\n", r, 100 * mean(!is.na(taxa[, r]))))

# ============================================================
# 5. Remove non-target sequences
# ============================================================

tax_df <- as.data.frame(taxa, stringsAsFactors = FALSE)

is_bact   <- !is.na(tax_df$Kingdom) & tax_df$Kingdom == "Bacteria"
is_chloro <- !is.na(tax_df$Order)   & tax_df$Order   == "Chloroplast"
is_mito   <- !is.na(tax_df$Family)  & tax_df$Family  == "Mitochondria"
keep_tax  <- is_bact & !is_chloro & !is_mito

cat("\nRemoved:", sum(!is_bact), "non-bacterial,", sum(is_chloro),
    "chloroplast,", sum(is_mito), "mitochondrial ASVs\n")

seqtab_clean <- seqtab_nochim[, keep_tax, drop = FALSE]
tax_clean    <- tax_df[keep_tax, , drop = FALSE]
add_step("bacterial only", seqtab_clean)

# ============================================================
# 6. Collapse to genus
#
# Unassigned ASVs are pooled as "Unclassified", matching the
# earlier analysis. This is a single composite feature and is
# not interpreted as a taxon.
# ============================================================

genus_of <- tax_clean$Genus
genus_of[is.na(genus_of) | !nzchar(trimws(genus_of))] <- "Unclassified"
genus_of <- trimws(genus_of)

cat("\nASVs pooled as Unclassified:", sum(genus_of == "Unclassified"),
    sprintf("(%.1f%% of reads)",
            100 * sum(seqtab_clean[, genus_of == "Unclassified"]) /
                  sum(seqtab_clean)), "\n")

genus_counts <- t(rowsum(t(seqtab_clean), group = genus_of))
genus_counts <- genus_counts[, order(colnames(genus_counts)), drop = FALSE]

cat("Genera after collapsing:", ncol(genus_counts), "\n")
add_step("genus level", genus_counts)
saveRDS(genus_counts, "output/genus_counts_all.rds")

# ============================================================
# 7. Drop empty samples
# ============================================================

depth <- rowSums(genus_counts)
cat("\nReads per sample:\n"); print(summary(depth))

dropped <- rownames(genus_counts)[depth < MIN_READS]
if (length(dropped)) {
  cat("Dropped below", MIN_READS, "reads (n =", length(dropped), "):",
      paste(dropped, collapse = ", "), "\n")
}
genus_counts <- genus_counts[depth >= MIN_READS, , drop = FALSE]
add_step(paste0("depth >= ", MIN_READS), genus_counts)

p_depth <- ggplot(data.frame(depth = rowSums(genus_counts)), aes(depth)) +
  geom_histogram(bins = 30, fill = "grey35") +
  scale_x_log10() +
  labs(title = "Sequencing depth per sample",
       x = "Reads (log scale)", y = "Samples") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5))

ggsave("figures/S_sequencing_depth.png", p_depth, width = 6, height = 4, dpi = 600)
ggsave("figures/S_sequencing_depth.pdf", p_depth, width = 6, height = 4)

# ============================================================
# 8. Match to the metabolite and cytokine cohort
# ============================================================

met_cy <- readRDS("output/met_cy_log2.rds")
met_cy$ColoCare_ID <- as.character(met_cy$ColoCare_ID)

shared <- intersect(rownames(genus_counts), met_cy$ColoCare_ID)
cat("\nMicrobiome samples :", nrow(genus_counts), "\n")
cat("Met/cyto cohort    :", nrow(met_cy), "\n")
cat("Shared             :", length(shared), "   (expected: 100)\n")

genus_counts <- genus_counts[shared, , drop = FALSE]
meta <- met_cy[match(shared, met_cy$ColoCare_ID), ]
stopifnot(identical(as.character(meta$ColoCare_ID), shared))

meta$Onset <- factor(ifelse(as.numeric(meta$AgeAtDx3) < 50, "Early", "Late"),
                     levels = c("Early", "Late"))
cat("\nAge groups:\n"); print(table(meta$Onset))

# ============================================================
# 9. Prevalence filter within the matched cohort
# ============================================================

prevalence <- colMeans(genus_counts > 0)
keep_genus <- prevalence >= PREVALENCE & colSums(genus_counts) > 0

write.csv(data.frame(Genus = colnames(genus_counts),
                     prevalence = round(prevalence, 3),
                     total_reads = colSums(genus_counts),
                     retained = keep_genus),
          "output/genus_prevalence_audit.csv", row.names = FALSE)

genus_filt <- genus_counts[, keep_genus, drop = FALSE]
cat("\nGenera at >=", PREVALENCE * 100, "% prevalence:", ncol(genus_filt),
    "of", ncol(genus_counts), "   (expected: 102)\n")
add_step("matched + prevalence", genus_filt)

# ============================================================
# 10. Relative abundance and CLR
# ============================================================

rel <- sweep(genus_filt, 1, rowSums(genus_filt), "/")
stopifnot(all(abs(rowSums(rel) - 1) < 1e-8))

logc <- log(genus_filt + PSEUDO)
clr  <- sweep(logc, 1, rowMeans(logc), "-")

sds <- apply(clr, 2, sd)
if (any(sds == 0)) {
  cat("Dropping", sum(sds == 0), "invariant genera\n")
  clr <- clr[, sds > 0, drop = FALSE]
}
clr_scaled <- scale(clr)
stopifnot(all(is.finite(clr_scaled)))

cat("\nFinal microbiome block:", nrow(clr), "samples x", ncol(clr), "genera\n")

# ============================================================
# 11. Save
# ============================================================

micro <- list(counts = genus_filt, rel = rel, clr = clr,
              clr_scaled = clr_scaled, meta = meta,
              taxonomy = tax_clean, track = track,
              settings = list(len_min = LEN_MIN, len_max = LEN_MAX,
                              min_reads = MIN_READS,
                              prevalence = PREVALENCE,
                              pseudocount = PSEUDO,
                              reference = "SILVA 138.1"))

saveRDS(micro, "output/microbiome_prepared.rds")
write.csv(track, "output/microbiome_read_tracking.csv", row.names = FALSE)

cat("\n=== Read tracking ===\n"); print(track)

cat("\n--- Checks against the earlier analysis ---\n")
cat("  patients:", nrow(clr), "vs 100 ->",
    ifelse(nrow(clr) == 100, "match", "DIFFERS"), "\n")
cat("  genera  :", ncol(clr), "vs 102 ->",
    ifelse(ncol(clr) == 102, "match", "DIFFERS"), "\n")
cat("\nSaved: output/microbiome_prepared.rds\n")
