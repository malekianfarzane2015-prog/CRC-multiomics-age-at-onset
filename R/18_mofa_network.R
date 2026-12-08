# ============================================================
# 19d_network.R
# MOFA Factor 8 feature correlation network
#
# Avoids the ggraph/ggplot2 incompatibility by drawing edges
# with geom_edge_link0 in two fixed-colour layers rather than
# mapping colour through aes().
#
# Falls back to base igraph plotting if ggraph still objects.
# ============================================================

library(dplyr); library(ggplot2)
select <- dplyr::select; filter <- dplyr::filter

if (!exists("TOP")) TOP <- "Factor8"

if (!exists("w")) {
  p <- c("MOFA_final_weights.rds", "output/MOFA_final_weights.rds",
         "output/MOFA_final_weights.rds")
  w <- readRDS(p[file.exists(p)][1])
}

met_cy <- readRDS(if (file.exists("output/met_cy_log2.rds"))
                    "output/met_cy_log2.rds" else "met_cy_log2.rds")

dir.create("figures", showWarnings = FALSE)

N_FEAT <- 25
THR    <- 0.2

feats   <- w %>% arrange(desc(abs(value))) %>% slice_head(n = N_FEAT)
present <- as.character(feats$feature[feats$feature %in% names(met_cy)])
blocks  <- as.character(feats$view[match(present, feats$feature)])
wts     <- feats$value[match(present, feats$feature)]

cat("Features in the network:", length(present), "\n")

X <- as.matrix(met_cy[, present, drop = FALSE])
storage.mode(X) <- "double"
cm <- cor(X, method = "spearman", use = "pairwise.complete.obs")

idx <- which(upper.tri(cm) & abs(cm) >= THR, arr.ind = TRUE)
el  <- data.frame(from = colnames(cm)[idx[, "row"]],
                  to   = colnames(cm)[idx[, "col"]],
                  r    = as.numeric(cm[idx]),
                  stringsAsFactors = FALSE)

cat("Edges at |r| >=", THR, ":", nrow(el), "\n")

verts <- data.frame(name = present, Block = blocks,
                    Weight = wts, stringsAsFactors = FALSE)
stopifnot(all(c(el$from, el$to) %in% verts$name))

ok <- FALSE

if (requireNamespace("igraph", quietly = TRUE) &&
    requireNamespace("ggraph", quietly = TRUE)) {

  ok <- tryCatch({
    suppressPackageStartupMessages({ library(igraph); library(ggraph) })

    g <- igraph::graph_from_data_frame(el, directed = FALSE, vertices = verts)

    set.seed(123)
    lay <- ggraph::create_layout(g, layout = "fr")

    # Edge sets drawn separately, with constant colours - no aes() mapping,
    # which is what the ggraph/ggplot2 version clash chokes on
    pos <- which(igraph::E(g)$r > 0)
    neg <- which(igraph::E(g)$r <= 0)

    p <- ggraph(lay)

    if (length(pos))
      p <- p + geom_edge_link0(
        edge_colour = "#4C9A8E", edge_alpha = 0.40, edge_width = 0.45,
        data = function(d) d[pos, , drop = FALSE])

    if (length(neg))
      p <- p + geom_edge_link0(
        edge_colour = "#E8A33D", edge_alpha = 0.40, edge_width = 0.45,
        data = function(d) d[neg, , drop = FALSE])

    p <- p +
      geom_node_point(aes(fill = Block), size = 6, shape = 21,
                      colour = "white", stroke = 0.7) +
      geom_node_text(aes(label = name), size = 2.5, repel = TRUE,
                     max.overlaps = 60, seed = 1) +
      scale_fill_manual(values = c(Cytokines = "#2E7D8F",
                                   Metabolites = "#E8A33D")) +
      labs(title = paste("MOFA", TOP, "feature network"),
           subtitle = paste0("Spearman correlations, |r| at or above ", THR,
                             "   (teal edges positive, orange negative)"),
           fill = "Omics block") +
      theme_void(base_size = 11) +
      theme(plot.title    = element_text(face = "bold", hjust = 0.5),
            plot.subtitle = element_text(hjust = 0.5, size = 8.5),
            legend.position = "right")

    ggsave("figures/MOFA_G_network.png", p, width = 8, height = 7, dpi = 600)
    ggsave("figures/MOFA_G_network.pdf", p, width = 8, height = 7)
    cat("Network written with ggraph.\n")
    TRUE
  }, error = function(e) {
    cat("ggraph failed:", conditionMessage(e), "\n")
    cat("Falling back to base igraph plotting.\n")
    FALSE
  })
}

# ------------------------------------------------------------
# Fallback: base igraph. No ggplot2 involved, always works.
# ------------------------------------------------------------

if (!ok && requireNamespace("igraph", quietly = TRUE)) {

  suppressPackageStartupMessages(library(igraph))

  g <- graph_from_data_frame(el, directed = FALSE, vertices = verts)

  E(g)$color <- ifelse(E(g)$r > 0, "#4C9A8E99", "#E8A33D99")
  E(g)$width <- 0.6 + 2.2 * (abs(E(g)$r) - THR) / (1 - THR)
  V(g)$color <- ifelse(V(g)$Block == "Cytokines", "#2E7D8F", "#E8A33D")
  V(g)$size  <- 9
  V(g)$label.cex   <- 0.6
  V(g)$label.color <- "black"
  V(g)$frame.color <- "white"

  set.seed(123)
  lay <- layout_with_fr(g)

  draw <- function() {
    par(mar = c(1, 1, 3, 1))
    plot(g, layout = lay, vertex.label.family = "sans")
    title(main = paste("MOFA", TOP, "feature network"), font.main = 2, cex.main = 1.1)
    mtext(paste0("Spearman |r| at or above ", THR,
                 "   teal = positive, orange = negative"),
          side = 3, line = 0.2, cex = 0.75)
    legend("bottomleft", legend = c("Cytokines", "Metabolites"),
           pt.bg = c("#2E7D8F", "#E8A33D"), pch = 21, pt.cex = 1.6,
           bty = "n", cex = 0.8)
  }

  png("figures/MOFA_G_network.png", width = 2200, height = 2000, res = 260)
  draw(); dev.off()

  pdf("figures/MOFA_G_network.pdf", width = 8.5, height = 7.5)
  draw(); dev.off()

  cat("Network written with base igraph.\n")
}

# Edge list for the supplement
el$Correlation <- ifelse(el$r > 0, "Positive", "Negative")
write.csv(el[order(-abs(el$r)), ], "figures/MOFA_G_network_edges.csv",
          row.names = FALSE)
cat("Edge list: figures/MOFA_G_network_edges.csv\n")
