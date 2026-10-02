#!/usr/bin/env Rscript
# Publication-style IQ-TREE figures for pigment candidate genes (CHI1, FLS, F3'H).
# C1 uses the dedicated tree + variant-block script (plot_c1_figure.R).

suppressPackageStartupMessages({
  library(ape)
})

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(
  if (length(args) >= 1) args[[1]] else getwd(),
  mustWork = TRUE
)

pretty_tip <- function(tip) {
  if (grepl("lasius\\.lasius$|lasius$", tip) && !grepl("villosissimus|allenii|bracteatus|pulverulentus", tip)) {
    return("C. lasius")
  }
  if (grepl("villosissimus", tip)) return("C. villosissimus")
  if (grepl("allenii", tip)) {
    m <- regmatches(tip, regexpr("copy[0-9]+$", tip))
    return(if (length(m) && nzchar(m)) paste0("C. allenii ", sub("copy", "copy ", m)) else "C. allenii")
  }
  if (grepl("bracteatus", tip)) {
    m <- regmatches(tip, regexpr("copy[0-9]+$", tip))
    return(if (length(m) && nzchar(m)) paste0("C. bracteatus ", sub("copy", "copy ", m)) else "C. bracteatus")
  }
  if (grepl("pulverulentus", tip)) return("C. pulverulentus")
  tip
}

plot_one <- function(gene, title_label) {
  tree_file <- file.path(root, "results/alignments+trees", paste0(gene, "_tree.treefile"))
  if (!file.exists(tree_file)) {
    stop("Missing treefile: ", tree_file)
  }
  tree <- read.tree(tree_file)
  tree$tip.label <- vapply(tree$tip.label, pretty_tip, character(1))

  pulv <- grep("pulverulentus", tree$tip.label, value = TRUE)
  if (length(pulv) >= 1) {
    tree <- root(tree, outgroup = which(tree$tip.label == pulv[[1]]), resolve.root = TRUE)
  }

  out_dir <- file.path(root, "results/figures")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out_pdf <- file.path(out_dir, paste0(gene, "_tree.pdf"))
  out_png <- file.path(out_dir, paste0(gene, "_tree.png"))

  n_tip <- Ntip(tree)
  h_in <- max(3.2, 0.55 * n_tip + 1.2)

  pdf(out_pdf, width = 6.5, height = h_in, useDingbats = FALSE)
  par(mar = c(1, 1, 2.2, 1), family = "Helvetica")
  plot.phylo(
    tree,
    type = "phylogram",
    direction = "rightwards",
    show.tip.label = TRUE,
    edge.width = 1.6,
    cex = 0.95,
    font = 3,
    label.offset = 0.0005,
    no.margin = FALSE
  )
  title(title_label, adj = 0, font = 2, cex = 1.15)
  add.scale.bar(cex = 0.7, lwd = 1.2)
  dev.off()

  png(out_png, width = 1800, height = max(900, 220 * n_tip), res = 300, bg = "white")
  par(mar = c(1, 1, 2.2, 1), family = "Helvetica")
  plot.phylo(
    tree,
    type = "phylogram",
    direction = "rightwards",
    show.tip.label = TRUE,
    edge.width = 1.6,
    cex = 0.95,
    font = 3,
    label.offset = 0.0005,
    no.margin = FALSE
  )
  title(title_label, adj = 0, font = 2, cex = 1.15)
  add.scale.bar(cex = 0.7, lwd = 1.2)
  dev.off()

  message("Wrote: ", out_pdf)
  message("Wrote: ", out_png)
}

genes <- c(
  CHI1 = "CHI1",
  FLS = "FLS",
  F3primeH = "F3'H"
)
for (gene in names(genes)) {
  plot_one(gene, genes[[gene]])
}
