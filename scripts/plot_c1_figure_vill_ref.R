#!/usr/bin/env Rscript
# C1 IQ-TREE (panel A) + variant block (panel B) polarized to C. villosissimus (anth−).
# Separate from scripts/plot_c1_figure.R (lasius-coded anth− reference).

suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(cowplot)
  library(grid)
  library(png)
  library(Biostrings)
})

# ── paths ──────────────────────────────────────────────────────────────────
args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(
  if (length(args) >= 1) args[[1]] else file.path(getwd()),
  mustWork = FALSE
)
script_dir <- tryCatch(
  normalizePath(dirname(sys.frame(1)$ofile)),
  error = function(e) NA_character_
)
if (!is.na(script_dir)) {
  root <- normalizePath(file.path(script_dir, ".."))
}
tree_file <- file.path(root, "results/alignments+trees/C1_tree.treefile")
align_file <- file.path(root, "results/alignments+trees/C1_aligned.fa")
out_pdf <- file.path(root, "results/figures/C1_tree_and_variant_blocks_vill_ref.pdf")
out_png <- file.path(root, "results/figures/C1_tree_and_variant_blocks_vill_ref.png")

# ── colors (user-specified) ────────────────────────────────────────────────
COL_VILL <- "#FFBF00" # Vill-like / anth− reference (fully anthocyanin-less flower)
COL_BRAC <- "#C35D55" # brac-like (anth+)
COL_PULV <- "#7B6FA6" # pulverulentus-like
COL_UNIQ <- "#D9D9D9" # copy-unique residue

# ── read alignment ───────────────────────────────────────────────────────────
aln_aa <- readAAStringSet(align_file)
aln <- setNames(as.character(aln_aa), names(aln_aa))
# Numbering / polarization reference = lasius tandem copy 1 (g18066)
ref_id <- grep("g18066.*lasius\\.copy1", names(aln), value = TRUE)[1]
if (is.na(ref_id)) {
  stop("Could not find lasius copy 1 (g18066) in alignment: ", align_file)
}
ref_aln <- strsplit(aln[[ref_id]], "")[[1]]
ungapped_pos <- 0L
aa_to_col <- integer()
for (col in seq_along(ref_aln)) {
  if (ref_aln[col] != "-") {
    ungapped_pos <- ungapped_pos + 1L
    aa_to_col[ungapped_pos] <- col
  }
}

# Tip IDs must match sanitized IQ-TREE labels in C1_aligned.fa / C1_tree.treefile
tip_labels <- c(
  "g18066_t1_lasius.lasius.copy1" = "C. lasius copy 1",
  "g18067_t1_lasius.lasius.copy2" = "C. lasius copy 2",
  "SRR18516550_villosissimus_C1_denovo.villosissimus.copy1" = "C. villosissimus (1\u00d7)",
  "alle_patch_C1_Chr6_copy3_t1.allenii.copy1" = "C. allenii copy 1",
  "alle_patch_C1_Chr6_copy1_t1.allenii.copy2" = "C. allenii copy 2",
  "alle_patch_C1_Chr6_copy2_t1.allenii.copy3" = "C. allenii copy 3",
  "g26968_t1.bracteatus.copy1" = "C. bracteatus copy 1",
  "g26969_t1.bracteatus.copy2" = "C. bracteatus copy 2",
  "g26970_t1.bracteatus.copy3" = "C. bracteatus copy 3",
  "g16951_t1.pulverulentus.copy1" = "C. pulverulentus (1\u00d7)"
)

# Variable sites (lasius copy-1 aa numbering for axis labels). Domain tags:
# MYB_annotator on g18066.t1 (aa 13-113) + maize C1 (P10290) HTH boundaries
# transferred with +4-aa N-terminal offset.
# Polarization: Vill = anth− reference (fully anthocyanin-less); bracteatus = anth+.
sites <- data.frame(
  aa = c(
    12, 29, 37, 48, 115, 122, 125, 135, 136, 152, 154, 172,
    180, 183, 192, 202, 214, 223, 227, 228, 230, 244, 260, 277, 291
  ),
  brac = c(
    "A", "C", "K", "K", "S", "D", "R", "G", "H", "R", "L", "V",
    "N", "T", "V", "M", "P", "I", "G", "A", "D", "R", "D", "W", "G"
  ),
  domain = c(
    "N-term", "R2", "R2", "R2", "R3", "C-term", "C-term", "C-term",
    "C-term", "C-term", "C-term", "C-term", "C-term", "C-term", "C-term",
    "C-term", "C-term", "C-term", "C-term", "C-term", "C-term", "C-term",
    "C-term", "C-term", "C-term"
  ),
  stringsAsFactors = FALSE
)

residue_at <- function(seq_id, aa_pos) {
  col <- aa_to_col[aa_pos]
  if (is.na(col)) return(NA_character_)
  strsplit(aln[[seq_id]], "")[[1]][col]
}

vill_id <- grep("villosissimus", names(aln), value = TRUE)[1]
if (is.na(vill_id)) stop("Could not find villosissimus tip in alignment: ", align_file)
brac_id <- grep("bracteatus\\.copy1", names(aln), value = TRUE)[1]
pulv_id <- grep("pulverulentus", names(aln), value = TRUE)[1]

sites$vill <- vapply(sites$aa, function(a) residue_at(vill_id, a), character(1))
if (!is.na(brac_id)) {
  sites$brac <- vapply(sites$aa, function(a) residue_at(brac_id, a), character(1))
}
pulv_residues <- sapply(sites$aa, function(a) residue_at(pulv_id, a))

classify_state <- function(residue, vill_res, brac_res, pulv_res) {
  if (is.na(residue) || residue %in% c("-", "X", "?")) return("G")
  # Vill is the anth− reference; if Vill==Brac at a site, call it Vill-like
  if (!is.na(vill_res) && residue == vill_res) return("V")
  if (!is.na(brac_res) && residue == brac_res) return("B")
  if (!is.na(pulv_res) && residue == pulv_res) return("P")
  "U"
}

# publication row order (top -> bottom); display only — does not change tree topology
block_tip_labels <- c(
  "g18066_t1_lasius.lasius.copy1",
  "g18067_t1_lasius.lasius.copy2",
  "g26968_t1.bracteatus.copy1",
  "g26969_t1.bracteatus.copy2",
  "g26970_t1.bracteatus.copy3",
  "SRR18516550_villosissimus_C1_denovo.villosissimus.copy1",
  "alle_patch_C1_Chr6_copy3_t1.allenii.copy1",
  "alle_patch_C1_Chr6_copy1_t1.allenii.copy2",
  "alle_patch_C1_Chr6_copy2_t1.allenii.copy3",
  "g16951_t1.pulverulentus.copy1"
)
block_rows <- do.call(
  rbind,
  lapply(block_tip_labels, function(id) {
    label <- tip_labels[[id]]
    do.call(
      rbind,
      lapply(seq_len(nrow(sites)), function(i) {
        aa <- sites$aa[i]
        res <- residue_at(id, aa)
        state <- classify_state(res, sites$vill[i], sites$brac[i], pulv_residues[i])
        data.frame(
          label = label,
          aa = aa,
          residue = res,
          state = state,
          stringsAsFactors = FALSE
        )
      })
    )
  })
)

# publication row order (top -> bottom)
tip_order <- rev(unname(tip_labels[block_tip_labels]))
block_rows$label <- factor(block_rows$label, levels = tip_order)
block_rows$y <- as.numeric(block_rows$label)

state_colors <- c(V = COL_VILL, B = COL_BRAC, P = COL_PULV, U = COL_UNIQ, G = "white")
state_labels <- c(
  V = "Vill-like (anth\u2212)",
  B = "Brac-like (anth+)",
  P = "Pulverulentus-like",
  U = "Copy-unique",
  G = "Gap / not covered"
)

block_rows$state <- factor(block_rows$state, levels = names(state_colors))
block_rows$aa <- factor(block_rows$aa, levels = sites$aa)

site_axis_labels <- setNames(
  paste0(sites$domain, "\n", sites$aa),
  sites$aa
)

p_block <- ggplot(block_rows, aes(x = aa, y = y, fill = state)) +
  geom_tile(color = "white", linewidth = 0.4) +
  geom_text(
    aes(label = ifelse(state == "G" | is.na(residue) | residue == "-", "", residue)),
    size = 2.2,
    color = "black"
  ) +
  scale_fill_manual(
    values = state_colors,
    labels = state_labels,
    name = NULL,
    breaks = c("V", "B", "P", "U", "G")
  ) +
  scale_y_continuous(
    breaks = seq_along(tip_order),
    labels = tip_order,
    expand = expansion(mult = c(0.04, 0.02))
  ) +
  scale_x_discrete(
    name = "Amino-acid position (C. lasius numbering)",
    position = "top",
    labels = site_axis_labels
  ) +
  coord_cartesian(clip = "off") +
  labs(y = NULL, title = "B") +
  theme_minimal(base_size = 10, base_family = "Helvetica") +
  theme(
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA),
    axis.text.x.top = element_text(size = 6.2, angle = 90, lineheight = 0.9, margin = margin(b = 2)),
    axis.text.y = element_text(size = 9, hjust = 1),
    axis.title.x.top = element_text(size = 9, margin = margin(b = 8)),
    plot.title = element_text(face = "bold", size = 12, hjust = 0),
    legend.position = "bottom",
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.35, "cm"),
    plot.margin = margin(8, 8, 4, 8)
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

# ── tree panel ───────────────────────────────────────────────────────────────
balance_sister_tip_lengths <- function(tree, ratio_threshold = 10) {
  viz <- tree
  n_tip <- Ntip(tree)
  for (parent in unique(tree$edge[, 1])) {
    child_rows <- which(tree$edge[, 1] == parent)
    if (length(child_rows) != 2) next
    children <- tree$edge[child_rows, 2]
    if (!all(children <= n_tip)) next
    lens <- tree$edge.length[child_rows]
    if (max(lens) / pmax(min(lens), 1e-12) >= ratio_threshold) {
      target <- max(lens[lens > 1e-4], na.rm = TRUE)
      if (!is.finite(target) || target <= 0) target <- max(lens)
      viz$edge.length[child_rows] <- target
    }
  }
  viz
}

tree <- read.tree(tree_file)
tree$tip.label <- unname(tip_labels[tree$tip.label])
pulv_tip <- tip_labels[[pulv_id]]
tree <- root(tree, outgroup = which(tree$tip.label == pulv_tip), resolve.root = TRUE)
tree_viz <- balance_sister_tip_lengths(tree)

# Force tip display order to match panel B without changing topology/support.
# (Rotation alone cannot place lasius c1/c2 then bracteatus given current topology.)
display_top_to_bottom <- unname(tip_labels[block_tip_labels])
plot_tree_forced_tip_order <- function(tr, tip_order_tb, edge.width = 1.5, cex = 0.75) {
  n <- Ntip(tr)
  stopifnot(setequal(tr$tip.label, tip_order_tb))
  xx <- node.depth.edgelength(tr)
  yy <- numeric(n + tr$Nnode)
  tip_y <- setNames(as.numeric(seq(from = n, to = 1)), tip_order_tb) # top = highest y
  yy[seq_len(n)] <- unname(tip_y[tr$tip.label])
  for (node in seq.int(from = n + tr$Nnode, to = n + 1L, by = -1L)) {
    kids <- tr$edge[tr$edge[, 1] == node, 2]
    yy[node] <- mean(yy[kids])
  }
  label_pad <- max(xx) * 0.04
  # Small left pad so the root is not clipped; generous right margin for tip labels
  xlim <- c(-0.12 * max(xx), max(xx) * 2.6)
  plot(
    NA,
    xlim = xlim,
    ylim = c(0.5, n + 0.5),
    xlab = "",
    ylab = "",
    axes = FALSE,
    xaxs = "i",
    yaxs = "i"
  )
  for (i in seq_len(nrow(tr$edge))) {
    parent <- tr$edge[i, 1]
    child <- tr$edge[i, 2]
    segments(xx[parent], yy[parent], xx[parent], yy[child], lwd = edge.width)
    segments(xx[parent], yy[child], xx[child], yy[child], lwd = edge.width)
  }
  text(
    xx[seq_len(n)] + label_pad * 0.25,
    yy[seq_len(n)],
    labels = tr$tip.label,
    pos = 4,
    cex = cex,
    font = 1,
    offset = 0.1
  )
}

tree_png <- tempfile(fileext = ".png")
png(tree_png, width = 1400, height = 1700, res = 300, bg = "white")
# Slight left margin so panel A root/edges are not flush-clipped
par(mar = c(0.2, 2.0, 0.2, 0.2), family = "Helvetica")
plot_tree_forced_tip_order(tree_viz, display_top_to_bottom)
title("A", adj = 0, font = 2, cex = 1.1, line = -1)
dev.off()

tree_panel <- ggdraw() + draw_image(readPNG(tree_png))

# ── combine & export ─────────────────────────────────────────────────────────
panel_gap <- ggdraw() + theme(plot.background = element_rect(fill = "white", color = NA))

combined <- plot_grid(
  tree_panel,
  panel_gap,
  ggdraw(p_block),
  ncol = 3,
  rel_widths = c(0.95, 0.12, 1.65),
  align = "h"
)

unlink(tree_png)

dir.create(dirname(out_pdf), recursive = TRUE, showWarnings = FALSE)

ggsave(out_pdf, combined, width = 16.5, height = 6.8, device = cairo_pdf)
ggsave(out_png, combined, width = 16.5, height = 6.8, dpi = 300)

message("Wrote: ", out_pdf)
message("Wrote: ", out_png)
