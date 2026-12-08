# =============================================================================
# tanglegram_rstudio.R
# =============================================================================
# RStudio version of tanglegram.R -- no command line needed. Edit the values
# in the "USER SETTINGS" block below, then click Source (or Ctrl/Cmd+Shift+S,
# or just select-all + Run) to generate the figure.
#
# Draw a full tanglegram between two phylogenetic trees that share the same
# set of tip labels (e.g. the same taxa reconstructed from two different
# genomic regions, such as VP1 vs 3Dpol for CVA24v/Enterovirus C).
#
# - No tip labels are drawn.
# - Each tip is drawn as a small circle, coloured by "genotype", parsed from
#   the tip label as the text AFTER THE LAST UNDERSCORE
#   (e.g. "AY184220_PV2" -> genotype "PV2").
# - Grey semi-transparent lines connect matching tips between the two trees.
# - Branch lengths (true divergence) are preserved -- this is a real
#   phylogram, not a cladogram, so topology AND relative branch lengths
#   match the source treefiles exactly.
# - No rotation/crossing-minimisation is attempted (not tractable at
#   thousands of tips) -- each tree keeps its own ladderized order.
#
# Requirements (run once):
#   install.packages(c("ape", "phangorn"))
# =============================================================================
rm(list = ls())


suppressMessages(library(ape))
suppressMessages(library(phangorn))  # needed for midpoint()

# =============================================================================
# ---------------------------  USER SETTINGS  --------------------------------
# Edit everything in this block, then Source the whole script.
# =============================================================================

tree1_path <- "CVA13_VP1_ALN.fasta.treefile"     # path to tree 1 (e.g. VP1)
tree2_path <- "CVA13_3Dpol_ALN.fasta.treefile"   # path to tree 2 (e.g. 3Dpol)
out_path   <- "GB_CVA13.pdf"                      # output file -- .pdf or .png
                                                # (PDF recommended: stays crisp
                                                #  when zooming into a figure
                                                #  with thousands of tips)

fig_width  <- 20     # figure width, in inches
fig_height <- 13     # figure height, in inches
scale      <- 1      # multiply width, height, AND every visual element
                      # (points, labels, line widths, legend, gene titles) by
                      # this factor together, so the whole figure scales
                      # up/down proportionally. E.g. if 20 x 10 looks right,
                      # set scale <- 2 for an identical-looking but higher
                      # resolution 40 x 20 version -- no need to recompute
                      # point size, label size, etc by hand.

midpoint_root <- TRUE   # TRUE = midpoint-root both trees before plotting
invert        <- TRUE   # TRUE = tree1 tips run top-to-bottom in normal
                         # reading order (default look); FALSE = keep raw
                         # (bottom-up) orientation

point_cex           <- 2.0   # tip circle size (default 0.35; try 1-2 for bigger dots)
line_alpha          <- 0.12  # tangle line transparency 0-1
stub_frac           <- 0.3   # horizontal stub fraction of the gap (classic
                              # tanglegram elbow look; 0 = pure diagonal)
tree_gap            <- 2     # horizontal gap (in depth units) between the two trees
highlight_label_cex <- 1.2   # size of the highlight display-name text

label1 <- "VP1"     # gene/region name printed above tree1 ("" to omit)
label2 <- "3Dpol"   # gene/region name printed above tree2 ("" to omit)

# Path to a highlight file, or "" to draw ALL linkages (faint grey, as tree
# context) instead of just a curated subset.
#
# File format: one tip per line, optionally followed by a TAB or comma and a
# display name to label the linkage with, e.g.:
#   PX659173_CVA24v	CVA24v
#   MT432121_PV2	PV2
# Lines starting with # and blank lines are skipped. Each highlighted linkage
# is coloured to match its genotype (same colour as its dot and the legend),
# and if a display name was given, the tip is labelled as
# "ACCESSION | display name" (e.g. "PX659173 | CVA24v") on both trees.
highlight_file <- "highlight_clean.txt"

# =============================================================================
# ------------------------  END OF USER SETTINGS  ----------------------------
# Nothing below this line normally needs editing.
# =============================================================================

point_cex  <- point_cex  * scale
fig_width  <- fig_width  * scale
fig_height <- fig_height * scale
if (scale != 1) {
  cat(sprintf("Scaling figure by %.3gx: %.3g x %.3g in\n", scale, fig_width, fig_height))
}

# ---- derived / internal parameters -----------------------------------------
legend_width_frac <- 0.12  # fraction of figure width reserved for the legend panel
# line widths / text sizes -- all scaled together by `scale` so the whole
# figure enlarges proportionally rather than getting sparser on a bigger canvas
branch_lwd     <- 1   * scale  # tree branch line width
faint_lwd      <- 0.3 * scale  # full (non-highlighted) tangle line width
highlight_lwd  <- 1.5 * scale  # highlighted tangle line / ring width
title_cex      <- 2.5 * scale  # gene-name title (label1/label2) size
legend_cex     <- 1.4 * scale  # legend text size
# legend_pt_cex  <- 1.8 * scale  # legend point size
legend_pt_cex  <- 2.0
# highlight_label_cex <- highlight_label_cex * scale
highlight_label_cex <- 0.6
point_outline_col <- "black"    # tip point outline colour
point_outline_lwd <- 0.4 * scale  # tip point outline width
# -----------------------------------------------------------------------------

# A 23-colour qualitative palette (extend if you have more genotypes)
PALETTE <- c(
  "#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00", "#FFFF33",
  "#A65628", "#F781BF", "#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3",
  "#A6D854", "#FFD92F", "#E5C494", "#B3B3B3", "#1B9E77", "#D95F02",
  "#7570B3", "#E7298A", "#66A61E", "#E6AB02", "#A6761D"
)

# A separate, maximally-distinct palette for highlighted linkages (kept apart
# from PALETTE above so highlighted lines never accidentally match a
# genotype's dot colour). Recycled with a warning if you highlight more taxa
# than this has colours.
HIGHLIGHT_PALETTE <- c(
  "#E6194B", "#3CB44B", "#4363D8", "#F58231", "#911EB4", "#42D4F4",
  "#F032E6", "#BFEF45", "#FABED4", "#469990", "#DCBEFF", "#9A6324",
  "#800000", "#AAFFC3", "#808000", "#FFD8B1", "#000075", "#A9A9A9"
)

genotype <- function(labels) sub(".*_", "", labels)

cat("Reading trees...\n")
t1 <- read.tree(tree1_path)
t2 <- read.tree(tree2_path)
cat("Tree1 tips:", Ntip(t1), "\n")
cat("Tree2 tips:", Ntip(t2), "\n")

if (midpoint_root) {
  cat("Midpoint-rooting both trees...\n")
  t1 <- midpoint(t1)
  t2 <- midpoint(t2)
}

# Ladderize each tree independently (own internal order; NOT rotated to
# minimise crossings against the other tree -- not tractable at scale)
t1 <- ladderize(t1)
t2 <- ladderize(t2)

# Only tips present in BOTH trees get a connecting ("tangle") line
common_tips <- intersect(t1$tip.label, t2$tip.label)

use_highlight <- nzchar(highlight_file)
highlight_names <- character(0)  # tip_label -> display_name

if (use_highlight) {
  if (!file.exists(highlight_file)) {
    stop(paste("highlight_file not found:", highlight_file))
  }
  raw_lines <- readLines(highlight_file, warn = FALSE)
  raw_lines <- trimws(raw_lines)
  raw_lines <- raw_lines[nzchar(raw_lines) & !grepl("^#", raw_lines)]

  req_labels <- character(0)
  for (ln in raw_lines) {
    parts <- strsplit(ln, "\t|,")[[1]]
    parts <- trimws(parts)
    lab <- parts[1]
    disp <- if (length(parts) >= 2) parts[2] else ""
    req_labels <- c(req_labels, lab)
    highlight_names[lab] <- disp
  }

  found <- intersect(req_labels, common_tips)
  missing <- setdiff(req_labels, common_tips)
  if (length(missing) > 0) {
    cat("WARNING: ", length(missing),
        " highlight tip(s) not found in both trees (skipped):\n", sep = "")
    cat("  ", paste(missing, collapse = ", "), "\n", sep = "")
  }
  if (length(found) == 0) {
    stop("None of the tips in --highlight-file were found in both trees -- nothing to draw.")
  }
  assoc <- cbind(found, found)
  cat("Highlighted linkages to draw:", nrow(assoc), "\n")
} else {
  assoc <- cbind(common_tips, common_tips)
  cat("Tips linked between trees:", nrow(assoc), "\n")
}

all_geno <- sort(unique(c(genotype(t1$tip.label), genotype(t2$tip.label))))
n_geno <- length(all_geno)
if (n_geno > length(PALETTE)) {
  stop(sprintf("%d genotypes found but palette only has %d colours -- extend PALETTE.",
               n_geno, length(PALETTE)))
}
col_map <- setNames(PALETTE[1:n_geno], all_geno)
cat("Genotypes (", n_geno, "): ", paste(all_geno, collapse = ", "), "\n", sep = "")
geno_col <- function(labels) col_map[genotype(labels)]

# ---- coordinate layout (cladogram-style, unit branch lengths) --------------
type <- "phylogram"
N.tip.x <- Ntip(t1)
N.tip.y <- Ntip(t2)

a <- plotPhyloCoor(t1, use.edge.length = TRUE, type = type)
b <- plotPhyloCoor(t2, use.edge.length = TRUE, direction = "leftwards", type = type)
a[, 2] <- a[, 2] - min(a[, 2])
b[, 2] <- b[, 2] - min(b[, 2])

space <- tree_gap * 2  # horizontal space between the two trees' tip columns
b2 <- b
b2[, 1] <- b[, 1] * (max(a[, 1]) / max(b[, 1])) + space + max(a[, 1])
b2[, 2] <- b[, 2] * (max(a[, 2]) / max(b[, 2]))

# ---- open device -------------------------------------------------------
is_pdf <- grepl("\\.pdf$", out_path, ignore.case = TRUE)
if (is_pdf) {
  pdf(out_path, width = fig_width, height = fig_height)
} else {
  png(out_path, width = fig_width * 100, height = fig_height * 100, res = 150)
}

# Two panels side by side: main tanglegram (wide) + legend (narrow), so the
# legend sits BESIDE the figure instead of overlapping the tree.
layout(matrix(1:2, nrow = 1), widths = c(1 - legend_width_frac, legend_width_frac))

c_mat <- rbind(a, b2)
y_range <- range(c_mat[, 2])
has_labels <- nzchar(label1) || nzchar(label2)
label_pad <- if (has_labels) 0.05 * diff(y_range) else 0

# top-of-plot always corresponds to ylim[2] in R; extend that end so there's
# room to print the gene-name labels above the trees without clipping them
if (invert) {
  plot_ylim <- c(max(y_range), min(y_range) - label_pad)
  label_y   <- min(y_range) - label_pad * 0.4
} else {
  plot_ylim <- c(min(y_range), max(y_range) + label_pad)
  label_y   <- max(y_range) + label_pad * 0.4
}

par(mar = c(1, 1, if (has_labels) 3 else 1, 1))
plot(c_mat, type = "n", ylim = plot_ylim, ann = FALSE, axes = FALSE, frame.plot = FALSE)

if (nzchar(label1)) {
  text(mean(range(a[, 1])), label_y, label1, font = 2, cex = title_cex, xpd = NA)
}
if (nzchar(label2)) {
  text(mean(range(b2[, 1])), label_y, label2, font = 2, cex = title_cex, xpd = NA)
}

cat("Drawing branches...\n")
# tree1 branches (rectangular / right-angle style)
for (i in (N.tip.x + 1):nrow(a)) {
  ch <- t1$edge[t1$edge[, 1] == i, , drop = FALSE]
  segments(a[ch[1, 1], 1], min(a[ch[, 2], 2]), a[ch[1, 1], 1], max(a[ch[, 2], 2]), lwd = branch_lwd)
  for (j in 1:nrow(ch)) {
    segments(a[ch[1, 1], 1], a[ch[j, 2], 2], a[ch[j, 2], 1], a[ch[j, 2], 2], lwd = branch_lwd)
  }
}
# tree2 branches (mirrored)
for (i in (N.tip.y + 1):nrow(b)) {
  ch <- t2$edge[t2$edge[, 1] == i, , drop = FALSE]
  segments(b2[ch[1, 1], 1], min(b2[ch[, 2], 2]), b2[ch[1, 1], 1], max(b2[ch[, 2], 2]), lwd = branch_lwd)
  for (j in 1:nrow(ch)) {
    segments(b2[ch[1, 1], 1], b2[ch[j, 2], 2], b2[ch[j, 2], 1], b2[ch[j, 2], 2], lwd = branch_lwd)
  }
}

cat("Drawing tangle lines...\n")
lsa <- 1:N.tip.x
lsb <- 1:N.tip.y
stub_len <- stub_frac * space

if (use_highlight) {
  n_hl <- nrow(assoc)
  for (i in seq_len(n_hl)) {
    tip <- assoc[i, 1]
    ia <- lsa[t1$tip.label == tip]
    ib <- lsb[t2$tip.label == tip]
    x1 <- a[ia, 1];  y1 <- a[ia, 2]
    x2 <- b2[ib, 1]; y2 <- b2[ib, 2]
    col_i <- geno_col(tip)  # match the species/genotype colour used for the dots
    segments(x1, y1, x1 + stub_len, y1, col = col_i, lwd = highlight_lwd)
    segments(x1 + stub_len, y1, x2 - stub_len, y2, col = col_i, lwd = highlight_lwd)
    segments(x2 - stub_len, y2, x2, y2, col = col_i, lwd = highlight_lwd)
    # ring the highlighted tip on both trees so it stands out from the crowd
    points(x1, y1, pch = 21, cex = point_cex * 2.5, col = col_i, lwd = highlight_lwd)
    points(x2, y2, pch = 21, cex = point_cex * 2.5, col = col_i, lwd = highlight_lwd)
    disp <- highlight_names[[tip]]
    if (!is.null(disp) && nzchar(disp)) {
      accession <- sub("_.*", "", tip)
      full_label <- paste0(accession, " | ", disp)
      text(x1, y1, full_label, col = col_i, font = 2, cex = highlight_label_cex, pos = 4, xpd = NA)
      text(x2, y2, full_label, col = col_i, font = 2, cex = highlight_label_cex, pos = 2, xpd = NA)
    }
  }
} else {
  tangle_col <- rgb(0.5, 0.5, 0.5, alpha = line_alpha)
  for (i in 1:nrow(assoc)) {
    ia <- lsa[t1$tip.label == assoc[i, 1]]
    ib <- lsb[t2$tip.label == assoc[i, 2]]
    x1 <- a[ia, 1];  y1 <- a[ia, 2]
    x2 <- b2[ib, 1]; y2 <- b2[ib, 2]
    # horizontal stub leaving tree1's tip
    segments(x1, y1, x1 + stub_len, y1, col = tangle_col, lwd = faint_lwd)
    # diagonal middle section (only where the two trees actually disagree)
    segments(x1 + stub_len, y1, x2 - stub_len, y2, col = tangle_col, lwd = faint_lwd)
    # horizontal stub entering tree2's tip
    segments(x2 - stub_len, y2, x2, y2, col = tangle_col, lwd = faint_lwd)
  }
}

cat("Drawing tip points...\n")
points(a[1:N.tip.x, 1], a[1:N.tip.x, 2], pch = 21, cex = point_cex,
       bg = geno_col(t1$tip.label), col = point_outline_col, lwd = point_outline_lwd)
points(b2[1:N.tip.y, 1], b2[1:N.tip.y, 2], pch = 21, cex = point_cex,
       bg = geno_col(t2$tip.label), col = point_outline_col, lwd = point_outline_lwd)

# ---- legend panel (beside the tanglegram, not overlapping it) --------------
par(mar = c(1, 0, 1, 1))
plot(0:1, 0:1, type = "n", ann = FALSE, axes = FALSE, frame.plot = FALSE)
par(xpd = NA)  # let legend text overflow its narrow panel instead of being clipped
legend("left", legend = names(col_map), pt.bg = col_map, pch = 21, col = point_outline_col,
       cex = legend_cex, pt.cex = legend_pt_cex, bty = "n", ncol = 1)

dev.off()
cat("Saved to", out_path, "\n")
