# ==========================================================================
# CVA13 phylogenetic trees
# Panel A: complete genome tree (ggtree, midpoint-rooted, tips coloured by country)
# Panel B: VP1 (left) vs 3Dpol (right) tanglegram. Same branch-length scale as
#          panel A, with a substitutions-per-site axis under each tree.
#          Every shared tip is linked to its pair.
# Inputs: IQ-TREE .treefile files, metadata TSV (accno, country, ...)
# ==========================================================================

rm(list = ls())

# ── Libraries ───────────────────────────────────────────────────────────────
library(tidyverse)
library(janitor)
library(ape)
library(phangorn)     # midpoint()
library(ggtree)
library(ggplotify)    # as.ggplot(): wraps the base-R tanglegram for patchwork
library(patchwork)    # plot_layout(), plot_annotation()

# ── Parameters ──────────────────────────────────────────────────────────────
meta_file      <- "Fig_1A_CVA13_WGS.txt"
bootstrap_min  <- 70          # show support values at or above this
focus_country  <- "Kenya"     # drawn larger and labelled in panel A
size_other     <- 3
size_focus     <- 3.0
node_font_size <- 2
tip_label_size <- 3.5

tree_file_1 <- "CVA13_gb_wgs_ALN.fasta.treefile"     # panel A

# Tanglegram settings
gap_frac      <- 0.35   # gap between the two trees, as a fraction of the larger depth
stub_frac     <- 0.3    # horizontal stub fraction of the gap (0 = pure diagonal)
line_alpha    <- 0.12   # transparency of connectors
point_cex     <- 1.2    # tip circle size
branch_lwd    <- 1
faint_lwd     <- 0.8
title_cex     <- 2.0
axis_cex      <- 0.9
legend_cex    <- 1.0
legend_pt_cex <- 1.4
label1        <- "VP1"
label2        <- "3Dpol"

# Palette for countries (add colours if you have more countries)
color_global <- c(
  "blue", "orange", "forestgreen", "magenta", "purple4", "tan3", "tan4", "darkolivegreen4",
  "red", "lightsalmon", "yellowgreen", "firebrick4",
  "cadetblue", "chartreuse", "wheat", "darkgray", "darkblue",
  "#FFFF00", "#3E2723", "#00FF00", "#008000", "khaki", "gray32", "tomato1"
)

# ── Load the metadata ─────────────────────────────────────────────────────
meta <- read_tsv(meta_file) %>%
  clean_names() %>%
  as_tibble()

cat("Metadata columns:", paste(names(meta), collapse = ", "), "\n")
if (!"accno" %in% names(meta)) {
  stop("No 'accno' column in the metadata. Columns found: ",
       paste(names(meta), collapse = ", "))
}
if (!"country" %in% names(meta)) {
  stop("No 'country' column in the metadata. Columns found: ",
       paste(names(meta), collapse = ", "))
}

names(meta)[names(meta) == "accno"] <- "label"
meta$sequence   <- NULL
meta$label      <- as.character(meta$label)
meta$tip_size   <- ifelse(meta$country == focus_country, "focus", "other")
meta$show_label <- meta$country == focus_country
meta$show_label[is.na(meta$show_label)] <- FALSE
meta            <- meta[!duplicated(meta$label), ]

cat("Metadata rows after cleaning:", nrow(meta), "\n")

countries <- sort(unique(na.omit(meta$country)))
if (length(countries) > length(color_global)) {
  stop("Palette has ", length(color_global), " colours but ",
       length(countries), " countries; add colours to color_global.")
}
country_colours <- setNames(color_global[seq_along(countries)], countries)

cat("\nSequences per country:\n")
print(as_tibble(meta %>% dplyr::count(country, sort = TRUE)), n = Inf)

# Bootstrap helper: keep only values at or above the threshold
bootstrap_label <- function(x) {
  v <- suppressWarnings(as.numeric(x))
  ifelse(!is.na(v) & v >= bootstrap_min, as.character(v), "")
}


# ==========================================================================
# PANEL A: complete genome (ggtree)
# ==========================================================================

tree_1 <- midpoint(read.tree(tree_file_1))
cat("\nComplete genome | Tips:", length(tree_1$tip.label),
    "| Internal nodes:", tree_1$Nnode, "\n")

matched_1   <- sum(tree_1$tip.label %in% meta$label)
unmatched_1 <- setdiff(tree_1$tip.label, meta$label)
cat("Tips matched to metadata:", matched_1, "of", length(tree_1$tip.label), "\n")
if (length(unmatched_1) > 0) {
  cat("Tips without metadata:", paste(unmatched_1, collapse = ", "), "\n")
}

p_1 <- ggtree(tree_1, color = "black", size = 0.4) %<+% meta +
  geom_text2(aes(subset = !isTip, label = bootstrap_label(label)),
             hjust = 1.2, vjust = -0.4,
             size = node_font_size, colour = "black") +
  geom_tippoint(aes(fill = country, size = tip_size),
                shape = 21, colour = "black", stroke = 0.4) +
  geom_tiplab(aes(subset = show_label),
              size = tip_label_size,
              hjust = -0.15, colour = "black") +
  scale_fill_manual(values = country_colours, na.value = "grey80",
                    name = "Country") +
  scale_size_manual(values = c(other = size_other, focus = size_focus),
                    guide = "none") +
  theme_tree2() +
  coord_cartesian(clip = "off") +
  labs(title = "WGS", x = "Substitutions per site") +
  theme(
    plot.title          = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.title.position = "panel",
    plot.margin         = margin(10, 40, 30, 10),
    axis.title.x        = element_text(size = 12, margin = margin(t = 15)),
    axis.text.x         = element_text(size = 12, colour = "black"),
    legend.position     = "right",
    legend.text         = element_text(size = 12),
    legend.title        = element_text(size = 12)
  ) +
  guides(fill = guide_legend(override.aes = list(size = 5, shape = 21)))

p_1


# ==========================================================================
# PANEL B: tanglegram (base R, true branch lengths on a shared scale)
# ==========================================================================

# ── B1. Read, midpoint-root, and keep shared tips only ────────────────────
# t1_full <- midpoint(read.tree(tree_file_2))
# t2_full <- midpoint(read.tree(tree_file_3))
# 
# common_tips <- intersect(t1_full$tip.label, t2_full$tip.label)
# cat("\nTanglegram | shared tips:", length(common_tips),
#     "| VP1 only:", length(setdiff(t1_full$tip.label, common_tips)),
#     "| 3Dpol only:", length(setdiff(t2_full$tip.label, common_tips)), "\n")
# 
# t1 <- ladderize(drop.tip(t1_full, setdiff(t1_full$tip.label, common_tips)))
# t2 <- ladderize(drop.tip(t2_full, setdiff(t2_full$tip.label, common_tips)))
# 
# # ── B2. Tip colours by country, from metadata ─────────────────────────────
# tip_country <- function(labels) {
#   ctry <- meta$country[match(labels, meta$label)]
#   col  <- country_colours[ctry]
#   col[is.na(col)] <- "grey80"
#   unname(col)
# }
# col_t1 <- tip_country(t1$tip.label)
# col_t2 <- tip_country(t2$tip.label)
# 
# # ── B3. Coordinates ───────────────────────────────────────────────────────
# # Both trees use true branch lengths (x = distance from root, root at 0).
# # Tree 2 is mirrored to the right of tree 1, so tips face each other.
# N.tip.x <- Ntip(t1)
# N.tip.y <- Ntip(t2)
# 
# a <- plotPhyloCoor(t1, use.edge.length = TRUE, type = "phylogram")
# b <- plotPhyloCoor(t2, use.edge.length = TRUE, type = "phylogram")
# a[, 2] <- a[, 2] - min(a[, 2])
# b[, 2] <- b[, 2] - min(b[, 2])
# 
# D1  <- max(a[, 1])            # depth of tree 1 (root to tips)
# D2  <- max(b[, 1])            # depth of tree 2 (root to tips)
# gap <- gap_frac * max(D1, D2)
# 
# # Tree 1: root at x = 0, tips at x = D1 (right edge of its block)
# # Tree 2: tips at x = D1 + gap (left edge of its block), root at D1 + gap + D2
# b2 <- b
# b2[, 1] <- (D1 + gap) + (D2 - b[, 1])
# 
# c_mat    <- rbind(a, b2)
# y_range  <- range(c_mat[, 2])
# x_range  <- range(c_mat[, 1])
# stub_len <- stub_frac * gap
# 
# legend_w  <- 0.22 * diff(x_range)
# plot_xlim <- c(x_range[1] - 0.02 * diff(x_range), x_range[2] + legend_w)
# 
# label_pad <- 0.05 * diff(y_range)
# axis_pad  <- 0.10 * diff(y_range)
# plot_ylim <- c(max(y_range) + axis_pad, min(y_range) - label_pad)  # tip 1 at top
# label_y   <- min(y_range) - label_pad * 1.2
# tick_len  <- 0.012 * diff(y_range)
# axis_y    <- max(y_range) + axis_pad * 0.35
# 
# # ── B4. Drawing function (wrapped so it can go into patchwork) ────────────
# draw_scale_axis <- function(to_x, depth) {
#   ticks <- pretty(c(0, depth))
#   ticks <- ticks[ticks >= 0 & ticks <= depth]
#   xs    <- to_x(ticks)
#   segments(min(xs), axis_y, max(xs), axis_y, lwd = branch_lwd)
#   segments(xs, axis_y, xs, axis_y + tick_len, lwd = branch_lwd)
#   text(xs, axis_y + 2.2 * tick_len, format(ticks), cex = axis_cex, xpd = NA)
#   text(mean(xs), axis_y + 4.5 * tick_len, "Substitutions per site",
#        cex = axis_cex, xpd = NA)
# }
# 
# draw_tanglegram <- function() {
#   par(mar = c(1, 1, 3, 1))
#   plot(c_mat, type = "n", xlim = plot_xlim, ylim = plot_ylim,
#        ann = FALSE, axes = FALSE, frame.plot = FALSE)
#   
#   text(mean(range(a[, 1])), label_y, label1, font = 2, cex = title_cex, xpd = NA)
#   text(mean(range(b2[, 1])), label_y, label2, font = 2, cex = title_cex, xpd = NA)
#   
#   # tree1 branches (rectangular)
#   for (i in (N.tip.x + 1):nrow(a)) {
#     ch <- t1$edge[t1$edge[, 1] == i, , drop = FALSE]
#     segments(a[ch[1, 1], 1], min(a[ch[, 2], 2]), a[ch[1, 1], 1], max(a[ch[, 2], 2]),
#              lwd = branch_lwd)
#     for (j in 1:nrow(ch)) {
#       segments(a[ch[1, 1], 1], a[ch[j, 2], 2], a[ch[j, 2], 1], a[ch[j, 2], 2],
#                lwd = branch_lwd)
#     }
#   }
#   # tree2 branches (mirrored)
#   for (i in (N.tip.y + 1):nrow(b2)) {
#     ch <- t2$edge[t2$edge[, 1] == i, , drop = FALSE]
#     segments(b2[ch[1, 1], 1], min(b2[ch[, 2], 2]), b2[ch[1, 1], 1], max(b2[ch[, 2], 2]),
#              lwd = branch_lwd)
#     for (j in 1:nrow(ch)) {
#       segments(b2[ch[1, 1], 1], b2[ch[j, 2], 2], b2[ch[j, 2], 1], b2[ch[j, 2], 2],
#                lwd = branch_lwd)
#     }
#   }
#   
#   # tangle lines: every shared tip linked to its pair
#   tangle_col <- "black"
#   # tangle_col <- rgb(0.5, 0.5, 0.5, alpha = line_alpha)
#   for (tip in common_tips) {
#     ia <- which(t1$tip.label == tip)
#     ib <- which(t2$tip.label == tip)
#     x1 <- a[ia, 1];  y1 <- a[ia, 2]
#     x2 <- b2[ib, 1]; y2 <- b2[ib, 2]
#     segments(x1, y1, x1 + stub_len, y1, col = tangle_col, lwd = faint_lwd)
#     segments(x1 + stub_len, y1, x2 - stub_len, y2, col = tangle_col, lwd = faint_lwd)
#     segments(x2 - stub_len, y2, x2, y2, col = tangle_col, lwd = faint_lwd)
#   }
#   
#   # tip points, coloured by country
#   # points(a[1:N.tip.x, 1], a[1:N.tip.x, 2], pch = 21, cex = point_cex,
#   #        bg = col_t1, col = col_t1, lwd = 0.1)
#   # points(b2[1:N.tip.y, 1], b2[1:N.tip.y, 2], pch = 21, cex = point_cex,
#   #        bg = col_t2, col = col_t2, lwd = 0.1)
#   
#   points(a[1:N.tip.x, 1], a[1:N.tip.x, 2], pch = 21, cex = point_cex,
#          bg = col_t1, col = "black", lwd = 0.6)
#   points(b2[1:N.tip.y, 1], b2[1:N.tip.y, 2], pch = 21, cex = point_cex,
#          bg = col_t2, col = "black", lwd = 0.6)
#   
#   # distance axes: each tree on its own true scale
#   draw_scale_axis(to_x = function(v) v, depth = D1)
#   draw_scale_axis(to_x = function(v) (D1 + gap) + (D2 - v), depth = D2)
#   
#   # legend, to the right of the trees
#   present <- sort(unique(c(meta$country[match(t1$tip.label, meta$label)],
#                            meta$country[match(t2$tip.label, meta$label)])))
#   present <- present[!is.na(present)]
#   legend(x = x_range[2] + 0.02 * diff(x_range), y = mean(y_range),
#          legend = present, pt.bg = country_colours[present],
#          pch = 21, col = "black", cex = legend_cex, pt.cex = legend_pt_cex,
#          bty = "n", ncol = 1, xjust = 0, yjust = 0.5, xpd = NA)
# }
# 
# # Wrap the base-R plot as a ggplot-compatible object
# p_tangle <- as.ggplot(draw_tanglegram)


# ==========================================================================
# COMBINE AND SAVE: panel A = WGS, panel B = tanglegram
# ==========================================================================

# panel <- p_1 + p_tangle +
#   plot_layout(widths = c(1, 1.6)) +
#   plot_annotation(tag_levels = "A")

# panel <- (p_1 + p_tangle +
#             plot_layout(widths = c(1, 1.6))) +
#   plot_annotation(tag_levels = "A") &
#   theme(plot.tag = element_text(size = 32, face = "bold"))
# 
# out_pdf_panel <- "CVA13_trees_panel4.pdf"
# fig_h_panel   <- max(8, 0.1 * max(length(tree_1$tip.label), length(common_tips))) + 2
# 
# ggsave(out_pdf_panel, panel, width = 22, height = fig_h_panel, limitsize = FALSE)
# cat("\nSaved panel:", out_pdf_panel, "\n")