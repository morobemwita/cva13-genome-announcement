# =============================================================================
# similarity_plot_panelA.R
# Panel A: Sliding-window similarity plot
# Query: CVA13 (MN914201) vs CVA13 subgroups, PV1/PV2/PV3 and other enteroviruses
# =============================================================================
rm(list = ls())

# ── Libraries ─────────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(Biostrings)
  library(ggplot2)
  library(scales)
  library(RColorBrewer)
  library(tidyverse)
  library(readr)
  library(dplyr)
})
filter   <- dplyr::filter
select   <- dplyr::select
mutate   <- dplyr::mutate
arrange  <- dplyr::arrange
group_by <- dplyr::group_by

# =============================================================================
# USER SETTINGS
# =============================================================================

# ── Panel A: Similarity plot ──────────────────────────────────────────────────
ALIGNMENT_FILE  <- "EV_C_102026.fasta"
QUERY_PATTERN   <- "KE/KLF/CVA13/001/2022"
TARGET_PATTERN  <- "CVA13"
FOCAL_SPECIES   <- c("PV1", "PV2", "PV3","EVC99")   #
WINDOW_SIZE     <- 200
STEP_SIZE       <- 20
MIN_INFORMATIVE <- 50
MIN_IDENTITY    <- 0

# ── Output ────────────────────────────────────────────────────────────────────
OUTDIR     <- "similarity_results"
FIG_WIDTH  <- 14
FIG_HEIGHT <- 5.5
FIG_DPI    <- 600

# ── Plot titles ───────────────────────────────────────────────────────────────
TITLE_A <- "Similarity Plot \u2014 CVA13_KE/KLF/CVA13/005/2024_Kenya (Query) vs CVA13, PV1/PV2/PV3 and Other Enteroviruses"

# ── Grey color for background groups ─────────────────────────────────────────
GREY_COLOR <- "#BDBDBD"   # adjust: #D9D9D9 lighter, #909090 darker

# =============================================================================
# COLOUR MAP — Panel A
# PV1, PV2, PV3 and CVA13 + subgroups: distinct colors
# Everything else: GREY_COLOR
# =============================================================================
FOCAL_COLORS <- c(
  
  # ── Polioviruses ── navy → sky blue ──────────────────────────────────────
  "PV1"               = "#003087",   # deep navy
  "PV2"               = "#0066CC",   # royal blue
  "PV3"               = "#56B4E9",   # sky blue
  "EVC99"             = "#56B4E9",   # sky blue
  
  # ── CVA13 + subgroups ── warm spectrum (burgundy → gold) ──────────────────
  "Other CVA13"       = "#6B0F1A",   # dark burgundy
  "CVA13 (Kenya)"     = "#C1121F",   # blood red
  "CVA13 (Malawi)"    = "#FB8500",   # pumpkin orange
  "CVA13 (Cameroon)"  = "#FFB703"    # golden yellow
)

# =============================================================================
# FUNCTIONS — Panel A
# =============================================================================
read_fasta <- function(filepath) {
  dna         <- readDNAStringSet(filepath)
  seqs        <- as.character(dna)
  names(seqs) <- sub(" .*", "", names(seqs))
  seqs
}

is_subgroup_suffix <- function(token) {
  grepl("^[A-Za-z]+(-\\d{4})?$", token) | token == "Others"
}

parse_groups <- function(seqs, query_pattern) {
  parsed <- lapply(names(seqs), function(nm) {
    if (grepl(query_pattern, nm, ignore.case = TRUE)) {
      return(data.frame(name=nm, is_ref=FALSE, species="QUERY",
                        subgroup=NA_character_, group_label=nm,
                        stringsAsFactors=FALSE))
    }
    parts       <- strsplit(nm, "_")[[1]]
    species     <- parts[1]
    last        <- parts[length(parts)]
    subgroup    <- if (length(parts) >= 3 && is_subgroup_suffix(last)) last else NA_character_
    group_label <- if (!is.na(subgroup)) paste0(species," (",subgroup,")") else species
    data.frame(name=nm, is_ref=TRUE, species=species,
               subgroup=subgroup, group_label=group_label,
               stringsAsFactors=FALSE)
  })
  do.call(rbind, parsed)
}

sliding_similarity <- function(query_str, ref_str, window, step,
                               min_informative = MIN_INFORMATIVE) {
  q      <- strsplit(query_str, "")[[1]]
  r      <- strsplit(ref_str,   "")[[1]]
  n      <- length(q)
  starts <- seq(1, n - window + 1, by = step)
  positions    <- numeric(length(starts))
  similarities <- numeric(length(starts))
  unambiguous  <- c("A","T","G","C","a","t","g","c")
  for (i in seq_along(starts)) {
    s       <- starts[i];  e <- s + window - 1
    qw      <- q[s:e];     rw <- r[s:e]
    both_ok <- (qw %in% unambiguous) & (rw %in% unambiguous)
    total   <- sum(both_ok)
    matches <- if (total > 0) sum(qw[both_ok] == rw[both_ok]) else 0L
    positions[i]    <- (s + e) / 2
    similarities[i] <- if (total >= min_informative) matches/total*100 else NA_real_
  }
  data.frame(position = positions, similarity = similarities)
}

group_similarity <- function(query_str, member_names, seqs, window, step) {
  sim_list <- lapply(member_names, function(nm) {
    sliding_similarity(query_str, seqs[[nm]], window, step)$similarity
  })
  ref_pos  <- sliding_similarity(query_str, seqs[[member_names[1]]], window, step)$position
  sim_mat  <- do.call(cbind, sim_list)
  mean_sim <- rowMeans(sim_mat, na.rm = TRUE)
  sd_sim   <- if (ncol(sim_mat) > 1) apply(sim_mat, 1, sd, na.rm=TRUE) else rep(0, nrow(sim_mat))
  all_na   <- apply(sim_mat, 1, function(x) all(is.na(x)))
  mean_sim[all_na] <- NA_real_;  sd_sim[all_na] <- NA_real_
  data.frame(position=ref_pos, mean_sim=mean_sim, sd_sim=sd_sim,
             lower=pmax(mean_sim-sd_sim,0), upper=pmin(mean_sim+sd_sim,100))
}

# ── Focal test: CVA13 groups and the PV serotypes are coloured ───────────────
is_focal_label <- function(x) grepl(TARGET_PATTERN, x) | x %in% FOCAL_SPECIES

# ── Resolve color map: focal groups colored, all others grey ─────────────────
resolve_color_map <- function(group_labels, focal_colors, grey_color) {
  color_map <- setNames(rep(grey_color, length(group_labels)), group_labels)
  for (lbl in group_labels) {
    is_focal <- is_focal_label(lbl)
    if (is_focal) {
      if (lbl %in% names(focal_colors)) {
        color_map[lbl] <- focal_colors[lbl]
      } else {
        fallback <- scales::hue_pal()(1)
        color_map[lbl] <- fallback
        cat("    Auto-colour (focal group):", lbl, "\n")
      }
    }
  }
  color_map
}

# =============================================================================
# PANEL A — Similarity plot
# =============================================================================
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
cat("\n=== PANEL A: Similarity Plot ===\n")

cat("\n[A1] Reading alignment ...\n")
seqs <- read_fasta(ALIGNMENT_FILE)
lens <- nchar(seqs)
if (length(unique(lens)) > 1) stop("Sequences are NOT all the same length — re-align first.")
aln_len <- lens[1]
cat("    Sequences:", length(seqs), " | Alignment:", aln_len, "bp\n")

cat("\n[A2] Parsing groups (query: '", QUERY_PATTERN, "') ...\n", sep="")
meta       <- parse_groups(seqs, QUERY_PATTERN)

# ── Rename "<species> (Others)" → "Other <species>"; collapse PV1/2/3 to one group each ─
meta <- meta %>%
  dplyr::mutate(
    group_label = sub("^(.*) \\(Others\\)$", "Other \\1", group_label),
    group_label = ifelse(species %in% FOCAL_SPECIES, species, group_label)
  )

query_rows <- meta[!meta$is_ref, ]
if (nrow(query_rows) == 0) stop("Query pattern '", QUERY_PATTERN, "' not found.")
query_name <- query_rows$name[1]
query_str  <- seqs[[query_name]]
cat("    Query:", query_name, "\n")
q_chars <- strsplit(query_str, "")[[1]]
cat(sprintf("    N content: %.1f%%  |  Gap content: %.1f%%\n",
            mean(toupper(q_chars)=="N")*100, mean(q_chars=="-")*100))

# ── Tag focal vs background groups ───────────────────────────────────────────
ref_meta <- meta[meta$is_ref, ] %>%
  dplyr::mutate(
    is_focal = is_focal_label(group_label)
  )

# ── Order: grey first, focal on top (drawn last = visible on top) ─────────────
ordered_labels <- ref_meta %>%
  dplyr::distinct(species, subgroup, group_label, is_focal) %>%
  dplyr::arrange(is_focal, species, is.na(subgroup), subgroup) %>%
  dplyr::pull(group_label)

cat("\n    Focal groups (colored):\n")
ref_meta %>%
  dplyr::filter(is_focal) %>%
  dplyr::distinct(group_label) %>%
  dplyr::pull(group_label) %>%
  sort() %>%
  { cat("      ", paste(., collapse="\n      "), "\n") }

cat("\n    Background groups (grey):\n")
ref_meta %>%
  dplyr::filter(!is_focal) %>%
  dplyr::distinct(group_label) %>%
  dplyr::pull(group_label) %>%
  sort() %>%
  { cat("      ", paste(., collapse="\n      "), "\n") }

color_map <- resolve_color_map(ordered_labels, FOCAL_COLORS, GREY_COLOR)

cat("\n[A3] Computing similarity ...\n")
sim_list <- lapply(ordered_labels, function(lbl) {
  members       <- meta$name[meta$is_ref & meta$group_label == lbl]
  cat(sprintf("    %-40s %d seq(s)\n", lbl, length(members)))
  d             <- group_similarity(query_str, members, seqs, WINDOW_SIZE, STEP_SIZE)
  d$group_label <- lbl
  d
})
sim_data             <- do.call(rbind, sim_list)
sim_data$group_label <- factor(sim_data$group_label, levels = ordered_labels)

# ── Tag focal in sim_data ─────────────────────────────────────────────────────
sim_data <- sim_data %>%
  dplyr::mutate(
    is_focal = is_focal_label(as.character(group_label))
  )

# ── Legend: collapse grey groups into "Other EV-C" ───────────────────────────
sim_data <- sim_data %>%
  dplyr::mutate(
    legend_label = dplyr::case_when(
      is_focal ~ as.character(group_label),
      TRUE     ~ "Other EV-C"
    )
  )

focal_groups      <- unique(as.character(sim_data$group_label[sim_data$is_focal]))
all_legend_levels <- c(sort(focal_groups), "Other EV-C")
sim_data$legend_label <- factor(sim_data$legend_label, levels = all_legend_levels)

legend_colors <- c(color_map[focal_groups], "Other EV-C" = GREY_COLOR)

write.table(sim_data, file.path(OUTDIR,"similarity_data.tsv"),
            sep="\t", row.names=FALSE, quote=FALSE)

cat("\n[A4] Building Panel A plot ...\n")

panel_A <- ggplot() +
  # ── Grey background lines first ───────────────────────────────────────────
geom_ribbon(
  data = sim_data %>% dplyr::filter(!is_focal),
  aes(x=position, ymin=lower, ymax=upper, group=group_label),
  fill=GREY_COLOR, alpha=0.06, colour=NA
) +
  geom_line(
    data = sim_data %>% dplyr::filter(!is_focal),
    aes(x=position, y=mean_sim, group=group_label, colour=legend_label),
    linewidth=0.45, alpha=0.35, na.rm=TRUE
  ) +
  # ── Focal colored lines on top ────────────────────────────────────────────
geom_ribbon(
  data = sim_data %>% dplyr::filter(is_focal),
  aes(x=position, ymin=lower, ymax=upper,
      group=group_label, fill=legend_label),
  alpha=0.10, colour=NA
) +
  geom_line(
    data = sim_data %>% dplyr::filter(is_focal),
    aes(x=position, y=mean_sim,
        group=group_label, colour=legend_label),
    linewidth=1.05, na.rm=TRUE
  ) +
  scale_colour_manual(
    name   = "Group / Subgroup",
    values = legend_colors,
    breaks = all_legend_levels
  ) +
  scale_fill_manual(values=legend_colors, guide="none") +
  scale_x_continuous(
    name   = "Genome position (nt)",
    breaks = seq(0, aln_len, 500),
    labels = scales::comma,
    expand = c(0.01, 0)
  ) +
  scale_y_continuous(
    name   = "Nucleotide Similarity (%)",
    limits = c(MIN_IDENTITY, 102),
    breaks = seq(MIN_IDENTITY, 100, 10),
    expand = c(0, 0)
  ) +
  labs(
    tag      = "C",
    subtitle = paste0("Query: ", query_name,
                      "  \u2022  Window: ", WINDOW_SIZE, " bp",
                      "  \u2022  Step: ", STEP_SIZE, " bp")
  ) +
  guides(
    colour = guide_legend(
      title        = "Group / Subgroup",
      override.aes = list(linewidth=2.5, fill=NA),
      ncol         = 1
    )
  ) +
  theme_bw(base_size=12) +
  theme(
    plot.tag           = element_text(size=28),
    plot.subtitle      = element_text(size=12, colour="gray45"),
    legend.position    = "right",
    legend.key.width   = unit(0.8, "cm"),
    legend.key.height  = unit(0.35, "cm"),
    legend.title       = element_text(size=12, face="bold"),
    legend.text        = element_text(size=12),
    legend.spacing.y   = unit(0.05, "cm"),
    legend.margin      = margin(0, 0, 0, 2),
    axis.text          = element_text(size=12),
    axis.title         = element_text(size=12),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    plot.margin        = margin(5, 5, 5, 5)
  )

# =============================================================================
# SAVE OUTPUTS
# =============================================================================
cat("\n=== Saving outputs ===\n")

save_fig <- function(plot, filename, width=FIG_WIDTH, height=FIG_HEIGHT,
                     dpi=FIG_DPI, ...) {
  ggsave(filename=filename, plot=plot,
         width=width, height=height, units="in", dpi=dpi, ...)
  cat("    Saved:", filename, "\n")
}

save_fig(panel_A, file.path(OUTDIR, "Figure6_PanelA.pdf"),  device="pdf")
save_fig(panel_A, file.path(OUTDIR, "Figure6_PanelA.tiff"), device="tiff", compression="lzw")
save_fig(panel_A, file.path(OUTDIR, "Figure6_PanelA.png"),  device="png", dpi=300)

# =============================================================================
# DISPLAY
# =============================================================================
print(panel_A)

cat("\n\u2705 Done. All outputs saved to:", OUTDIR, "\n")
cat("   Figure6_PanelA.pdf  — vector, best for journal submission\n")
cat("   Figure6_PanelA.tiff — 600 dpi LZW, for most journals\n")
cat("   Figure6_PanelA.png  — 300 dpi, for quick preview\n")



