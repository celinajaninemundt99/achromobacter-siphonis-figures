# ============================================================================
# Local-isolate core-gene phylogeny (Figure 1)
# ============================================================================
# Study       : Comparative genomics links hospital sink isolates to two
#               geographically distributed lineages of Achromobacter
#               siphonis sp. nov.
# Author      : Celina Janine F. Mundt
# Affiliation : Division of Clinical Bacteriology and Mycology,
#               University Hospital Basel, Basel, Switzerland
# ORCID       : 0009-0007-9681-0671
# Version     : 1.0.0
# Date        : 2026-12-27
# Language    : R (UTF-8)
#
# Purpose
#   Render the midpoint-rooted maximum-likelihood phylogeny of 35 genomes
#   from the original RAxML bipartition tree and curated tip annotations.
#
# Input files
#   data/figure_1_raxml_tree.nwk
#   data/figure_1_tip_metadata.tsv
# Source      : RAxML 8.2.12; bcgTree alignment of 107 protein markers.
# Scope       : Visualization only; no new phylogenetic inference.
#
# Packages    : ape, phangorn, ggtree, ggplot2, dplyr, tibble, scales
#               svglite (optional for SVG); Cairo graphics for PDF/EPS.
# Usage       : Rscript Figure_1_RAxML.R
#               or source the script in RStudio (UTF-8).
# Output      : PDF, EPS, SVG (where available), PNG, TIFF, sessionInfo.
#               See README.md for output directory and package versions.
# ============================================================================

# 01 | Dependencies ----------------------------------------------------------
suppressPackageStartupMessages({
  library(ape)
  library(phangorn)
  library(ggtree)
  library(ggplot2)
  library(dplyr)
  library(tibble)
})

# 02 | Paths and configuration -----------------------------------------------

resolve_script_directory <- function() {
  source_paths <- lapply(sys.frames(), function(frame) frame$ofile)
  source_paths <- Filter(
    function(path) {
      is.character(path) && length(path) == 1L && file.exists(path)
    },
    source_paths
  )

  if (length(source_paths) > 0L) {
    path <- tail(source_paths, 1L)[[1L]]
    return(dirname(normalizePath(path, winslash = "/", mustWork = TRUE)))
  }

  file_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_argument) == 1L) {
    path <- sub("^--file=", "", file_argument)
    if (file.exists(path)) {
      return(dirname(normalizePath(path, winslash = "/", mustWork = TRUE)))
    }
  }

  getwd()
}

SCRIPT_DIR <- resolve_script_directory()
DATA_DIR <- Sys.getenv(
  "ACHROMO_FIGURE_DATA_DIR",
  unset = file.path(SCRIPT_DIR, "data")
)

read_source_text <- function(filename) {
  path <- file.path(DATA_DIR, filename)
  if (!file.exists(path)) {
    stop("Required figure input not found: ", path, call. = FALSE)
  }

  paste(readLines(path, encoding = "UTF-8", warn = FALSE), collapse = "\n")
}

# Override the output directory with ACHROMO_FIGURE_DIR.
OUT_DIR <- Sys.getenv("ACHROMO_FIGURE_DIR", unset = file.path(getwd(), "figures"))
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)
OUT_BASE <- file.path(OUT_DIR, "Figure_1")
BASE_FAMILY <- if (.Platform$OS.type == "windows") "Arial" else "sans"

# Figure dimensions in inches
FIG_W <- 14.5
FIG_H <- 12.5

# Raster resolution: publication-quality raster exports.
# PDF, EPS and SVG are vector formats and do not have a fixed pixel resolution.
PNG_DPI <- 600
TIFF_DPI <- 600

# Tip labels
LABEL_SIZE <- 3.2
LABEL_OFFSET_FACTOR <- 0.006

# Bootstrap labels at internal nodes
BS_MIN_SHOW <- 70
BS_TEXT_SIZE <- 2.1
BS_NUDGE_Y <- 0.20
BS_OFFSET_FACTOR <- 0.0010
BS_BG_ALPHA <- 1.0  # Opaque background preserves vector output in EPS.

# Branch appearance
EDGE_SIZE <- 0.45

# Horizontal layout
RIGHT_EXPAND_FRAC <- 0.03
RIGHT_MARGIN_PT <- 350  # Extra room for the corrected, longer taxon labels.

# Scale bar
SCALEBAR_WIDTH <- 0.02
SCALEBAR_X <- 0.015
SCALEBAR_Y <- -0.3
SCALEBAR_TEXT <- 3.2
SCALEBAR_LINE <- 0.45

# 03 | Input data and validation ---------------------------------------------
# Original RAxML Newick and fixed metadata.
NEWICK <- read_source_text("figure_1_raxml_tree.nwk")
METADATA_TSV <- read_source_text("figure_1_tip_metadata.tsv")

tr <- ape::read.tree(text = NEWICK)
GENOME_METADATA <- read.delim(text = METADATA_TSV, sep = "\t",
                             stringsAsFactors = FALSE)
GENOME_METADATA$is_type <- as.logical(GENOME_METADATA$is_type)
GENOME_METADATA$is_novel <- as.logical(GENOME_METADATA$is_novel)
GENOME_METADATA <- GENOME_METADATA %>%
  mutate(
    label = paste0(species, ifelse(is_novel, " sp. nov.", ""), " ",
                   strain, ifelse(is_type, "^T", ""), " (", accession, ")"),
    is_novel_type = is_novel & is_type
  )
stopifnot(Ntip(tr) == 35L, nrow(GENOME_METADATA) == 35L,
          !anyDuplicated(tr$tip.label), !anyDuplicated(GENOME_METADATA$original_tip),
          setequal(tr$tip.label, GENOME_METADATA$original_tip),
          all(is.finite(tr$edge.length)), all(tr$edge.length >= 0),
          sum(GENOME_METADATA$is_novel) == 9L,
          sum(GENOME_METADATA$is_novel_type) == 1L)
tr <- phangorn::midpoint(tr)

# 04 | Taxon label formatting ------------------------------------------------
mk_expr_label <- function(
  species,
  strain,
  accession,
  is_type,
  is_novel,
  is_novel_type
) {
  sp <- encodeString(
    species,
    quote = "'"
  )
  strain_text <- paste0(
    if (is_novel) "sp. nov. " else "",
    strain
  )
  st <- encodeString(
    strain_text,
    quote = "'"
  )
  acc <- encodeString(
    paste0(
      "(",
      accession,
      ")"
    ),
    quote = "'"
  )
  ###########################################################################
  # Proposed novel type strain: entire label bold
  ###########################################################################
  if (is_novel_type) {
    sp_expr <- paste0(
      "bolditalic(",
      sp,
      ")"
    )
    strain_expr <- paste0(
      "bold(",
      st,
      ")"
    )
    acc_expr <- paste0(
      "bold(",
      acc,
      ")"
    )
  } else {
    sp_expr <- paste0(
      "italic(",
      sp,
      ")"
    )
    strain_expr <- st
    acc_expr <- acc
  }
  ###########################################################################
  # Superscript type-strain designation
  #
  # Bold superscript T for CJM-achromo-021 only.
  ###########################################################################
  if (is_type) {
    strain_expr <- paste0(
      strain_expr,
      if (is_novel_type) {
        "^bold(T)"
      } else {
        "^T"
      }
    )
  }
  paste(
    sp_expr,
    strain_expr,
    acc_expr,
    sep = "~"
  )
}
label_meta <- GENOME_METADATA %>%
  filter(
    original_tip %in% tr$tip.label
  ) %>%
  mutate(
    lab_expr = mapply(
      mk_expr_label,
      species,
      strain,
      accession,
      is_type,
      is_novel,
      is_novel_type,
      USE.NAMES = FALSE
    )
  ) %>%
  rename(
    display_label = label,
    label = original_tip
  )

# 05 | Tree layout and support labels ----------------------------------------
p0 <- ggtree(
  tr,
  layout = "rectangular",
  size = EDGE_SIZE,
  color = "black"
) +
  theme_tree() +
  theme(
    text = element_text(
      family = BASE_FAMILY
    ),
    legend.position = "none"
  )
tree_r <- max(
  p0$data$x,
  na.rm = TRUE
)
if (!is.finite(tree_r) || tree_r <= 0) {
  stop("Invalid horizontal tree extent.")
}

# Extract recorded bootstrap values.
n_tip <- length(tr$tip.label)
n_node <- tr$Nnode
if (is.null(tr$node.label)) {
  stop("Bootstrap node labels are missing.")
}
if (length(tr$node.label) != n_node) {
  stop("Unexpected number of internal node labels.")
}
support_df <- tibble(
  node = n_tip + seq_len(n_node),
  support = suppressWarnings(
    as.numeric(tr$node.label)
  )
)
if (!any(is.finite(support_df$support))) {
  stop("Bootstrap values are not numeric.")
}
if (
  any(
    support_df$support < 0 |
    support_df$support > 100,
    na.rm = TRUE
  )
) {
  stop("Bootstrap support outside the expected 0–100 range.")
}
# Place bootstrap values above and to the left of their internal nodes.
bs_offset <- BS_OFFSET_FACTOR * tree_r
node_positions <- p0$data %>%
  select(
    node,
    parent,
    x,
    y,
    isTip
  )
bs_df <- support_df %>%
  left_join(
    node_positions,
    by = "node"
  ) %>%
  filter(
    !isTip,
    is.finite(support),
    support >= BS_MIN_SHOW,
    node != parent
  ) %>%
  mutate(
    plot_x = x - bs_offset,
    plot_y = y + BS_NUDGE_Y,
    bs_label = as.character(
      round(support)
    )
  )

# Add bootstrap labels at internal nodes.
if (nrow(bs_df) > 0L) {
  p0 <- p0 +
    geom_label(
      data = bs_df,
      inherit.aes = FALSE,
      aes(
        x = plot_x,
        y = plot_y,
        label = bs_label
      ),
      family = BASE_FAMILY,
      size = BS_TEXT_SIZE,
      fill = scales::alpha(
        "white",
        BS_BG_ALPHA
      ),
      color = "black",
      label.size = 0,
      label.padding = grid::unit(
        0.025,
        "lines"
      ),
      label.r = grid::unit(
        0,
        "lines"
      ),
      hjust = 1,
      vjust = 0.5,
      show.legend = FALSE
    )
}

# Add tip labels and the evolutionary scale bar.
label_offset <- LABEL_OFFSET_FACTOR * tree_r
p_rect <- p0 %<+% label_meta +
  ggtree::geom_tiplab(
    aes(
      label = lab_expr
    ),
    parse = TRUE,
    family = BASE_FAMILY,
    size = LABEL_SIZE,
    align = FALSE,
    offset = label_offset,
    check_overlap = FALSE,
    colour = "black"
  ) +
  ggtree::geom_treescale(
    x = SCALEBAR_X,
    y = SCALEBAR_Y,
    width = SCALEBAR_WIDTH,
    fontsize = SCALEBAR_TEXT,
    linesize = SCALEBAR_LINE,
    offset = 0.25
  ) +
  coord_cartesian(
    xlim = c(
      0,
      tree_r * (1 + RIGHT_EXPAND_FRAC)
    ),
    clip = "off"
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0.06,
        0.04
      )
    )
  ) +
  theme(
    text = element_text(
      family = BASE_FAMILY
    ),
    plot.margin = margin(
      t = 8,
      r = RIGHT_MARGIN_PT,
      b = 8,
      l = 10,
      unit = "pt"
    ),
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    panel.background = element_rect(
      fill = "white",
      colour = NA
    )
  )

# 06 | Figure export ---------------------------------------------------------
print(p_rect)

# Export vector and high-resolution raster artwork.
if (!capabilities("cairo")) stop("Cairo support is required for PDF/EPS export.")
ggsave(paste0(OUT_BASE, ".pdf"), p_rect, device = grDevices::cairo_pdf,
       width = FIG_W, height = FIG_H, units = "in", bg = "white",
       family = BASE_FAMILY)
ggsave(paste0(OUT_BASE, ".eps"), p_rect, device = grDevices::cairo_ps,
       width = FIG_W, height = FIG_H, units = "in", bg = "white",
       family = BASE_FAMILY, onefile = FALSE, fallback_resolution = TIFF_DPI)
if (requireNamespace("svglite", quietly = TRUE)) {
  ggsave(paste0(OUT_BASE, ".svg"), p_rect, device = svglite::svglite,
         width = FIG_W, height = FIG_H, units = "in", bg = "white")
}
ggsave(paste0(OUT_BASE, ".png"), p_rect, width = FIG_W, height = FIG_H,
       units = "in", dpi = PNG_DPI, bg = "white")
ggsave(paste0(OUT_BASE, ".tiff"), p_rect, width = FIG_W, height = FIG_H,
       units = "in", dpi = TIFF_DPI, compression = "lzw", bg = "white")
write.table(GENOME_METADATA, paste0(OUT_BASE, "_genome_mapping.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE, fileEncoding = "UTF-8")
write.table(support_df, paste0(OUT_BASE, "_bootstrap.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(bs_df, paste0(OUT_BASE, "_bootstrap_positions.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
ape::write.tree(tr, file = paste0(OUT_BASE, "_midpoint_rooted.nwk"))
writeLines(capture.output(sessionInfo()), paste0(OUT_BASE, "_sessionInfo.txt"))
message("Figure 1 exported to: ", OUT_DIR)
