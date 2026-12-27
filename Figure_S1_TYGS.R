# ============================================================================
# Genome BLAST distance phylogeny (Supplementary Figure S1)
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
#   Render the original TYGS GBDP d5 phylogeny of 38 genomes, including
#   the two exploratory Taiwanese assemblies. Export the supplementary
#   figure together with its legend as a single vector PDF.
#
# Input files
#   data/figure_s1_tygs_tree.nwk
#   data/figure_s1_tip_metadata.tsv
# Source      : TYGS GBDP genome tree, trimming algorithm, distance formula d5.
# Scope       : Visualization only; topology, distances and support values are unchanged.
#
# Packages    : ape, ggplot2
#               svglite (optional for SVG); Cairo graphics for PDF/EPS.
# Usage       : Rscript Figure_S1_TYGS.R
#               or source the script in RStudio (UTF-8).
# Output      : PDF, EPS, SVG (where available), PNG, TIFF, sessionInfo.
#               See README.md for output directory and package versions.
# ============================================================================

# 01 | Dependencies ----------------------------------------------------------
suppressPackageStartupMessages({
  library(ape)
  library(ggplot2)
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
OUT_BASE <- file.path(OUT_DIR, "Figure_S1")
BASE_FAMILY <- if (.Platform$OS.type == "windows") "Arial" else "sans"
FIG_W <- 9.1
FIG_H <- 8.6
DPI <- 600
LABEL_SIZE <- 2.65
SUPPORT_SIZE <- 1.70  # mm, approximately 4.8 pt
SUPPORT_Y_OFFSET <- 0.12
SUPPORT_MIN_BRANCH <- 14  # suppress labels on very short reference edges
SUPPORT_MIN <- 70
SHOW_TAIWAN_SUPPORT <- TRUE # retain the reported exploratory sister-pair support (64)
EDGE_SIZE <- 0.20
TREE_WIDTH <- 300
LABEL_X <- 311
BRACKET_X <- 612
PLOT_X <- 650
SCALE_VALUE <- 0.025

# 03 | Input data and validation ---------------------------------------------
# Original GBDP_genomes_trimming_D5.phy, unmodified.
NEWICK <- read_source_text("figure_s1_tygs_tree.nwk")

# Tip labels and accessions from study Tables S1, S6 and S9B.
METADATA_TSV <- read_source_text("figure_s1_tip_metadata.tsv")

# Replace only exact terminal names for ape compatibility with spaces.
# These internal ID substitutions do not affect topology or branch lengths.
m <- read.delim(text = METADATA_TSV, sep = "\t", stringsAsFactors = FALSE,
                check.names = FALSE)
stopifnot(nrow(m) == 38L, !anyDuplicated(m$id), !anyDuplicated(m$original_tip))
safe_newick <- NEWICK
for (i in seq_len(nrow(m))) {
  token <- paste0(m$original_tip[i], ":")
  stopifnot(grepl(token, safe_newick, fixed = TRUE))
  safe_newick <- gsub(token, paste0(m$id[i],":"), safe_newick, fixed = TRUE)
}
tree <- ape::read.tree(text = safe_newick)
nt <- ape::Ntip(tree)
stopifnot(nt == 38L, setequal(tree$tip.label, m$id),
          length(tree$edge.length) == nrow(tree$edge),
          all(is.finite(tree$edge.length)), all(tree$edge.length >= 0))
A <- m$id[m$lineage == "A"]
B <- m$id[m$lineage == "B"]
taiwan <- m$id[m$exploratory]
stopifnot(length(A) == 7L, length(B) == 10L, length(taiwan) == 2L,
          ape::is.monophyletic(tree, A), ape::is.monophyletic(tree, B),
          ape::is.monophyletic(tree, c(A, B)))
stopifnot(as.numeric(tree$node.label[ape::getMRCA(tree, c(A, B))-nt]) == 100,
          as.numeric(tree$node.label[ape::getMRCA(tree, taiwan)-nt]) == 64)

# 04 | Phylogram construction ------------------------------------------------
# Monochrome layout with true linear distances and original TYGS root/order.
root <- setdiff(tree$edge[, 1], tree$edge[, 2])
stopifnot(length(root) == 1L)
children <- split(tree$edge[, 2], tree$edge[, 1])
length_by_child <- setNames(tree$edge.length, tree$edge[, 2])
n <- nt+tree$Nnode
dist <- ypos <- rep(NA_real_, n)
order_tips <- integer()
visit <- function(node, d) {
  dist[node] <<- d
  ch <- children[[as.character(node)]]
  if (is.null(ch)) {
    ypos[node] <<- length(order_tips)
    order_tips <<- c(order_tips, node)
  } else {
    for (k in ch) visit(k, d+length_by_child[as.character(k)])
    ypos[node] <<- (min(ypos[ch])+max(ypos[ch]))/2
  }
}
visit(root, 0)
stopifnot(length(order_tips) == nt, all(is.finite(dist)), all(is.finite(ypos)))
factor <- TREE_WIDTH/max(dist)
xpos <- 6+dist*factor

branches <- data.frame(child = tree$edge[, 2],
                       x = xpos[tree$edge[, 1]], xend = xpos[tree$edge[, 2]],
                       y = ypos[tree$edge[, 2]], yend = ypos[tree$edge[, 2]])
joints <- do.call(rbind, lapply(names(children), function(k) {
  ch <- children[[k]]
  i <- as.integer(k)
  data.frame(x = xpos[i], xend = xpos[i], y = min(ypos[ch]), yend = max(ypos[ch]))
}))

# 05 | Taxon annotations and support values ----------------------------------
# Italicize species names, use superscript T for type strains,
# and bold CJM-achromo-021T. Keep the exploratory dagger in roman text.
q <- function(s) encodeString(s, quote = '"')
make_label <- function(i) {
  r <- m[i, ]
  tax <- paste0(if (r$proposed_type) "bolditalic(" else "italic(",
                q(r$species),")")
  strain <- paste0(if (r$novel) "sp. nov. " else "", r$strain)
  st <- if (r$proposed_type) paste0("bold(", q(strain),")") else q(strain)
  if (r$is_type) st <- paste0(st, if (r$proposed_type) "^bold(T)" else "^T")
  ac <- q(paste0("(", r$accession,")", if (r$exploratory) " \u2020" else ""))
  if (r$proposed_type) ac <- paste0("bold(", ac,")")
  paste(tax, st, ac, sep = "~")
}
m$expr <- vapply(seq_len(nrow(m)), make_label, character(1))
# Check each plotmath expression before plotting.
invisible(lapply(m$expr, function(s) parse(text = s)))
tips <- data.frame(id = tree$tip.label, x = xpos[seq_len(nt)],
                   y = ypos[seq_len(nt)])
tips$expr <- m$expr[match(tips$id, m$id)]
stopifnot(!anyNA(tips$expr))

# Selected support values: >=70 plus the exploratory Taiwan sister-pair.
nodes <- nt+seq_len(tree$Nnode)
support_num <- suppressWarnings(as.numeric(tree$node.label))
taiwan_node <- ape::getMRCA(tree, taiwan)
show <- !is.na(support_num) & nodes != root &
        (support_num >= SUPPORT_MIN | (SHOW_TAIWAN_SUPPORT & nodes == taiwan_node))
support <- branches[match(nodes[show], branches$child), , drop = FALSE]
support$label <- tree$node.label[show]
# Selected support labels, placed consistently above their incoming edges.
# Do not shift support labels into the adjacent clade. Omit only labels
# that cannot fit on very short reference edges. All values remain in the
# original TYGS Newick, and all focal clade labels are retained.
focal_nodes <- c(ape::getMRCA(tree, c(A, B)),
                 ape::getMRCA(tree, A), ape::getMRCA(tree, B), taiwan_node)
was_selected <- nrow(support)
support <- support[(support$xend - support$x) >= SUPPORT_MIN_BRANCH |
                   support$child %in% focal_nodes, , drop = FALSE]
support$label_x <- (support$x + support$xend) / 2
support$label_y <- support$y - SUPPORT_Y_OFFSET
message("Support labels shown: ", nrow(support)," of ", was_selected,
        " eligible nodes; original tree unchanged.")

brackets <- do.call(rbind, lapply(c("A","B"), function(k) {
  ids <- m$id[m$lineage == k]
  z <- ypos[match(ids, tree$tip.label)]
  stopifnot(!anyNA(z), max(z)-min(z)+1 == length(z))
  data.frame(group = k, ymin = min(z)-.35, ymax = max(z)+.35, ymid = mean(range(z)))
}))

# Scale bar uses exactly the same linear factor as every branch.
scale_draw <- SCALE_VALUE*factor
sy <- nt+.35

p <- ggplot() +
  geom_segment(data = branches, aes(x = x, xend = xend, y = y, yend = yend),
               linewidth = EDGE_SIZE, colour = "black") +
  geom_segment(data = joints, aes(x = x, xend = xend, y = y, yend = yend),
               linewidth = EDGE_SIZE, colour = "black") +
  geom_segment(data = tips, aes(x = x, xend = LABEL_X-2, y = y, yend = y),
               linetype = "dotted", linewidth = .11, colour = "grey72") +
  geom_text(data = support, aes(x = label_x, y = label_y, label = label),
            family = BASE_FAMILY, size = SUPPORT_SIZE, hjust = .5, vjust = 0,
            colour = "black") +
  geom_text(data = tips, aes(x = LABEL_X, y = y, label = expr), parse = TRUE,
            family = BASE_FAMILY, size = LABEL_SIZE, hjust = 0, vjust = .5) +
  geom_segment(data = brackets, aes(x = BRACKET_X, xend = BRACKET_X, y = ymin, yend = ymax),
               linewidth = .27, colour = "black") +
  geom_segment(data = brackets, aes(x = BRACKET_X-4, xend = BRACKET_X, y = ymin, yend = ymin),
               linewidth = .22, colour = "black") +
  geom_segment(data = brackets, aes(x = BRACKET_X-4, xend = BRACKET_X, y = ymax, yend = ymax),
               linewidth = .22, colour = "black") +
  geom_text(data = brackets, aes(x = BRACKET_X+5, y = ymid, label = group),
            family = BASE_FAMILY, fontface = "bold", size = 2.8, hjust = 0) +
  annotate("segment", x = 6, xend = 6+scale_draw, y = sy, yend = sy,
           linewidth = .30, colour = "black") +
  annotate("text", x = 6+scale_draw/2, y = sy-.23, label = "0.025",
           family = BASE_FAMILY, size = 2.35, vjust = 0) +
  scale_x_continuous(limits = c(0, PLOT_X), expand = c(0, 0)) +
  scale_y_reverse(limits = c(nt+1.15, -.65), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void(base_family = BASE_FAMILY) +
  theme(plot.margin = margin(7, 8, 7, 8, unit = "pt"),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA))

print(p)

# 06 | Figure export ---------------------------------------------------------
# SVG/PDF/EPS are vector formats. Raster exports are 600 dpi.
if (capabilities("cairo")) {
  ggsave(paste0(OUT_BASE,".pdf"), p, device = grDevices::cairo_pdf,
         width = FIG_W, height = FIG_H, units = "in", family = BASE_FAMILY, bg = "white")
  ggsave(paste0(OUT_BASE,".eps"), p, device = grDevices::cairo_ps,
         width = FIG_W, height = FIG_H, units = "in", onefile = FALSE,
         family = BASE_FAMILY, fallback_resolution = DPI, bg = "white")
} else {
  warning("Cairo is not available; PDF/EPS skipped because Unicode typography may fail.")
}
if (requireNamespace("svglite", quietly = TRUE)) {
  ggsave(paste0(OUT_BASE,".svg"), p, device = svglite::svglite,
         width = FIG_W, height = FIG_H, units = "in", bg = "white")
} else if (capabilities("cairo")) {
  ggsave(paste0(OUT_BASE,".svg"), p, device = grDevices::svg,
         width = FIG_W, height = FIG_H, units = "in", bg = "white")
} else warning("Install svglite for SVG export.")
ggsave(paste0(OUT_BASE,".png"), p, width = FIG_W, height = FIG_H, units = "in",
       dpi = DPI, bg = "white")
ggsave(paste0(OUT_BASE,".tiff"), p, width = FIG_W, height = FIG_H, units = "in",
       dpi = DPI, compression = "lzw", bg = "white")
writeLines(capture.output(sessionInfo()), paste0(OUT_BASE,"_sessionInfo.txt"))
message("Figure S1 completed: ", OUT_BASE)

# 07 | Supplementary PDF with figure legend ----------------------------------
# Draw the original figure without resizing and place its legend below it.
# A single vector PDF is suitable for the journal supplementary upload.
write_supplement_pdf <- function(plot, filename) {
  if (!capabilities("cairo")) stop("Cairo support is required for supplementary PDF export.")
  caption_height <- 1.30
  grDevices::cairo_pdf(filename, width = FIG_W, height = FIG_H + caption_height,
                       family = BASE_FAMILY, bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(
    layout = grid::grid.layout(2, 1, heights = grid::unit(c(FIG_H, caption_height), "inches"))
  ))
  print(plot, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1),
        newpage = FALSE)
  grid::pushViewport(grid::viewport(layout.pos.row = 2, layout.pos.col = 1))
  caption <- list(
    expression(bold("Fig. S1.")~"Genome BLAST distance phylogeny of 17 candidate genomes of"~
                  italic("Achromobacter siphonis")~"sp. nov."),
    "and 21 reference genomes inferred using the Type (Strain) Genome Server (TYGS), the trimming algorithm",
    "and distance formula d5. Selected internal nodes are labelled with pseudo-bootstrap support values (%),",
    "including the value of 64 % for the Taiwanese sister pair. Brackets indicate lineages A and B.",
    "The type strain CJM-achromo-021ᵀ is highlighted in bold. The two lower-completeness Taiwanese assemblies",
    "retained for exploratory comparisons are marked with a dagger (†). Genome assembly accessions are",
    "indicated in parentheses. The scale bar represents 0.025 GBDP distance units."
  )
  for (i in seq_along(caption)) {
    grid::grid.text(caption[[i]],
      x = grid::unit(14, "pt"),
      y = grid::unit(1, "npc") - grid::unit(6 + 12 * (i - 1), "pt"),
      just = c("left", "top"),
      gp = grid::gpar(fontfamily = BASE_FAMILY, fontsize = 9.5, col = "black")
    )
  }
  grid::popViewport(2)
}
write_supplement_pdf(p, file.path(OUT_DIR, "Supplementary_Figure_S1.pdf"))
message("Supplementary Figure S1 with legend exported to: ", OUT_DIR)
