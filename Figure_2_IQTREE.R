# ============================================================================
# Expanded core-gene phylogeny (Figure 2)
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
#   Render the outgroup-rooted maximum-likelihood phylogeny of 48 genomes
#   with lineage annotations, SH-aLRT/UFBoot support and marked visual
#   truncation of the two terminal outgroup branches.
#
# Input files
#   data/figure_2_iqtree_tree.nwk
#   data/figure_2_tip_metadata.tsv
# Source      : IQ-TREE 2.4.0; 107 protein marker partitions.
# Scope       : Visualization only; original branch lengths in the input are unchanged.
#
# Packages    : ape, ggtree, ggplot2
#               svglite (optional for SVG); Cairo graphics for PDF/EPS.
# Usage       : Rscript Figure_2_IQTREE.R
#               or source the script in RStudio (UTF-8).
# Output      : PDF, EPS, SVG (where available), PNG, TIFF, sessionInfo.
#               See README.md for output directory and package versions.
# ============================================================================

# 01 | Dependencies ----------------------------------------------------------
suppressPackageStartupMessages({
  library(ape)
  library(ggtree)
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
OUT_BASE <- file.path(OUT_DIR, "Figure_2")
BASE_FAMILY <- if (.Platform$OS.type == "windows") "Arial" else "sans"
EXPORT_DETAIL <- FALSE
FIG_W <- 9.1
FIG_H <- 10.2
DPI <- 600
SH_MIN <- 80
UF_MIN <- 95
EDGE_SIZE <- 0.21
LABEL_SIZE <- 2.83
SUPPORT_SIZE <- 1.70
# X-axis layout: all non-interrupted branches use the same linear scale.
TREE_WIDTH_FULL <- 350
TREE_WIDTH_DETAIL <- 255
PLOT_X <- 650
# Remove exactly this distance from each of the two terminal OUTGROUP
# edges for the visual layout only. Mark each interruption using //.
# Set to FALSE to retain an uninterrupted phylogram at the full scale.
SHORTEN_OUTGROUPS <- TRUE
OUTGROUP_CUT <- 0.25
TYPE_ID <- "CJM-achromo-021"

# 03 | Input data and validation ---------------------------------------------
# Original IQ-TREE topology, rooted on the two outgroup strains.
NEWICK <- read_source_text("figure_2_iqtree_tree.nwk")
# Fixed tip annotations for all 48 genomes.
METADATA_TSV <- read_source_text("figure_2_tip_metadata.tsv")
tr <- ape::read.tree(text = NEWICK)
m <- read.delim(text = METADATA_TSV, stringsAsFactors = FALSE,
                check.names = FALSE)
stopifnot(Ntip(tr) == 48L, nrow(m) == 48L,
          !anyDuplicated(m$tip_id),
          setequal(tr$tip.label, m$tip_id))
m$is_type <- as.logical(m$is_type)
m$is_proposed_species <- as.logical(m$is_proposed_species)
m$is_proposed_type <- as.logical(m$is_proposed_type)
A <- m$tip_id[m$lineage == "A"]
B <- m$tip_id[m$lineage == "B"]
stopifnot(length(A) == 7L, length(B) == 8L,
          is.monophyletic(tr, A), is.monophyletic(tr, B),
          is.monophyletic(tr, c(A, B)))
focus <- c(getMRCA(tr, c(A, B)), getMRCA(tr, A), getMRCA(tr, B))
stopifnot(all(tr$node.label[focus-Ntip(tr)] == "100/100"))

# 04 | Taxon label formatting ------------------------------------------------
# Match the original figure: only binomial is italic, sp. nov. is roman;
# strain superscript T only where recorded in the mapping. The proposed
# type strain is bold in its entirety. Accessions remain in parentheses.
q <- function(x) encodeString(x, quote = '"')
make_label <- function(species, strain, accession, is_type, novel, proposed_type) {
  sp <- if (proposed_type) paste0("bolditalic(", q(species),")") else paste0("italic(", q(species),")")
  if (novel) strain <- paste0("sp. nov. ", strain)
  st <- if (proposed_type) paste0("bold(", q(strain),")") else q(strain)
  if (is_type) st <- paste0(st, if (proposed_type) "^bold(T)" else "^T")
  ac <- q(paste0("(", accession,")"))
  if (proposed_type) ac <- paste0("bold(", ac,")")
  paste(sp, st, ac, sep = "~")
}
m$lab_expr <- mapply(make_label, m$species, m$strain, m$accession,
                     m$is_type, m$is_proposed_species, m$is_proposed_type,
                     USE.NAMES = FALSE)

# 05 | Phylogram construction and export -------------------------------------
# Publication-style monochrome rectangular phylogram.
# The input tree and all actual branch lengths remain unchanged.
# Only two indicated outgroup terminal branches may be visually interrupted.
plot_phylogram <- function(tree, suffix, zoom = FALSE) {
  nt <- ape::Ntip(tree)
  root <- setdiff(tree$edge[, 1], tree$edge[, 2])
  stopifnot(length(root) == 1L, length(tree$edge.length) == nrow(tree$edge),
            all(is.finite(tree$edge.length)), all(tree$edge.length >= 0))
  n <- nt+tree$Nnode
  yy <- dd <- rep(NA_real_, n)
  kids <- split(tree$edge[, 2], tree$edge[, 1])
  # Copy the length vector; modify the plotting copy, not the Newick tree.
  physical <- setNames(tree$edge.length, tree$edge[, 2])
  display <- physical
  out_tips <- grep("^(Alcaligenes|Pigmentiphaga)_", tree$tip.label)
  interrupted <- integer()
  if (!zoom && SHORTEN_OUTGROUPS) {
    stopifnot(length(out_tips) == 2L, all(display[as.character(out_tips)]>OUTGROUP_CUT))
    display[as.character(out_tips)] <- display[as.character(out_tips)]-OUTGROUP_CUT
    interrupted <- out_tips
  }
  ordered <- integer()
  visit <- function(node, dist) {
    dd[node] <<- dist
    ch <- kids[[as.character(node)]]
    if (is.null(ch)) {
      yy[node] <<- length(ordered)
      ordered <<- c(ordered, node)
    } else {
      for (k in ch) visit(k, dist+display[as.character(k)])
      yy[node] <<- (min(yy[ch])+max(yy[ch]))/2
    }
  }
  visit(root, 0)
  width <- if (zoom) TREE_WIDTH_DETAIL else TREE_WIDTH_FULL
  factor <- width/max(dd)
  xx <- 6+dd*factor
  stopifnot(all(is.finite(xx)), all(is.finite(yy)))
  # Uniform x rescaling is only a change of drawing units. The scale bar
  # is converted using the same factor.
  edges <- data.frame(child = tree$edge[, 2],
                      x = xx[tree$edge[, 1]], xend = xx[tree$edge[, 2]],
                      y = yy[tree$edge[, 2]], yend = yy[tree$edge[, 2]])
  plain <- edges[!edges$child %in% interrupted, ]
  broken <- edges[edges$child %in% interrupted, ]
  slashes <- data.frame(x = numeric(), xend = numeric(), y = numeric(), yend = numeric())
  if (nrow(broken)>0) {
    for (i in seq_len(nrow(broken))) {
      b <- broken[i, ]
      mid <- (b$x+b$xend)/2
      stopifnot(b$xend-b$x>16)
      plain <- rbind(plain,
        data.frame(child = b$child, x = b$x, xend = mid-5, y = b$y, yend = b$y),
        data.frame(child = b$child, x = mid+5, xend = b$xend, y = b$y, yend = b$y))
      slashes <- rbind(slashes,
        data.frame(x = mid-4.5, xend = mid-.5, y = b$y+.13, yend = b$y-.13),
        data.frame(x = mid+.5, xend = mid+4.5, y = b$y+.13, yend = b$y-.13))
    }
  }
  joints <- do.call(rbind, lapply(names(kids), function(k) {
    ch <- kids[[k]];i <- as.integer(k)
    data.frame(x = xx[i], xend = xx[i], y = min(yy[ch]), yend = max(yy[ch]))
  }))
  tips <- data.frame(id = tree$tip.label, x = xx[seq_len(nt)]+4, y = yy[seq_len(nt)])
  tips$expr <- m$lab_expr[match(tips$id, m$tip_id)]
  stopifnot(!anyNA(tips$expr))
  nodes <- nt+seq_len(tree$Nnode)
  raw <- tree$node.label
  sh <- suppressWarnings(as.numeric(sub("/.*$","", raw)))
  uf <- suppressWarnings(as.numeric(sub("^.*/","", raw)))
  show <- grepl("/", raw, fixed = TRUE)&!is.na(sh)&!is.na(uf)&sh >= SH_MIN&uf >= UF_MIN&nodes != root
  foc <- ape::getMRCA(tree, c(A, B))
  a_node <- ape::getMRCA(tree, A)
  b_node <- ape::getMRCA(tree, B)
  get_desc <- function(node) {
    ch <- kids[[as.character(node)]]
    if (is.null(ch)) return(node)
    unlist(lapply(ch, get_desc), use.names = FALSE)
  }
  if (!zoom) {
    internal_focal <- vapply(nodes, function(k)
      all(tree$tip.label[get_desc(k)] %in% c(A, B)), logical(1))
    in_width <- physical[as.character(nodes)]*factor
    show <- show & (!internal_focal | nodes == foc)
    show <- show & ((in_width >= 4 & !is.na(in_width)) | nodes == foc)
  }
  # Prefer the species/lineage nodes and avoid overlapping support labels.
  q <- data.frame(node = nodes[show], x = xx[nodes[show]]-1.7,
                  y = yy[nodes[show]]-.035, label = raw[show])
  q$priority <- ifelse(q$node %in% c(foc, a_node, b_node), 0, 1)
  q <- q[order(q$priority, q$x, q$y), , drop = FALSE]
  selected <- logical(nrow(q)); occupied <- list()
  for (i in seq_len(nrow(q))) {
    box <- c(q$x[i]-nchar(q$label[i])*2.9, q$x[i], q$y[i]-.28, q$y[i])
    collision <- any(vapply(occupied, function(b)
      box[1]<b[2] && box[2]>b[1] && box[3]<b[4] && box[4]>b[3], logical(1)))
    if (!collision) { selected[i] <- TRUE;occupied[[length(occupied)+1L]] <- box }
  }
  support <- q[selected, , drop = FALSE]
  # Fixed monochrome lineage brackets just outside the focal labels.
  bracket_x <- if (zoom) 570 else 590
  brackets <- do.call(rbind, lapply(c("A","B"), function(k) {
    ids <- m$tip_id[m$lineage == k]
    z <- yy[match(ids, tree$tip.label)]
    stopifnot(!anyNA(z), max(z)-min(z)+1 == length(z))
    data.frame(group = k, ymin = min(z)-.32, ymax = max(z)+.32,
               ymid = (min(z)+max(z))/2)
  }))
  scale_value <- if (zoom) .001 else .02
  scale_draw <- scale_value*factor
  sy <- nt+.45
  p <- ggplot() +
    geom_segment(data = plain, aes(x = x, xend = xend, y = y, yend = yend),
                 linewidth = EDGE_SIZE, colour = "black") +
    geom_segment(data = joints, aes(x = x, xend = xend, y = y, yend = yend),
                 linewidth = EDGE_SIZE, colour = "black") +
    geom_segment(data = slashes, aes(x = x, xend = xend, y = y, yend = yend),
                 linewidth = .25, colour = "black") +
    geom_label(data = support, aes(x = x, y = y, label = label), family = BASE_FAMILY,
               size = SUPPORT_SIZE, fill = "white", colour = "black", label.size = 0,
               label.padding = grid::unit(.01,"lines"),
               label.r = grid::unit(0,"lines"), hjust = 1, vjust = 0) +
    geom_text(data = tips, aes(x = x, y = y, label = expr), parse = TRUE,
              family = BASE_FAMILY, size = LABEL_SIZE, hjust = 0, vjust = .5) +
    geom_segment(data = brackets, aes(x = bracket_x, xend = bracket_x, y = ymin, yend = ymax),
                 colour = "black", linewidth = .30) +
    geom_segment(data = brackets, aes(x = bracket_x-3, xend = bracket_x, y = ymin, yend = ymin),
                 colour = "black", linewidth = .22) +
    geom_segment(data = brackets, aes(x = bracket_x-3, xend = bracket_x, y = ymax, yend = ymax),
                 colour = "black", linewidth = .22) +
    geom_text(data = brackets, aes(x = bracket_x+5, y = ymid, label = group),
              hjust = 0, fontface = "bold", family = BASE_FAMILY, size = 3.0, colour = "black") +
    annotate("segment", x = 6, xend = 6+scale_draw, y = sy, yend = sy, linewidth = .32) +
    annotate("text", x = 6+scale_draw/2, y = sy-.25,
             label = format(scale_value, scientific = FALSE, trim = TRUE),
             family = BASE_FAMILY, size = 2.50, vjust = 0) +
    scale_x_continuous(limits = c(0, PLOT_X), expand = c(0, 0)) +
    scale_y_reverse(limits = c(nt+1.25, -.6), expand = c(0, 0)) +
    theme_tree() +
    theme(text = element_text(family = BASE_FAMILY), legend.position = "none",
          plot.margin = margin(5, 7, 5, 7, unit = "pt"),
          plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA))
  # No figure title, footer or in-figure explanatory text. Only the scale bar.
  h <- if (zoom) 3.85 else FIG_H
  file <- paste0(OUT_BASE, suffix)
  print(p)
  ggsave(paste0(file,".pdf"), p, width = FIG_W, height = h, device = grDevices::cairo_pdf, bg = "white", family = BASE_FAMILY)
  if (capabilities("cairo")) {
    ggsave(paste0(file, ".eps"), p, width = FIG_W, height = h, units = "in",
           device = grDevices::cairo_ps, onefile = FALSE, family = BASE_FAMILY,
           fallback_resolution = DPI, bg = "white")
  }
  ggsave(paste0(file,".png"), p, width = FIG_W, height = h, dpi = DPI, bg = "white")
  ggsave(paste0(file,".tiff"), p, width = FIG_W, height = h, dpi = DPI, compression = "lzw", bg = "white")
  if (requireNamespace("svglite", quietly = TRUE))
    ggsave(paste0(file,".svg"), p, width = FIG_W, height = h, device = svglite::svglite, bg = "white")
  invisible(p)
}

# 06 | Execution and audit output --------------------------------------------
zoom_tree <- ape::keep.tip(tr, c(A, B), root.edge = 0)
d1 <- ape::cophenetic.phylo(tr)[zoom_tree$tip.label, zoom_tree$tip.label]
d2 <- ape::cophenetic.phylo(zoom_tree)
stopifnot(ape::Ntip(zoom_tree) == 15L, max(abs(d1-d2))<1e-9,
          ape::is.monophyletic(zoom_tree, A), ape::is.monophyletic(zoom_tree, B))
p_full <- plot_phylogram(tr, "", FALSE)
if (EXPORT_DETAIL) p_detail <- plot_phylogram(zoom_tree, "_detail", TRUE)
writeLines(capture.output(sessionInfo()), paste0(OUT_BASE,"_sessionInfo.txt"))
if (SHORTEN_OUTGROUPS) message("Caption: Each of the two terminal outgroup branches was shortened by ",
  OUTGROUP_CUT," amino acid substitutions per site for visualization; interruptions are indicated by double slashes.")
message("Figure 2 exported to: ", OUT_DIR)
