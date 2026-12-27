# ============================================================================
# Pairwise genomic relatedness matrix (Figure 3)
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
#   Render the combined triangular matrix of minimum reciprocal ANI and
#   digital DNA-DNA hybridization (dDDH, formula d4) for 15 primary genomes.
#   The 105 distinct genome pairs are displayed in phylogenomic order.
#
# Input files
#   data/figure_3_pairwise_relatedness.tsv
#   data/figure_3_genome_metadata.tsv
# Source      : FastANI 1.34 and TYGS; Tables S7 and S9.
# Scope       : Visualization of precomputed values; no estimation or imputation.
#
# Packages    : ggplot2
#               svglite (optional for SVG); Cairo graphics for PDF/EPS.
# Usage       : Rscript Figure_3_ANI_dDDH.R
#               or source the script in RStudio (UTF-8).
# Output      : PDF, EPS, SVG (where available), PNG, TIFF, sessionInfo.
#               See README.md for output directory and package versions.
# ============================================================================

# 01 | Dependencies ----------------------------------------------------------
suppressPackageStartupMessages(library(ggplot2))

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
FIG_W <- 7.2
FIG_H <- 8.30
DPI <- 600
BASE_FAMILY <- "sans"  # use "Arial" if installed
CELL_TEXT_PT <- 7.0
AXIS_TEXT_PT <- 8.0
GROUP_TEXT_PT <- 9.0

# Independent, linear, sequential colour scales.
ANI_LIMITS <- c(96, 100)
D4_LIMITS <- c(65, 100)
ANI_COLOURS <- c("#E5F2F8","#A5CADF","#4E88B0","#123E65")
D4_COLOURS <- c("#FAEDD9","#EBC18C","#BD7442","#793618")

# 03 | Input data and validation ---------------------------------------------
SOURCE_VALUES <- read_source_text("figure_3_pairwise_relatedness.tsv")
METADATA <- read_source_text("figure_3_genome_metadata.tsv")

meta <- read.delim(text = METADATA, sep = "\t", stringsAsFactors = FALSE)
pairs <- read.delim(text = SOURCE_VALUES, sep = "\t", stringsAsFactors = FALSE)
ids <- meta$id
n <- length(ids)
stopifnot(n == 15L, nrow(pairs) == choose(n, 2), !anyDuplicated(ids),
          all(meta$lineage == rep(c("A","B"), c(7, 8))))
ani <- dd <- matrix(NA_real_, n, n, dimnames = list(ids, ids))
for (k in seq_len(nrow(pairs))) {
  i <- match(pairs$genome1[k], ids); j <- match(pairs$genome2[k], ids)
  stopifnot(!is.na(i), !is.na(j), i != j, is.na(ani[i, j]))
  ani[i, j] <- ani[j, i] <- pairs$ANI[k]
  dd[i, j] <- dd[j, i] <- pairs$dDDH_d4[k]
}
stopifnot(sum(is.finite(ani)) == 210L, sum(is.finite(dd)) == 210L,
          all(ani[upper.tri(ani)] >= ANI_LIMITS[1]),
          all(ani[upper.tri(ani)] <= ANI_LIMITS[2]),
          all(dd[lower.tri(dd)] >= D4_LIMITS[1]),
          all(dd[lower.tri(dd)] <= D4_LIMITS[2]),
          all(dd[1:7, 8:15] < 70))

# 04 | Matrix construction and visual encoding -------------------------------
# Render actual numeric values, no clustering or imputation.
# Coordinates are in inches; matrix position is fixed relative to the device.
L <- 1.43; BOT <- 1.05; SIDE <- 5.55; S <- SIDE/n; TOP <- BOT+SIDE
pt_to_mm <- 25.4/72.27
to_colour <- function(v, limits, col) {
  palette <- grDevices::colorRampPalette(col)(256)
  idx <- 1L + floor(pmax(0, pmin(1, (v-limits[1])/diff(limits)))*255)
  palette[idx]
}
ink <- function(hex) {
  rgb <- grDevices::col2rgb(hex)/255
  rgb <- ifelse(rgb <= 0.04045, rgb/12.92, ((rgb+0.055)/1.055)^2.4)
  lum <- as.numeric(c(0.2126, 0.7152, 0.0722) %*% rgb)
  ifelse(lum < .179, "white", "#171717")
}
cells <- expand.grid(i = seq_len(n), j = seq_len(n))
cells$x <- L+(cells$j-0.5)*S
cells$y <- TOP-(cells$i-0.5)*S
cells$val <- NA_real_
cells$label <- "\u2014"
cells$fill <- "#E7E7E7"
cells$textcol <- "#666666"
u <- cells$i < cells$j
d <- cells$i > cells$j
cells$val[u] <- ani[cbind(cells$i[u], cells$j[u])]
cells$val[d] <- dd[cbind(cells$i[d], cells$j[d])]
cells$label[u] <- sprintf("%.2f", cells$val[u])
cells$label[d] <- sprintf("%.1f", cells$val[d])
cells$fill[u] <- to_colour(cells$val[u], ANI_LIMITS, ANI_COLOURS)
cells$fill[d] <- to_colour(cells$val[d], D4_LIMITS, D4_COLOURS)
cells$textcol[u|d] <- ink(cells$fill[u|d])
# Use actual strain designations and mark the proposed type strain in bold.
face <- ifelse(meta$id == "CJM-achromo-021","bold","plain")
lab_y <- data.frame(x = L-0.19*S, y = TOP-(seq_len(n)-.5)*S,
                    label = meta$label, face = face)
lab_x <- data.frame(x = L+(seq_len(n)-.5)*S, y = TOP+.2*S,
                    label = meta$label, face = face)
boundary <- L+7*S
# Legends: separate ranges and a 70% dDDH marker.
GAP <- .27; BW <- (SIDE-GAP)/2; CY <- .41; CH <- .145
make_bar <- function(x0, limits, col) {
  edges <- seq(x0, x0+BW, length.out = 257)
  v <- seq(limits[1], limits[2], length.out = 256)
  data.frame(xmin = edges[-257], xmax = edges[-1], ymin = CY, ymax = CY+CH,
             fill = to_colour(v, limits, col))
}
bar <- rbind(make_bar(L, ANI_LIMITS, ANI_COLOURS),
             make_bar(L+BW+GAP, D4_LIMITS, D4_COLOURS))
bar_bounds <- data.frame(xmin = c(L, L+BW+GAP),
                         xmax = c(L+BW, L+2*BW+GAP),
                         ymin = CY, ymax = CY+CH)
ani_ticks <- 96:100; dd_ticks <- c(65, 70, 80, 90, 100)
ticks <- rbind(data.frame(value = ani_ticks,
                          x = L+(ani_ticks-ANI_LIMITS[1])/diff(ANI_LIMITS)*BW),
               data.frame(value = dd_ticks,
                          x = L+BW+GAP+(dd_ticks-D4_LIMITS[1])/diff(D4_LIMITS)*BW))
mark70 <- L+BW+GAP+(70-D4_LIMITS[1])/diff(D4_LIMITS)*BW
legend_labels <- data.frame(
  x = c(L+BW/2, L+BW+GAP+BW/2),
  y = CY+CH+.09,
  label = c("ANI (%)  \u00b7  upper triangle","dDDH (d4, %)  \u00b7  lower triangle"))
groups <- data.frame(x0 = c(L+.035, L+7*S+.035),
                     x1 = c(L+7*S-.035, L+SIDE-.035),
                     label = c("Lineage A","Lineage B"))
groups$x <- (groups$x0+groups$x1)/2
GY <- 7.96
g <- ggplot() +
  geom_rect(data = cells, aes(xmin = x-S/2, xmax = x+S/2,
                          ymin = y-S/2, ymax = y+S/2, fill = fill),
            colour = "white", linewidth = .19) +
  geom_text(data = cells, aes(x = x, y = y, label = label, colour = textcol),
            family = BASE_FAMILY, size = CELL_TEXT_PT*pt_to_mm) +
  annotate("segment", x = boundary, xend = boundary, y = BOT, yend = TOP,
           colour = "#424242", linewidth = .335, lineend = "butt") +
  annotate("segment", x = L, xend = L+SIDE, y = TOP-7*S, yend = TOP-7*S,
           colour = "#424242", linewidth = .335, lineend = "butt") +
  annotate("rect", xmin = L, xmax = L+SIDE, ymin = BOT, ymax = TOP,
           colour = "#505050", fill = NA, linewidth = .21) +
  geom_text(data = lab_y, aes(x = x, y = y, label = label, fontface = face),
            size = AXIS_TEXT_PT*pt_to_mm, hjust = 1, family = BASE_FAMILY) +
  geom_text(data = lab_x, aes(x = x, y = y, label = label, fontface = face),
            size = AXIS_TEXT_PT*pt_to_mm, hjust = 0, angle = 90, family = BASE_FAMILY) +
  geom_segment(data = groups, aes(x = x0, xend = x1), y = GY, yend = GY,
               linewidth = .25, colour = "#383838") +
  geom_segment(data = groups, aes(x = x0, xend = x0), y = GY, yend = GY-.10,
               linewidth = .25, colour = "#383838") +
  geom_segment(data = groups, aes(x = x1, xend = x1), y = GY, yend = GY-.10,
               linewidth = .25, colour = "#383838") +
  geom_text(data = groups, aes(x = x, label = label), y = GY+.13, vjust = 0,
            fontface = "bold", size = GROUP_TEXT_PT*pt_to_mm, family = BASE_FAMILY) +
  geom_rect(data = bar, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = fill),
            linewidth = 0, colour = NA) +
  geom_rect(data = bar_bounds, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = NA, colour = "#333333", linewidth = .16) +
  annotate("segment", x = mark70, xend = mark70, y = CY, yend = CY+CH,
           linewidth = .36, linetype = "dashed", colour = "#555555") +
  geom_segment(data = ticks, aes(x = x, xend = x), y = CY, yend = CY-.038,
               linewidth = .2, colour = "#333333") +
  geom_text(data = ticks, aes(x = x, label = value), y = CY-.065, vjust = 1,
            family = BASE_FAMILY, size = 7.8*pt_to_mm) +
  geom_text(data = legend_labels, aes(x = x, y = y, label = label),
            vjust = 0, size = 8.5*pt_to_mm, family = BASE_FAMILY) +
  scale_colour_identity() + scale_fill_identity() +
  coord_fixed(ratio = 1, xlim = c(0, FIG_W), ylim = c(0, FIG_H),
              expand = FALSE, clip = "off") +
  theme_void(base_family = BASE_FAMILY) +
  theme(plot.margin = margin(0, 0, 0, 0,"pt"),
        plot.background = element_rect(fill = "white", colour = NA),
        panel.background = element_rect(fill = "white", colour = NA))
print(g)

# 05 | Figure export ---------------------------------------------------------
base <- file.path(OUT_DIR, "Figure_3")
if (capabilities("cairo")) {
  ggsave(paste0(base,".pdf"), g, device = grDevices::cairo_pdf,
         width = FIG_W, height = FIG_H, units = "in", bg = "white")
  ggsave(paste0(base, ".eps"), g, device = grDevices::cairo_ps,
         width = FIG_W, height = FIG_H, units = "in", bg = "white",
         onefile = FALSE, family = BASE_FAMILY, fallback_resolution = DPI)
} else {
  ggsave(paste0(base,".pdf"), g, device = "pdf", useDingbats = FALSE,
         width = FIG_W, height = FIG_H, units = "in", bg = "white")
}
ggsave(paste0(base,".png"), g, width = FIG_W, height = FIG_H,
       units = "in", dpi = DPI, bg = "white")
ggsave(paste0(base,".tiff"), g, width = FIG_W, height = FIG_H,
       units = "in", dpi = DPI, compression = "lzw", bg = "white")
# Vector export: svglite retains editable text, useful for journal figures.
if (requireNamespace("svglite", quietly = TRUE)) {
  ggsave(paste0(base,".svg"), g, device = svglite::svglite,
         width = FIG_W, height = FIG_H, units = "in", bg = "white")
} else if (capabilities("cairo")) {
  ggsave(paste0(base,".svg"), g, device = grDevices::svg,
         width = FIG_W, height = FIG_H, units = "in", bg = "white")
} else {
  warning("SVG export unavailable. Install svglite with install.packages('svglite').")
}
write.table(ani, paste0(base,"_ANI.tsv"), sep = "\t", quote = FALSE, col.names = NA)
write.table(dd, paste0(base,"_dDDH_d4.tsv"), sep = "\t", quote = FALSE, col.names = NA)
writeLines(capture.output(sessionInfo()), paste0(base, "_sessionInfo.txt"))
message("Figure 3 exported to: ", OUT_DIR)
