# =============================================================================
# README figures (phylorug 0.1.1)
#
# Makes the two figures shown on the GitHub landing page and the website:
#   man/figures/README-presence.png  presence mode (black / white)
#   man/figures/README-support.png   support mode, "classic" palette,
#                                    backbone support = SH-aLRT only
#
# The tree is real (bundled sample_trees), pruned to a small clade so the
# rug plots are readable on a web page. These are illustrations, not results.
# For display only, the one very long branch is shortened (step 6); the
# README says so.
# Run from the package root: source("data-raw/readme_figures.R")
# =============================================================================

library(phylorug)
library(ape)
library(phangorn)

# --- 1. Bundled data --------------------------------------------------------
data(sample_trees)
backbone <- sample_trees[["70p_uce"]]
others   <- sample_trees[names(sample_trees) != "70p_uce"]

support_type <- c(
  "70p_ASTRAL_partition_entropy" = "lpp",
  "70p_ASTRAL_uce"               = "lpp",
  "70p_ghost"                    = "sh_alrt",
  "70p_partition_entropy"        = "sh_alrt"
)

# --- 2. Choose a small clade (7-9 tips) -------------------------------------
grow_to_size <- function(tree, node, target_min = 7) {
  repeat {
    tips <- phangorn::Descendants(tree, node, type = "tips")[[1]]
    if (length(tips) >= target_min) return(tips)
    parent <- phangorn::Ancestors(tree, node, type = "parent")
    if (length(parent) == 0) return(tips)
    node <- parent
  }
}
chosen_tips <- backbone$tip.label[grow_to_size(backbone, 18)]

# --- 3. Prune all trees to that clade ---------------------------------------
sub_backbone <- ape::keep.tip(backbone, chosen_tips)
sub_others   <- lapply(others, ape::keep.tip, tip = chosen_tips)

# --- 4. Clean tip labels to binomials (same change in every tree) -----------
clean_names <- function(tree) {
  tree$tip.label <- gsub("_+[A-Za-z]*[0-9]+$", "", tree$tip.label)
  tree$tip.label <- gsub("_", " ", tree$tip.label)
  tree
}
sub_backbone <- clean_names(sub_backbone)
sub_others   <- lapply(sub_others, clean_names)

# --- 5. Matrix --------------------------------------------------------------
sub_npm <- node_presence_matrix(sub_backbone, sub_others,
                                support_col  = 1,
                                support_type = support_type)

# --- 6. Shorten the longest branch, for display only ------------------------
# Done after the matrix is built, so clades and support are untouched: only
# the drawing changes. The longest branch is cut to the length of the
# second-longest one. sub_backbone keeps the real lengths.
plot_backbone <- sub_backbone
el <- plot_backbone$edge.length
el[which.max(el)] <- sort(el, decreasing = TRUE)[2]
plot_backbone$edge.length <- el

# --- 7. Figures -------------------------------------------------------------
common <- list(backbone = plot_backbone, npm = sub_npm,
               width = 10.3, height = 4.3,
               cell_scale = 0.4, cex = 0.9, font = 3, dot_cex = 1.4,
               align.tip.label = TRUE)

# Presence mode is always black / white: palettes only colour support tiers.
do.call(plot_phylorug, c(common, list(
  file         = "man/figures/README-presence.png",
  mode         = "presence",
  rug_position = "outside",
  show_support = FALSE)))

do.call(plot_phylorug, c(common, list(
  file              = "man/figures/README-support.png",
  mode              = "support",
  palette           = "classic",
  rug_position      = "outside",
  show_support      = TRUE,
  show_support_idx  = c("1" = "sh_alrt"),   # first value only (SH-aLRT)
  support_label_cex = 0.55)))
