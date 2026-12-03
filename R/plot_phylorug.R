#' Draw a phylorug: a backbone tree with rug plots on every internal node
#'
#' [plot_phylorug()] overlays rug plots on a backbone phylogeny, compares how
#' multiple analyses treat each internal node. In presence mode, cells are black
#' (recovered) or white (absent). In support mode, cells are shaded by binned
#' support strength. The function handles canvas sizing, legend placement, and
#' font scaling automatically.
#'
#' Each internal node is drawn as either a dot (compact summary) or a rug
#' plot (full per-analysis grid). What a dot means depends on the mode. In
#' presence mode, a dot means every comparison analysis recovered the clade;
#' control this with `dot_identical`, setting it to `FALSE` to show rug
#' plots on every node, even unanimous ones. In support mode, a dot means
#' every comparison analysis recovered the clade and every one independently
#' rates it high support, control this with `dot_on_high`, setting it
#' to `FALSE` to show rug plots on every node regardless of support level. Dot
#' appearance (`dot_col`, `dot_cex`) is shared across both modes.
#'
#' @param backbone A `phylo` object representing the backbone tree.
#'
#' @param npm A named list containing the `presence` and `support` matrices,
#'  returned by [node_presence_matrix()].
#'
#' @param file Optional character string specifying the output file name or full
#'  directory path. If left as `NULL` (the default), the plot renders in the
#'  active graphics device (e.g., RStudio) for quick drafting. To avoid aspect
#'  ratio distortion caused by GUI exports and to generate perfectly scaled,
#'  publication-ready figures, provide a file path here (must end in `.pdf`,
#'  `.png`, or `.jpg`) to utilize the package's internal scaling engine.
#'
#' @param width,height Numeric. Optional canvas dimensions in inches, applied
#'  only when exporting to a `file`.If left as `NULL` (the default), the
#'  package's internal engine dynamically calculates the optimal canvas
#'  dimensions based on the tree size and legend layout.
#'
#' @param mode One of `"presence"` (default) or `"support"`.
#'
#' @param support_idx Integer (1, 2, or 3). Default is `1`. Specifies which
#'  single support matrix from the `npm` list to visualize. For example, if you
#'  generated the `npm` using `support_col = c(1, 2)`, passing `2` here tells
#'  the plotting engine to physically shade the grid cells using the second
#'  metric (stored in your list as `support_2`).
#'
#' @param thresholds Optional list overriding the built-in support cutoffs
#'   used in support mode. Each entry is a named numeric vector with two
#'   cutoffs, `high` and `moderate`, giving three tiers: values at or above
#'   `high` are **High**, values from `moderate` up to `high` are
#'   **Moderate**, and values below `moderate` are **Low**. Key each entry
#'   by metric name when `support_type` was declared in
#'   [node_presence_matrix()], or by `"universal"` when it was not.
#'   Examples:
#'   `thresholds = list(ufboot = c(high = 97, moderate = 50))` means UFBoot2
#'   values >= 97 are High, 50--96 are Moderate, and < 50 are Low.
#'   `thresholds = list(universal = c(high = 0.90, moderate = 0.50))`
#'   applies a single scale to all trees. If `NULL`
#'   (default) and `support_type` was declared, default thresholds
#'   for each metric are used. If neither `support_type` nor `thresholds` is
#'   provided, universal thresholds (0.95 / 0.80 / 0.50) are applied.
#'
#' @param n_rows,n_cols Integer. Grid shape for the rug at each node. If
#'   `NULL` (the default), a roughly square grid is chosen automatically.
#'
#' @param include_backbone Logical or character. If `FALSE` (default), the
#'   backbone does not occupy a rug cell. If `TRUE`, the backbone is added as
#'   cell 1 using universal thresholds in support mode (with a message). If a
#'   character string naming a support metric (`include_backbone = "ufboot"`),
#'   the backbone is added as cell 1 and binned against that metric's
#'   thresholds.
#'
#' @param nodes Optional. Restricts the plot to specific backbone nodes.
#'   Three ways to specify:
#'   \itemize{
#'     \item **By taxa (recommended):** a list of character vectors, each
#'       with >= 2 tip labels. phylorug finds the MRCA of each set.
#'       Example: `nodes = list(c("sp_A", "sp_B"), c("sp_C", "sp_D"))`.
#'     \item **By node ID (advanced):** a numeric vector of ape internal
#'       node IDs, as shown in `rownames(npm$presence)`. To see which
#'       taxa belong to a node, use
#'       `ape::extract.clade(backbone, node_id)$tip.label`.
#'     \item **By node label:** a character vector matching
#'       `backbone$node.label`.
#'   }
#'   If `NULL` (default), all internal nodes are plotted. When supplied,
#'   only selected nodes get dots, rugs, or support labels.
#'
#' @param legend Logical. Default `TRUE`. Controls both legends: the
#'   position legend (top-left, numbered grid mapping each cell to its
#'   analysis) and, in support mode, the threshold legend (top-right,
#'   colour key for the four support bins). Set to `FALSE` to suppress
#'   both, for example when annotating the figure manually in Inkscape
#'   or Illustrator.
#'
#' @param show_support Logical. If `TRUE` (default), backbone node support
#'   labels are drawn beside each node, and the postion legend includes a
#'   colored line naming what those numbers are.
#'
#' @param show_support_idx Optional. Controls what appears in the label on the
#'   tree AND what the legend calls it. Accepts several shapes:
#'   \itemize{
#'     \item `NULL` (default): the raw `node.label` is drawn on the tree and
#'       the legend says `<value> (backbone support)` without naming metrics.
#'     \item An integer (`1` or `2`): only that slot of a compound label
#'       (e.g. "80/95") is drawn, and the legend shows just that number.
#'     \item A named integer, e.g. `c("1" = "sh_alrt")`: same slot behaviour,
#'       and the legend adds the metric name (e.g. "SH-aLRT").
#'     \item Two named integers, e.g. `c("1" = "sh_alrt", "2" = "ufboot")`:
#'       the full compound is drawn and the legend names both metrics.
#'     \item A plain string, e.g. `"UFBoot2"`: legal only when the tree has
#'       single-value labels (no `/`). On compound labels, this is ambiguous
#'       (which slot?) and the function falls back to the raw-label behaviour
#'       with a message explaining the shape it accepts.
#'   }
#'   Recognised metric keys for named-integer form: `"ufboot"`, `"sh_alrt"`,
#'   `"lpp"`, `"posterior"`, `"jackknife"`, `"bootstrap"`, `"bremer_ratio"`,
#'   `"transfer_boot"`. Any other key is shown verbatim in the legend.
#'
#' @param support_label_cex Numeric or `NULL`. Size of the backbone support
#'   labels. Default `NULL` auto-scales with tree size.
#'
#' @param support_label_col Colour of the backbone support labels. Default
#'   `"red"`.
#'
#' @param support_label_pos Where the backbone support labels go.
#'   `"auto"` (default): each label takes the closest free spot around its
#'   node, clear of branches, rug plots, dots, tip labels and other labels.
#'   `"under"`: every label under its branch, just left of the node, with
#'   no collision check (the placement used before phylorug 0.1.1).
#'   In large trees with very short internal branches, nodes sit almost on
#'   top of each other, so their rug plots and labels crowd whatever the
#'   placement. Drawing the backbone as a cladogram with evenly spaced
#'   nodes (`use.edge.length = FALSE, node.depth = 2`, both passed to
#'   [ape::plot.phylo()]) gives every node its own space; rug plots compare
#'   clades, so branch lengths are not needed. The scale bar is then left
#'   out automatically.
#'
#' @param cell_scale Numeric multiplier on cell height. Default 0.45.
#'
#' @param x_offset,y_offset Numeric grid shift. Default 0.
#'
#' @param rug_position One of `"inside"` (default), `"outside"` or
#'  `"centre"` (`"center"` is also accepted). Controls where the node rug grid
#'  is placed relative to the backbone node: `"inside"` tucks the grid into
#'  the crook above-left (toward the root), `"outside"` places the grid to the
#'  right of the node (toward the tips), and `"centre"` puts the middle of the
#'  grid on the node.
#'
#' @param palette Colours of the rug cells, one per support tier:
#'  **High** (by default SH-aLRT >= 80, UFBoot2 >= 95, LPP >= 0.95),
#'  **Moderate** (e.g. SH-aLRT 50-79) and **Low** (below 50 or 0.50). Not
#'  recovered is always white. Presets (High / Moderate / Low /
#'  not computed):
#'  \itemize{
#'    \item `"grey"` (default): black / grey / light grey / red.
#'    \item `"classic"`: green / blue / light grey / yellow.
#'    \item `"brewer_set1"`, `"brewer_paired"`, `"brewer_dark2"`: from
#'      ColorBrewer (Set1, Paired, Dark2; Harrower and Brewer 2003), as in
#'      the RColorBrewer package. This product includes color
#'      specifications and designs developed by Cynthia Brewer
#'      (\url{https://colorbrewer2.org/}).
#'    \item `"okabe_ito"`: the colour-blind-safe Okabe-Ito colours
#'      (Okabe and Ito 2008).
#'    \item `"npg"`, `"lancet"`, `"nejm"`: journal-inspired palettes from
#'      the ggsci package (Xiao), named after Nature Publishing Group, The
#'      Lancet and NEJM.
#'    \item `"ggplot2_hue"`: the ggplot2 default colours.
#'  }
#'  Only the colour values are used; none of these packages is needed to
#'  run phylorug.
#'  For custom colours, give a named character vector with all of `high`,
#'  `moderate`, `low`, `absent` (not recovered) and `not_computed`.
#'
#' @param legend_cex Numeric. Multiplies the size of both legends (squares
#'  and text). Default `1` keeps the automatic size; `2` doubles it.
#'
#' @param scale_bar Numeric or `NULL` (default). Length of a branch-length
#'  scale bar in tree units, e.g. `0.02`, drawn at the bottom left. `NULL`
#'  draws no scale bar. Ignored for trees without branch lengths and when
#'  the tree is drawn as a cladogram (`use.edge.length = FALSE`).
#'
#' @param dot_identical Logical. Default `TRUE`. **Presence mode only.** draws
#'  a small dot on backbone nodes where every comparison tree is identical in
#'  recovering the clade. Has no effect in support mode; see `dot_on_high`
#'  for the support-mode equivalent.
#'
#' @param dot_col,dot_cex Colour and size of the identical-clade dot. Defaults
#'  are `"black"` and NULL (auto-scales). Shared by both `dot_identical`
#'  (presence mode) and `dot_on_high` (support mode).
#'
#' @param dot_on_high Logical. Default `TRUE`. **Support mode only.**
#'   Controls what a dot means there. When `TRUE`, a dot is drawn only where
#'   a clade is recovered by every comparison analysis AND every one of
#'   those analyses independently rates it high support (at or above its
#'   `high` cutoff). Anything less (not recovered everywhere, or
#'   recovered everywhere but not uniformly high) is drawn as a rug plot
#'   instead. Set to `FALSE` to turn off dots entirely in support mode:
#'   every node is then drawn as a rug plot, however
#'   strong or weak its support, the most conservative and transparent
#'   option. Has no effect in presence mode; see `dot_identical` for the
#'   presence-mode equivalent.
#'
#' @param hide_unsupported Logical. Default `TRUE`. Nodes where no comparison
#'   tree recovers the clade are left bare, the absence of both a dot and a
#'   rug signals that the clade is unique to the backbone topology. Set to
#'   `FALSE` to draw all-white rugs at these nodes, which can be useful when
#'   you want every internal node to carry a visible grid for annotation or
#'   figure editing.
#'
#' @param ... Additional arguments passed to [ape::plot.phylo()], such as
#'   `cex`, `edge.width`, `font`, `label.offset`, or `align.tip.label`.
#'   These override the automatic scaling when provided. The layout is fitted
#'   to the device: the outer margin is 2.5 % of the longer side of the page,
#'   between 0.15 and 0.5 in (set `mar` to change it), the tip labels end at
#'   the right edge of the plot area, and the legends take only the band
#'   they need. Supply `x.lim` or `y.lim` to set the limits
#'   yourself.
#'
#' @returns Invisibly, the file path if a file was written, or `NULL` if plotted
#'   directly to the active graphics device.
#'
#' @seealso [node_presence_matrix()] to build the input data,
#'   [check_taxa()] to verify taxon sets, and
#'   [add_tree()] to append trees to an existing matrix.
#'
#' @references
#' Harrower, M. and Brewer, C. A. (2003). ColorBrewer.org: an online tool
#' for selecting colour schemes for maps. *The Cartographic Journal*,
#' 40(1), 27-37.
#'
#' Okabe, M. and Ito, K. (2008). Color Universal Design (CUD): how to make
#' figures and presentations that are friendly to colorblind people.
#' \url{https://jfly.uni-koeln.de/color/}
#'
#' Xiao, N. ggsci: Scientific Journal and Sci-Fi Themed Color Palettes for
#' 'ggplot2'. R package. \url{https://CRAN.R-project.org/package=ggsci}
#'
#' @export
#'
#' @examples
#' # Build the plotting input from real trees:
#' backbone <- sample_trees[["70p_uce"]]
#' others   <- sample_trees[names(sample_trees) != "70p_uce"]
#' support_type <- c(
#'   "70p_ASTRAL_partition_entropy" = "lpp",
#'   "70p_ASTRAL_uce"               = "lpp",
#'   "70p_ghost"                    = "sh_alrt",
#'   "70p_partition_entropy"        = "sh_alrt"
#' )
#' npm_st <- node_presence_matrix(backbone, others,
#'                                support_col = 1,
#'                                support_type = support_type)
#'
#' # --- Presence mode --------------------------------------------------------
#' # Each cell shows whether an analysis recovered the backbone clade.
#' tmp <- tempfile(fileext = ".pdf")
#' plot_phylorug(backbone, npm_st, file = tmp)
#' unlink(tmp)
#'
#' # --- Support mode ---------------------------------------------------------
#' tmp2 <- tempfile(fileext = ".pdf")
#' plot_phylorug(backbone, npm_st,
#'               file         = tmp2,
#'               mode         = "support",
#'               support_idx  = 1)
#' unlink(tmp2)
#'
#' # --- Some optional controls -----------------------------------------------
#' tmp3 <- tempfile(fileext = ".pdf")
#' plot_phylorug(backbone, npm_st,
#'               file             = tmp3,
#'               include_backbone = TRUE,
#'               rug_position     = "outside")
#' unlink(tmp3)
#' # --- Restrict to specific nodes -------------------------------------------
#' # By taxa: name two or more tips whose MRCA is the node you want.
#' # Useful when you know which species define a clade of interest.
#' tmp4 <- tempfile(fileext = ".pdf")
#' plot_phylorug(backbone, npm_st,
#'               file  = tmp4,
#'               nodes = list(c("Sisyphus_schaefferi_STL44",
#'                              "Sisyphus_muricatus__STL5")))
#' unlink(tmp4)
#'
#' # By node ID: useful when exploring interactively after inspecting
#' # rownames(npm_st$presence) or ape::nodelabels() output.
#' tmp5 <- tempfile(fileext = ".pdf")
#' plot_phylorug(backbone, npm_st,
#'               file  = tmp5,
#'               nodes = as.integer(rownames(npm_st$presence))[1:2])
#' unlink(tmp5)
plot_phylorug <- function(backbone, npm,
                          file             = NULL,
                          width            = NULL,
                          height           = NULL,
                          mode             = c("presence", "support"),
                          support_idx      = 1,
                          thresholds       = NULL,
                          n_rows           = NULL,
                          n_cols           = NULL,
                          include_backbone = FALSE,
                          nodes            = NULL,
                          legend           = TRUE,
                          show_support     = TRUE,
                          show_support_idx = NULL,
                          cell_scale       = 0.45,
                          x_offset         = 0,
                          y_offset         = 0,
                          rug_position     = c("inside", "outside", "centre"),
                          dot_identical    = TRUE,
                          dot_col          = "black",
                          dot_cex           = NULL,
                          support_label_cex = NULL,
                          support_label_col = "red",
                          support_label_pos = c("auto", "under"),
                          dot_on_high      = TRUE,
                          hide_unsupported = TRUE,
                          palette          = "grey",
                          legend_cex       = 1,
                          scale_bar        = NULL,
                          ...) {
  # --- 1. Validate -----------------------------------------------------------
  if (!inherits(backbone, "phylo"))
    stop("`backbone` must be a phylo object.", call. = FALSE)
  if (!is.list(npm) || !("presence" %in% names(npm)))
    stop("`npm` must be a valid node presence matrix.", call. = FALSE)

  mode         <- match.arg(mode)
  if (identical(rug_position, "center")) rug_position <- "centre"
  rug_position <- match.arg(rug_position)
  support_label_pos <- match.arg(support_label_pos)
  if ("dot_on_very_high" %in% names(list(...))) {
    stop("`dot_on_very_high` was renamed to `dot_on_high` in phylorug 0.1.1.",
         call. = FALSE)
  }
  validate_thresholds(thresholds)
  pal <- rug_palette(palette)
  if (!is.numeric(legend_cex) || length(legend_cex) != 1L || legend_cex <= 0)
    stop("`legend_cex` must be a single positive number.", call. = FALSE)
  if (!is.null(scale_bar) &&
      (!is.numeric(scale_bar) || length(scale_bar) != 1L || scale_bar <= 0))
    stop("`scale_bar` must be NULL or a single positive number.",
         call. = FALSE)
  # --- Resolve include_backbone --
  bb_support_metric <- NULL
  if (is.character(include_backbone)) {
    bb_support_metric <- include_backbone
    include_backbone  <- TRUE
  }

  # --- Support matrix validation ---
  if (mode == "support") {
    support_key <- paste0("support_", support_idx)
    if (!(support_key %in% names(npm))) {
      available_supports <- grep("^support_", names(npm), value = TRUE)

      msg <- sprintf(
        paste0(
          "Support matrix `%s` (`support_idx = %d`) not found in `npm`.\n",
          "Available support matrices: %s"
        ),
        support_key,
        support_idx,
        if (length(available_supports) > 0) {
          paste(available_supports, collapse = ", ")
        } else {
          "none"
        }
      )

      stop(msg, call. = FALSE)
    }
  }
  presence <- npm$presence
  if (ncol(presence) < 1L)
    stop("`npm` has no comparison trees to plot.", call. = FALSE)
  if (is.null(show_support))
    show_support <- !(mode == "support" && include_backbone)

  ntip <- ape::Ntip(backbone)

  # --- 2. Build matrices -----------------------------------------------------
  support      <- NULL
  support_type <- NULL

  if (mode == "support") {
    support_type <- attr(npm, "support_type")

    if (is.null(support_type)) {
      message(
        "No `support_type` declared: values >1 are divided by 100 and ",
        "binned against universal thresholds (0.95/0.50). To use ",
        "metric-specific thresholds, pass `support_type` to ",
        "`node_presence_matrix()`. To customise the universal thresholds, ",
        "use the `thresholds` argument, e.g. ",
        "`thresholds = list(universal = c(high = 0.95, moderate = 0.50))`."
      )
    }

    support <- npm[[paste0("support_", support_idx)]]

    if (all(is.na(support))) {
      stop(
        "`mode = \"support\"` was requested, but the selected support matrix ",
        "(`support_", support_idx, "`) contains no support values (all NA). ",
        "This happens when the trees carry no node support, for example a ",
        "topology-only tree, or a BEAST/TreeAnnotator tree whose bracket ",
        "annotations ape could not import. Use `mode = \"presence\"` for ",
        "these trees, or supply trees whose node labels hold support values.",
        call. = FALSE
      )
    }

    empty_cols <- apply(support, 2, function(col) all(is.na(col)))
    if (any(empty_cols)) {
      warning(
        "These comparison tree(s) have no support values in `support_",
        support_idx, "`: ",
        paste(colnames(support)[empty_cols], collapse = ", "),
        call. = FALSE
      )
    }
  }
  if (include_backbone) {
    bb_name <- "backbone"
    bb_p <- matrix(1, nrow = nrow(presence), ncol = 1,
                   dimnames = list(rownames(presence), bb_name))
    presence <- cbind(bb_p, presence)
    if (mode == "support") {
      if (!is.null(bb_support_metric)) {
        support_type <- c(stats::setNames(bb_support_metric, bb_name), support_type)# nolint: line_length_linter.
      } else if (!is.null(support_type) && !(bb_name %in% names(support_type))) {
        message(
          "Backbone support type not declared. The backbone column will ",
          "use universal thresholds. To use metric-specific thresholds, ",
          "pass the metric name directly, e.g. `include_backbone = \"ufboot\"`."
        )
        support_type <- c(stats::setNames(NA_character_, bb_name), support_type)
      }
      bb_s <- node_support(backbone)[[paste0("support_", support_idx)]]
      bb_col <- matrix(bb_s[as.integer(rownames(presence)) - ntip],
                       ncol = 1, dimnames = list(rownames(presence), bb_name))
      support <- cbind(bb_col, support)
    }
  }
  # --- 2b. Node selection -----------------------------------------------
  keep_ids <- NULL
  if (!is.null(nodes)) {
    if (is.list(nodes)) {
      # Each element is a character vector of >= 2 tip labels defining one
      # clade by its most recent common ancestor (MRCA), resolved with
      # phangorn::mrca.phylo() -- the same package clade_keys() already
      # uses (via phangorn::Descendants()) for the reverse direction.
      bb_tips  <- backbone$tip.label
      keep_ids <- vapply(seq_along(nodes), function(i) {
        taxa <- nodes[[i]]
        if (!is.character(taxa)) {
          stop(
            "`nodes[[", i, "]]` must be a character vector of tip labels, ",
            "got class \"", class(taxa)[1], "\".",
            call. = FALSE
          )
        }
        if (length(taxa) < 2L) {
          stop(
            "`nodes[[", i, "]]` has only ", length(taxa), " taxon/taxa. ",
            "A clade needs at least 2 tips to define an internal node; a ",
            "single tip has no MRCA to place a rug on.",
            call. = FALSE
          )
        }
        missing_taxa <- setdiff(taxa, bb_tips)
        if (length(missing_taxa) > 0L) {
          stop(
            "`nodes[[", i, "]]` contains taxa not found in ",
            "`backbone$tip.label`: ",
            paste(missing_taxa, collapse = ", "), ".",
            call. = FALSE
          )
        }
        mrca <- phangorn::mrca.phylo(backbone, node = taxa)
        if (is.null(mrca)) {
          stop(
            "`nodes[[", i, "]]` resolved to no internal node. This can ",
            "happen if the taxa given are not distinct tips of `backbone`.",
            call. = FALSE
          )
        }
        as.integer(mrca)
      }, integer(1))
    } else if (is.numeric(nodes)) {
      nodes     <- as.integer(nodes)
      valid_ids <- as.integer(rownames(presence))
      bad       <- setdiff(nodes, valid_ids)
      if (length(bad) > 0L) {
        stop(
          "`nodes` contains node ID(s) not present in `npm`: ",
          paste(bad, collapse = ", "),
          ". Valid backbone internal node IDs range from ",
          min(valid_ids), " to ", max(valid_ids),
          " (see `rownames(npm$presence)`).",
          call. = FALSE
        )
      }
      keep_ids <- nodes
    } else if (is.character(nodes)) {
      if (is.null(backbone$node.label)) {
        stop(
          "`nodes` was given as character labels, but `backbone` has no ",
          "`node.label` to match against. Use integer node IDs instead ",
          "(see `rownames(npm$presence)`).",
          call. = FALSE
        )
      }
      labs <- backbone$node.label
      idx  <- match(nodes, labs)
      bad  <- nodes[is.na(idx)]
      if (length(bad) > 0L) {
        stop(
          "`nodes` contains label(s) not found in `backbone$node.label`: ",
          paste(bad, collapse = ", "), ".",
          call. = FALSE
        )
      }
      keep_ids <- idx + ntip
    } else {
      stop(
        "`nodes` must be NULL, a numeric vector of node IDs, a character ",
        "vector of node labels matching `backbone$node.label`, or a list ",
        "of character vectors (>= 2 tip labels each) giving the taxa that ",
        "define each clade of interest.",
        call. = FALSE
      )
    }

    keep_rows <- rownames(presence) %in% as.character(keep_ids)
    if (!any(keep_rows)) {
      stop("`nodes` did not match any backbone node in `npm`.", call. = FALSE)
    }
    presence <- presence[keep_rows, , drop = FALSE]
    if (!is.null(support)) {
      support <- support[keep_rows, , drop = FALSE]
    }
  }
  tree_names <- colnames(presence)
  n_tree     <- length(tree_names)

  if (is.null(n_cols)) n_cols <- choose_grid(n_tree)$n_cols
  if (is.null(n_rows)) n_rows <- ceiling(n_tree / n_cols)

  unanimous <- apply(presence, 1, function(row) all(row == 1, na.rm = FALSE))
  unsupported <- apply(presence, 1, function(row) all(row == 0, na.rm = TRUE))

  # ===================================================================
  # TWO-SOURCE SCALING
  #
  # 1. TREE elements scale with per_tip (height-based, log curve).
  #    Bigger trees means denser tips, thinner branches, smaller font.
  #
  # 2. LEGEND elements scale with canvas WIDTH (gentle variation).
  #    Width doesn't change as dramatically as height, so legends
  #    stay readable across all tree sizes.
  # ===================================================================
  dots <- list(...)

  # --- SOURCE 1: per_tip (master curve for tree elements) ---
  per_tip <- min(0.20, max(0.18, 0.35 - 0.041 * log(ntip)))

  # Tree ratios (per_tip * constant)
  r_cex     <- 4.0
  r_edge    <- 10.0
  r_support <- 3.0

  if (is.null(dots$cex))
    dots$cex <- min(0.80, max(0.55, per_tip * r_cex))
  taxa_cex <- dots$cex

  if (is.null(dots$edge.width))
    dots$edge.width <- min(2.0, max(1.5, per_tip * r_edge))
  #--------------support_cex------------------------------------------------
  support_cex <- if (is.null(support_label_cex)) {
    min(0.60, max(0.40, per_tip * r_support))
  } else {
    support_label_cex
  }
  #----------------------dot_cex-------------------------------------------
  dot_scale <- if (is.null(dot_cex)) {
    min(1.2, max(0.80, per_tip * 4.5))
  } else {
    dot_cex
  }

  # --- SOURCE 2: canvas width (for legend elements, computed after device) ---
  # Every row of both legends is one "legend row" tall: 0.8 % of the canvas
  # width (at least 0.14 in), times legend_cex. All legend text is half a row
  # high. Applied in Sections 4 and 10 once par("din") is known.
  r_leg_row   <- 0.008
  min_leg_row <- 0.14

  # --- Margins ---
  # ape::plot.phylo() ignores `mar` passed in `...`, so it is taken out here
  # and applied with par() in Section 4.
  user_mar  <- dots$mar
  dots$mar  <- NULL
  dots$family <- "sans"

  # --- 3. Device routing & Active Device Mirroring --------------------------
  if (!is.null(file)) {
    canvas <- auto_canvas(backbone = backbone, ntip = ntip,
                          n_tree = n_tree, mode = mode,
                          has_legend = legend, per_tip = per_tip,
                          taxa_cex = taxa_cex)
    w <- if (is.null(width))  canvas$width  else width
    h <- if (is.null(height)) canvas$height else height

    ext <- tolower(tools::file_ext(file))
    if (ext == "pdf") {
      grDevices::pdf(file, width = w, height = h)
    } else if (ext == "png") {
      grDevices::png(file, width = w, height = h, units = "in", res = 300)
    } else if (ext %in% c("jpg", "jpeg")) {
      grDevices::jpeg(file, width = w, height = h, units = "in", res = 300)
    } else {
      stop("Unsupported file extension. Use .pdf, .png, or .jpg", call. = FALSE)
    }
    on.exit(grDevices::dev.off(), add = TRUE)
  } else {
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(old_par), add = TRUE)

    actual_w <- graphics::par("din")[1]
    shrink   <- min(1.0, actual_w / 12.0)

    dots$cex        <- taxa_cex * shrink
    taxa_cex        <- dots$cex
    support_cex     <- support_cex * shrink
    dot_scale       <- dot_scale * shrink
    dots$edge.width <- (dots$edge.width %||% 1.5) * max(0.5, shrink)

  }
  # --- 7b. Dot vs rug classification ------------------------------------------
  # Presence mode: dot_identical alone decides. TRUE -> dot on every
  # unanimous node, rug elsewhere (unchanged from before). FALSE -> no dots
  # anywhere, every node is a rug.
  #
  # Support mode: dot_on_high alone decides; dot_identical plays no
  # part here. TRUE (default) -> dot only where a clade is unanimous AND
  # every analysis independently bins as high (see the function's
  # top-level @description); anything less is a rug. FALSE -> no dots
  # anywhere, every node is a rug regardless of unanimity or support level.
  #
  # The two switches never interact: dot_identical has no effect in support
  # mode, dot_on_high has no effect in presence mode.
  if (mode == "support") {
    if (isTRUE(dot_on_high)) {
      # bin_support() is the exact same function plot_node_rug() uses to
      # colour each cell, so "high" here can never drift from what the
      # rug plot itself would show for the same value.
      high_everywhere <- vapply(seq_len(nrow(presence)), function(i) {
        if (!unanimous[i]) return(FALSE)
        vals  <- as.numeric(support[i, ])
        types <- if (is.null(support_type)) {
          rep(NA_character_, ncol(support))
        } else {
          support_type[colnames(support)]
        }
        bins <- mapply(bin_support, vals, types,
                       MoreArgs = list(thresholds = thresholds))
        all(!is.na(bins) & bins == 3L)
      }, logical(1))

      dot_rows <- high_everywhere
      rug_rows <- !high_everywhere
    } else {
      dot_rows <- rep(FALSE, nrow(presence))
      rug_rows <- rep(TRUE, nrow(presence))
    }
  } else {
    dot_rows <- if (dot_identical) unanimous else rep(FALSE, nrow(presence))
    rug_rows <- if (dot_identical) !unanimous else rep(TRUE, nrow(presence))
  }

  # --- 4. Tight layout --------------------------------------------------------
  # Same idea as ggplot2's layout: everything that is not the tree (outer
  # margin, tip labels, legend band, scale bar) is measured in inches first,
  # and the tree gets exactly the space that is left. Nothing is guessed, so
  # no empty band is left around the figure.
  if (is.null(user_mar)) {
    # Outer margin grows with the page: 2.5 % of its longer side, kept
    # between 0.15 and 0.5 in (0.4 in on a 16 in wide figure).
    outer_in <- min(0.5, max(0.15, 0.025 * max(graphics::par("din"))))
    graphics::par(mai = rep(outer_in, 4))
  } else {
    graphics::par(mar = user_mar)
  }
  # "i" = no 4% padding around x.lim / y.lim (R's default is "r").
  graphics::par(xaxs = "i", yaxs = "i")
  pin   <- graphics::par("pin")
  w_ref <- graphics::par("din")[1]

  has_bl <- !is.null(backbone$edge.length) &&
    !isFALSE(dots$use.edge.length)
  # Legend rows (see SOURCE 2).
  leg_row_in   <- max(min_leg_row, w_ref * r_leg_row) * legend_cex
  leg_text_cex <- 3 * leg_row_in   # cex 1 = 12 pt = 1/6 in: text = half a row
  # Scale bar: drawn with the branch line width, label 1.4 x the larger of
  # the tip-label and legend text, so it stays legible on a large page.
  scale_cex <- 1.4 * max(taxa_cex, leg_text_cex)
  scale_lwd <- max(dots$edge.width %||% 1)
  scale_gap_in <- 0.15
  scale_band_in <- if (!is.null(scale_bar) && has_bl) {
    scale_gap_in +
      1.8 * graphics::strheight("0", units = "inches", cex = scale_cex)
  } else {
    0
  }
  # Legend band: as many rows as the taller legend has, plus one row of gap
  # above the tree. Position legend: one row per analysis, plus the dot row
  # and the backbone-support row when they are drawn. Threshold legend
  # (support mode): header + 3 tiers + 2 notes = 6 rows.
  bb_labs <- backbone$node.label
  bb_show <- if (is.null(bb_labs)) integer(0) else
    which(!is.na(bb_labs) & nzchar(bb_labs))
  if (!is.null(keep_ids)) bb_show <- bb_show[(bb_show + ntip) %in% keep_ids]
  n_pos_rows <- n_tree + (if (any(dot_rows)) 1L else 0L) +
    (if (show_support && length(bb_show) > 0L) 1L else 0L)
  n_leg_rows <- max(n_pos_rows, if (mode == "support") 6L else 0L)
  legend_band_in <- if (legend) (n_leg_rows + 1) * leg_row_in else 0

  # --- 4a. y.lim: tips fill the height left after the two bands -----------
  if (is.null(dots$y.lim)) {
    extra_in <- legend_band_in + scale_band_in
    if (extra_in < 0.8 * pin[2]) {
      y_range <- ntip / (1 - extra_in / pin[2])   # user units
      u_per_in <- y_range / pin[2]
      dots$y.lim <- c(0.5 - scale_band_in * u_per_in,
                      ntip + 0.5 + legend_band_in * u_per_in)
    } else {
      dots$y.lim <- c(-1, 2 * ntip)
    }
  }

  # --- 4b. x.lim: tip labels end at the right edge ------------------------
  # ape's own limit overestimates the room tip labels need. Here the scale
  # k (inches per branch-length unit) is solved exactly so that, for every
  # tip, root gap + branch + label offset + label width fits in the plot.
  is_rightward <- (is.null(dots$type) ||
                     dots$type %in% c("phylogram", "cladogram")) &&
    (is.null(dots$direction) || dots$direction == "rightwards")
  if (is.null(dots$x.lim) && is_rightward) {
    tip_x <- tip_depths(backbone, use_bl = has_bl,
                        root_edge = isTRUE(dots$root.edge),
                        node_depth = dots$node.depth %||% 1)
    if (isTRUE(dots$align.tip.label) || is.numeric(dots$align.tip.label))
      tip_x[] <- max(tip_x)
    show_tips <- !isFALSE(dots$show.tip.label)
    s_in <- if (show_tips) {
      graphics::strwidth(backbone$tip.label, units = "inches",
                         cex = taxa_cex, font = dots$font %||% 3,
                         family = "sans")
    } else {
      rep(0, ntip)
    }
    # Room left of the root: its rug plot when the rug sits left of the node
    # ("inside") or on it ("centre"), plus the root's support label, so the
    # label can take its usual spot left of the node.
    cell_in <- cell_scale * pin[2] / diff(dots$y.lim)  # tips are 1 unit apart
    rug_in  <- n_cols * cell_in
    rug_left_in <- switch(rug_position,
                          inside  = rug_in + 0.25 * cell_in,
                          centre  = rug_in / 2,
                          outside = 0)
    root_lab <- if (show_support && !is.null(bb_labs)) bb_labs[1] else NA
    root_shown <- !is.na(root_lab) && nzchar(root_lab) &&
      (is.null(keep_ids) || (ntip + 1L) %in% keep_ids)
    lab_in <- if (root_shown) {
      # Widest slash-separated part when only one slot is shown.
      parts <- if (is.null(show_support_idx)) root_lab else
        strsplit(root_lab, "/", fixed = TRUE)[[1L]]
      max(graphics::strwidth(parts, units = "inches", cex = support_cex)) +
        0.08
    } else {
      0
    }
    left_in <- 0.05 + max(0.10, rug_left_in + lab_in)
    pad_in  <- 0.03                       # italic overhang
    off_in  <- if (show_tips) 0.05 else 0 # gap between tip and label
    off_u   <- dots$label.offset %||% 0
    k <- if (is.null(dots$label.offset)) {
      min((pin[1] - left_in - off_in - pad_in - s_in) / pmax(tip_x, 1e-12))
    } else {
      min((pin[1] - left_in - pad_in - s_in) / pmax(tip_x + off_u, 1e-12))
    }
    if (is.finite(k) && k > 0) {
      dots$x.lim <- c(-left_in / k, (pin[1] - left_in) / k)
      if (is.null(dots$label.offset)) dots$label.offset <- off_in / k
    } else {
      warning("Tip labels are wider than the plot. Use a larger `width` ",
              "or a smaller `cex`.", call. = FALSE)
    }
  }

  # --- 5. Draw tree ----------------------------------------------------------
  do.call(ape::plot.phylo, c(list(x = backbone), dots))
  last_pp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)

  # --- 6. Cell geometry ------------------------------------------------------
  yy_tip <- sort(last_pp$yy[seq_len(ntip)])
  dy     <- stats::median(diff(yy_tip))
  pin    <- graphics::par("pin")
  cell_h <- dy * cell_scale
  cell_w <- cell_h * (diff(last_pp$x.lim) / pin[1]) /
    (diff(last_pp$y.lim) / pin[2])

  # Border line width for rug cells, scaled to how big each cell actually is
  # on the physical canvas. cell_h is in user coordinates; convert to inches
  # via the plot's inches-per-user-unit ratio, then take a small fraction of
  # that. Clamped so a huge tree (tiny cells) never drops to invisible and a
  # tiny tree (huge cells) never overpowers the fill colour.
  usr           <- graphics::par("usr")
  cell_h_inches <- cell_h * pin[2] / (usr[4] - usr[3])
  border_lwd    <- min(0.6, max(0.15, cell_h_inches * 4))

  # --- 7. Node support labels ------------------------------------------------
  # Two outputs from this block:
  #   1. labels drawn on the tree (via ape::nodelabels()),
  #   2. `backbone_support_line` -- red-text row for the legend (Section 10).
  # `show_support_idx` is polymorphic; see @param docs for the shapes. The
  # dispatch resolves to two internal values used below:
  #   - metric_name_str: NULL, or the string(s) to show in the legend
  #     (e.g. "SH-aLRT", "SH-aLRT / UFBoot2"), or "" for "no name known"
  #   - slot: NULL (use whole label) or integer (which slash-separated slot)
  backbone_support_line <- NULL
  backbone_value_str    <- NULL
  label_txt             <- NULL   # labels drawn later for centred rugs
  label_nodes           <- NULL

  if (show_support && !is.null(backbone$node.label)) {
    labs <- backbone$node.label

    # Pretty-name lookup for recognised metric keys (mirrors draw_threshold_legend)
    pretty_name <- c(ufboot = "UFBoot2", sh_alrt = "SH-aLRT", lpp = "LPP",
                     posterior = "Posterior", jackknife = "Jackknife",
                     bootstrap = "Bootstrap", bremer_ratio = "Bremer",
                     transfer_boot = "Transfer boot")

    # Does this tree carry compound labels? Sample non-NA/non-empty labels only.
    non_empty <- labs[!is.na(labs) & nzchar(labs)]
    is_compound <- any(grepl("/", non_empty, fixed = TRUE))

    slot            <- NULL
    metric_name_str <- NULL

    # Pretty display name for a metric key; unknown keys are shown as given
    # rather than erroring (pretty_name[[k]] on a missing key would error,
    # so this uses %in% first).
    display_name <- function(k) {
      if (k %in% names(pretty_name)) pretty_name[[k]] else k
    }

    if (is.null(show_support_idx)) {
      # Default: raw label on tree, no metric name in legend.

    } else if (is.numeric(show_support_idx) &&
               length(show_support_idx) == 1L) {
      # Bare number (1 or 2): slot pointer only, no metric name.
      slot <- as.integer(show_support_idx)

    } else if (is.character(show_support_idx) &&
               !is.null(names(show_support_idx))) {
      # Named vector, e.g. c("1" = "sh_alrt") or
      # c("1" = "sh_alrt", "2" = "ufboot"): names are slot positions,
      # values are metric keys. (Note: this is a named *character* vector,
      # not numeric -- is.numeric() would never match it.)
      slot_pos <- suppressWarnings(as.integer(names(show_support_idx)))
      if (anyNA(slot_pos)) {
        message(
          "`show_support_idx` names must be slot numbers ",
          "(e.g. c(\"1\" = \"ufboot\")), got: ",
          paste(names(show_support_idx), collapse = ", "),
          ". Falling back to raw labels without naming the metrics."
        )
      } else {
        keys <- unname(show_support_idx)[order(slot_pos)]
        metric_name_str <- paste(
          vapply(keys, display_name, character(1), USE.NAMES = FALSE),
          collapse = " / "
        )
        # One named slot: draw only that slot. Several: draw the full label.
        if (length(slot_pos) == 1L) slot <- slot_pos
      }

    } else if (is.character(show_support_idx) &&
               length(show_support_idx) == 1L) {
      # Plain string. Legal only when labels are single-value (no "/").
      if (is_compound) {
        message(
          "`show_support_idx` was passed as \"", show_support_idx,
          "\", but the backbone's node labels are compound (contain '/'). ",
          "This shape isn't recognised for compound labels -- falling back ",
          "to raw labels without naming the metrics. To specify which slot ",
          "is which metric, pass e.g. show_support_idx = ",
          "c(\"1\" = \"ufboot\", \"2\" = \"sh_alrt\")."
        )
      } else {
        metric_name_str <- display_name(show_support_idx)
      }
    }
    # Slice by slot if requested.
    if (!is.null(slot)) {
      labs <- vapply(labs, function(lbl) {
        if (is.na(lbl) || !nzchar(lbl)) return(lbl)
        parts <- strsplit(lbl, "/", fixed = TRUE)[[1L]]
        if (length(parts) >= slot) parts[slot] else lbl
      }, character(1), USE.NAMES = FALSE)
    }

    show <- which(!is.na(labs) & nzchar(labs))
    if (!is.null(keep_ids)) {
      show <- show[(show + ntip) %in% keep_ids]
    }
    if (length(show) > 0) {
      node_ids <- show + ntip
      num <- suppressWarnings(as.numeric(labs[show]))
      # as.character() formats each value on its own: format() would give
      # every label the same number of decimals ("100.0" next to "93.5").
      txt <- ifelse(is.na(num), labs[show], as.character(round(num, 2)))
      # Labels are drawn after the dots and rugs (Section 9b), where each
      # one is placed in the first free spot around its node.
      label_txt   <- txt
      label_nodes <- node_ids
      # Pick a real numeric example from what was actually drawn on the tree.
      # Accept "100", "63.8", "100/95" etc. -- anything that's digits, dots
      # and slashes only. Skip anything like "Root" or "NodeA". If nothing
      # numeric exists, keep the row (so the reader sees the metric name)
      # but show "NA" in the value column.
      is_numeric_label <- function(s) grepl("^[0-9./]+$", s)
      numeric_hits     <- txt[vapply(txt, is_numeric_label, logical(1))]
      backbone_value_str <- if (length(numeric_hits) > 0L) {
        numeric_hits[1L]
      } else {
        "NA"
      }
      # The label column string. Metric name only appears when the user
      # named one via show_support_idx (Section 7 dispatch above).
      backbone_support_line <- if (is.null(metric_name_str)) {
        "(backbone support)"
      } else {
        paste0(metric_name_str, "  (backbone support)")
      }
    }
  }

  # --- 8. Unanimous dots (Robust scaling for large trees) -------------------
  if (any(dot_rows)) {
    # Match the rows of presence that qualify for a dot
    uni_rows <- which(dot_rows)

    # Map directly via the row index to the plotted internal node coordinates
    node_ids <- as.integer(rownames(presence)[uni_rows])

    # Ensure indices fall within bounds of the current plot layout
    valid_idx <- which(node_ids > ntip & node_ids <= length(last_pp$xx))

    if (length(valid_idx) > 0) {
      plot_nodes <- node_ids[valid_idx]
      graphics::points(
        last_pp$xx[plot_nodes],
        last_pp$yy[plot_nodes],
        pch = 16,
        cex = dot_scale,
        col = dot_col
      )
    }
  }
  # --- 9. Node rugs ----------------------------------------------------------
  variable <- rug_rows

  if (hide_unsupported) {
    variable <- variable & !unsupported
  }
  if (any(variable)) {
    plot_node_rug(
      npm          = presence[variable, , drop = FALSE],
      support      = if (is.null(support)) NULL else
        support[variable, , drop = FALSE],
      support_type = support_type,
      thresholds   = thresholds,
      cell_h       = cell_h,
      cell_w       = cell_w,
      n_cols       = n_cols,
      x_offset     = x_offset,
      y_offset     = y_offset,
      rug_position = rug_position,
      border_lwd   = border_lwd,
      palette      = pal,
      last_pp      = last_pp
    )
  }

  # --- 9b. Support labels ----------------------------------------------------
  if (!is.null(label_txt)) {
    # "auto": the closest free spot around each node. "under": every label
    # under its branch, just left of the node, with no search.
    rug_ids <- as.integer(rownames(presence))[variable]
    rug_box <- rug_boxes(rug_ids, last_pp, n_cols = n_cols, n_rows = n_rows,
                         cell_w = cell_w, cell_h = cell_h,
                         rug_position = rug_position,
                         x_offset = x_offset, y_offset = y_offset)
    dot_ids <- if (any(dot_rows)) {
      as.integer(rownames(presence))[dot_rows]
    } else {
      integer(0)
    }
    place_support_labels(label_txt, label_nodes, last_pp,
                         under      = support_label_pos == "under",
                         rug_ids    = rug_ids,
                         rug_box    = rug_box,
                         dot_ids    = dot_ids,
                         dot_r_in   = 0.065 * dot_scale,
                         edge_lwd   = max(dots$edge.width %||% 1),
                         tip_labels = backbone$tip.label,
                         tip_cex    = taxa_cex,
                         tip_font   = dots$font %||% 3,
                         cex        = support_cex,
                         col        = support_label_col)
  }
  # --- 9c. Scale bar -----------------------------------------------------------
  # Drawn here, while the tree's coordinates are still active: after
  # plot_phylorug() returns, par() is restored and a bar added by the user
  # would no longer be in branch-length units.
  # No scale bar without branch lengths, including use.edge.length = FALSE.
  if (!is.null(scale_bar) && has_bl) {
    # Sits in the band reserved for it in Section 4.
    y_bar <- min(last_pp$yy) - 0.5 - graphics::yinch(scale_gap_in)
    graphics::segments(0, y_bar, scale_bar, y_bar, lwd = scale_lwd)
    # Label (the length) left-aligned under the bar, starting at the root.
    graphics::text(0, y_bar, labels = format(scale_bar), adj = c(0, 1.4),
                   cex = scale_cex, family = "sans")
  }

  # --- 10. Legends -----------------------------------------------------------
  if (legend) {
    usr      <- graphics::par("usr")
    # The outer margin (Section 4) already frames the legends, so
    # they sit flush in the top corners of the plot region.
    margin_x <- 0
    margin_y <- 0

    y0_top  <- usr[4] - margin_y
    x0_left <- usr[1] + margin_x

    # Every row of both legends is leg_row_in tall (Section 4), and all
    # legend text is the same size, so the two legends line up row by row.
    pos_text_cex <- leg_text_cex
    th_text_cex  <- leg_text_cex
    th_sq_h      <- graphics::yinch(leg_row_in)
    th_sq_w      <- graphics::xinch(leg_row_in)
    leg_cell_h   <- graphics::yinch(leg_row_in)
    leg_cell_w   <- graphics::xinch(leg_row_in)

    # Truncate long names
    max_chars     <- 35L
    display_names <- ifelse(
      nchar(tree_names) > max_chars,
      paste0(substr(tree_names, 1, max_chars - 1), "\u2026"),
      tree_names
    )

    # --- Position legend (topleft) ---
    # show_dot = any(dot_rows): Section 7b already folded in whichever
    # switch matters for this mode, so a legend row only appears when a dot
    # was actually drawn somewhere. dot_label states what a dot means under
    # whichever rule is actually running, so the legend can never describe
    # a rule that isn't the one in effect.
    # backbone_support_line is built in Section 7; NULL means no red row.
    dot_label <- if (mode == "support") {
      "Recovered with high support by all compared analyses"
    } else {
      "Recovered by all compared analyses"
    }

    draw_position_legend(
      display_names, n_cols,
      cell_w                = leg_cell_w,
      cell_h                = leg_cell_h,
      x0                    = x0_left,
      y0                    = y0_top,
      text_cex              = pos_text_cex,
      mode                  = mode,
      show_dot              = any(dot_rows),
      dot_col               = dot_col,
      backbone_support_line = backbone_support_line,
      backbone_value_str    = backbone_value_str,
      support_label_col     = support_label_col,
      dot_label             = dot_label,
      pal                   = pal
    )

    # --- Threshold legend (topright, support mode only) ---
    if (mode == "support") {
      # Starts where the tip labels start, so the key lines up with the
      # label column; right-aligned instead if it would not fit.
      tip_x   <- last_pp$xx[seq_len(ntip)]
      label_x <- (if (isTRUE(last_pp$align.tip.label)) max(tip_x) else
        max(tip_x)) + (last_pp$label.offset %||% 0)
      draw_threshold_legend(
        x0           = NULL,
        x_left       = label_x,
        x_right      = usr[2] - margin_x,
        y0           = y0_top,
        sq_h         = th_sq_h,
        sq_w         = th_sq_w,
        text_cex     = th_text_cex,
        universal    = is.null(support_type),
        support_type = support_type,
        thresholds   = thresholds,
        pal          = pal
      )
    }
  }

  invisible(if (!is.null(file)) file else NULL)
}

#' Place backbone support labels in free space
#'
#' The node is the centre of the search. Candidate spots lie in seven
#' directions around it (bottom-left, top-left, bottom-right, top-right,
#' below, above, right), each at a series of distances, from right
#' next to the node out to just past its own rug plot or dot. Every spot is
#' scored by how much it covers what is already on the plot: branches, rug
#' plots and dots of this and nearby nodes, tip labels, labels placed
#' before it, and the plot edge. Except for its own node's branches and
#' rug, a label also keeps a clearance of 30 % of its height from all of
#' these. A spot must also be closer to its own node's rug plot, dot or
#' point than to any other node's, so it is always clear whose support a
#' label is. Among the
#' free and owned spots, the one with the lowest score wins: its distance
#' from the node (in label heights) plus a penalty for leaving the usual
#' place (bottom-left 0, below 0.6, top-left and bottom-right 1, the rest
#' 1.5), so a label first slides a little further out bottom-left before
#' it flips to another side. If no spot is free and owned, the
#' least-covered owned spot that does not touch another label is used;
#' failing that, the label goes under the branch, left of the node (the
#' `"under"` spot).
#'
#' @param txt Character vector of labels.
#' @param nodes Integer node ids, one per label.
#' @param under Logical. `TRUE` puts every label in the "under" spot (under
#'   the branch, just left of the node) with no search.
#' @param last_pp Plot coordinates from [ape::plot.phylo()].
#' @param rug_ids,rug_box Node ids that carry a rug, and a matrix with one
#'   row per rug: xmin, xmax, ymin, ymax.
#' @param dot_ids,dot_r_in Node ids that carry a dot, and the dot radius in
#'   inches.
#' @param edge_lwd Branch line width.
#' @param tip_labels,tip_cex,tip_font Text, size and font of the tip labels.
#' @param cex,col Size and colour of the support labels.
#' @return Invisibly, a matrix with the chosen box (xmin, xmax, ymin, ymax)
#'   of each label.
#' @noRd
place_support_labels <- function(txt, nodes, last_pp,
                                 under = FALSE,
                                 rug_ids = integer(0),
                                 rug_box = matrix(numeric(0), ncol = 4),
                                 dot_ids = integer(0), dot_r_in = 0.06,
                                 edge_lwd = 1, tip_labels = NULL,
                                 tip_cex = 0.6, tip_font = 3,
                                 cex = 0.5, col = "red") {
  xx   <- last_pp$xx
  yy   <- last_pp$yy
  ntip <- last_pp$Ntip %||% 0L
  usr  <- graphics::par("usr")

  # Half the branch thickness in user units (1 lwd = 1/96 in).
  tx <- graphics::xinch(edge_lwd / 96 / 2)
  ty <- graphics::yinch(edge_lwd / 96 / 2)

  # --- Obstacles: one box per row (xmin, xmax, ymin, ymax) ---------------
  e  <- last_pp$edge %||% matrix(integer(0), ncol = 2)
  hz <- cbind(xx[e[, 1]], xx[e[, 2]], yy[e[, 2]] - ty, yy[e[, 2]] + ty)
  vt <- cbind(xx[e[, 1]] - tx, xx[e[, 1]] + tx,
              pmin(yy[e[, 1]], yy[e[, 2]]), pmax(yy[e[, 1]], yy[e[, 2]]))
  rx <- graphics::xinch(dot_r_in)
  ry <- graphics::yinch(dot_r_in)
  dt <- if (length(dot_ids)) {
    cbind(xx[dot_ids] - rx, xx[dot_ids] + rx,
          yy[dot_ids] - ry, yy[dot_ids] + ry)
  } else {
    matrix(numeric(0), ncol = 4)
  }
  # Tip labels, with the aligned dotted lines if any.
  lab_x <- if (isTRUE(last_pp$align.tip.label)) {
    rep(max(xx[seq_len(ntip)]), ntip)
  } else {
    xx[seq_len(ntip)]
  }
  lab_x <- lab_x + (last_pp$label.offset %||% 0)
  tw <- graphics::strwidth(tip_labels %||% rep("", ntip),
                           cex = tip_cex, font = tip_font)
  th <- graphics::strheight("Ag", cex = tip_cex) * 0.6
  tp <- cbind(xx[seq_len(ntip)], lab_x + tw,
              yy[seq_len(ntip)] - th, yy[seq_len(ntip)] + th)
  obstacles <- rbind(hz, vt, dt, rug_box, tp)
  # Which node each obstacle belongs to (0 = tip labels), so a label is
  # checked against its own node's branches and rug without a clearance
  # gap, and against everything else with one.
  owner <- c(e[, 2], e[, 1], dot_ids, rug_ids, rep(0L, nrow(tp)))

  # Total overlap of every box in `cb` (rows) with the boxes in `m`.
  overlap_all <- function(cb, m) {
    if (!nrow(m) || !nrow(cb)) return(numeric(nrow(cb)))
    w <- outer(cb[, 2], m[, 2], pmin) -
      outer(cb[, 1], m[, 1], pmax)
    h <- outer(cb[, 4], m[, 4], pmin) - outer(cb[, 3], m[, 3], pmax)
    rowSums(pmax(w, 0) * pmax(h, 0))
  }
  outside <- function(b) {
    w <- max(0, usr[1] - b[1]) + max(0, b[2] - usr[2])
    h <- max(0, usr[3] - b[3]) + max(0, b[4] - usr[4])
    (w * (b[4] - b[3]) + h * (b[2] - b[1])) * 10
  }

  placed <- matrix(NA_real_, nrow = length(txt), ncol = 4)
  # Inches -> user units on each axis.
  ux <- graphics::xinch(1)
  uy <- graphics::yinch(1)

  # Eight directions around the node, in order of preference (used only to
  # break ties between spots that are equally close to the node).
  # (No "left": that is on the node's own incoming branch.)
  dirs <- rbind(
    bottomleft  = c(-1, -1), topleft  = c(-1, 1),
    bottomright = c( 1, -1), topright = c( 1, 1),
    below       = c( 0, -1), above    = c( 0, 1),
    right       = c( 1,  0)
  )
  # Internal nodes: a label must be closer to its own node than to any of
  # these, so a reader can tell whose support it is.
  int_ids <- if (ntip > 0L) seq.int(ntip + 1L, length(xx)) else seq_along(xx)
  # What a reader sees at each internal node: its rug plot, its dot, or
  # just the node point. A label belongs to the nearest of these.
  occ_box <- cbind(xx[int_ids], xx[int_ids], yy[int_ids], yy[int_ids])
  is_dot  <- int_ids %in% dot_ids
  occ_box[is_dot, ] <- cbind(xx[int_ids][is_dot] - rx, xx[int_ids][is_dot] + rx,
                             yy[int_ids][is_dot] - ry, yy[int_ids][is_dot] + ry)
  r_hit <- match(int_ids, rug_ids)
  occ_box[!is.na(r_hit), ] <- rug_box[r_hit[!is.na(r_hit)], , drop = FALSE]

  # Top of the page first: each label claims the space under its own
  # branch before the node below it is placed.
  for (i in order(-yy[nodes], xx[nodes])) {
    nd <- nodes[i]
    x  <- xx[nd]
    y  <- yy[nd]
    w  <- graphics::strwidth(txt[i], cex = cex)
    h  <- graphics::strheight(txt[i], cex = cex)
    h_in <- h / uy
    px <- 0.125 * h_in * ux                 # gap between node and label
    py <- 0.125 * h_in * uy

    # The node's own rug or dot: only used to know how far the search must
    # reach to get past it.
    r <- match(nd, rug_ids)
    occ <- if (!is.na(r)) {
      rug_box[r, ]
    } else if (nd %in% dot_ids) {
      c(x - rx, x + rx, y - ry, y + ry)
    } else {
      c(x - tx, x + tx, y - ty, y + ty)
    }
    reach_in <- max((occ[2] - occ[1]) / ux, (occ[4] - occ[3]) / uy) +
      3 * h_in
    radii_in <- seq(0, reach_in, by = 0.25 * h_in)

    # Every candidate spot: each direction at each distance from the node.
    # The node is the centre; a spot's corner (or edge middle) sits at that
    # distance from it.
    cand <- do.call(rbind, lapply(seq_len(nrow(dirs)), function(d) {
      dx <- dirs[d, 1]
      dy <- dirs[d, 2]
      ax <- x + dx * (tx + px + radii_in * ux)
      ay <- y + dy * (ty + py + radii_in * uy)
      x1 <- if (dx < 0) ax - w else if (dx > 0) ax else ax - w / 2
      y1 <- if (dy < 0) ay - h else if (dy > 0) ay else ay - h / 2
      cbind(x1, x1 + w, y1, y1 + h, d, radii_in)
    }))

    # Only obstacles near the node matter (keeps large trees fast).
    span_x <- (reach_in + 2 * h_in) * ux + w
    span_y <- (reach_in + 2 * h_in) * uy + h
    near <- obstacles[, 2] >= x - span_x & obstacles[, 1] <= x + span_x &
      obstacles[, 4] >= y - span_y & obstacles[, 3] <= y + span_y
    own   <- near & owner == nd
    other <- near & owner != nd
    taken <- placed[!is.na(placed[, 1]), , drop = FALSE]

    # Clearance from everything except the node's own branches and rug:
    # 30 % of the label height, the same distance in x and y.
    cy <- 0.3 * h
    cx <- 0.3 * h_in * ux
    cb <- cand[, 1:4, drop = FALSE]
    cc <- cb + rep(c(-cx, cx, -cy, cy), each = nrow(cb))
    own_c <- overlap_all(cb, obstacles[own, , drop = FALSE])
    lab_c <- overlap_all(cc, taken)
    cost  <- own_c +
      overlap_all(cc, obstacles[other, , drop = FALSE]) +
      2 * lab_c +
      vapply(seq_len(nrow(cb)), function(k) outside(cb[k, ]), numeric(1))

    # Ownership: the spot must be closer to its own node's rug plot, dot or
    # point than to any other node's (gap between the boxes, in inches).
    box_dist <- function(o) {
      dx <- pmax(cb[, 1] - o[2], o[1] - cb[, 2], 0) / ux
      dy <- pmax(cb[, 3] - o[4], o[3] - cb[, 4], 0) / uy
      sqrt(dx^2 + dy^2)
    }
    me    <- match(nd, int_ids)
    d_own <- box_dist(if (is.na(me)) c(x, x, y, y) else occ_box[me, ])
    oth <- which(int_ids != nd &
                   occ_box[, 2] >= x - span_x & occ_box[, 1] <= x + span_x &
                   occ_box[, 4] >= y - span_y & occ_box[, 3] <= y + span_y)
    d_oth <- rep(Inf, nrow(cb))
    for (o in oth) d_oth <- pmin(d_oth, box_dist(occ_box[o, ]))
    owned <- d_own < d_oth

    # Score of each spot: its distance from the node (in label heights)
    # plus a penalty for leaving the usual place. Bottom-left costs
    # nothing, so a label first slides a little further out bottom-left
    # before it flips to another side; that keeps the tree easy to read.
    dir_pen <- c(bottomleft = 0, topleft = 1, bottomright = 1, topright = 1.5,
                 below = 0.6, above = 1.5, right = 1.5)[rownames(dirs)]
    score <- cand[, 6] / h_in + dir_pen[cand[, 5]]

    # 1. Free and owned: the lowest score (ties: direction order).
    # 2. Otherwise owned, never on another label: the least covered.
    # 3. Otherwise under the branch, just left of the node ("under").
    pick <- function(k) k[order(score[k], cand[k, 5])][1L]
    ok  <- if (under) integer(0) else which(cost <= 1e-12 & owned)
    ok2 <- if (under) integer(0) else which(owned & lab_c <= 1e-12)
    best <- if (length(ok)) {
      pick(ok)
    } else if (length(ok2)) {
      pick(ok2[cost[ok2] <= min(cost[ok2]) + 1e-12])
    } else {
      NA_integer_
    }
    b <- if (is.na(best)) {
      # The "under" spot: under the branch, just left of the node.
      cand[which(cand[, 5] == 1 & cand[, 6] == 0)[1L], 1:4]
    } else {
      cand[best, 1:4]
    }
    placed[i, ] <- b
    graphics::text(mean(b[1:2]), mean(b[3:4]), txt[i], cex = cex, col = col,
                   family = "sans")
  }
  invisible(placed)
}

#' Bounding boxes of the rug plots, one row per node
#'
#' Same geometry as [plot_node_rug()], so the boxes match what is drawn.
#'
#' @return A matrix with columns xmin, xmax, ymin, ymax.
#' @noRd
rug_boxes <- function(ids, last_pp, n_cols, n_rows, cell_w, cell_h,
                      rug_position = "inside", x_offset = 0, y_offset = 0) {
  if (!length(ids)) return(matrix(numeric(0), ncol = 4))
  total_w <- n_cols * cell_w
  total_h <- n_rows * cell_h
  xc <- last_pp$xx[ids] + max(last_pp$xx) * x_offset
  yc <- last_pp$yy[ids] + max(last_pp$yy) * y_offset
  if (rug_position == "inside") {
    x0 <- xc - total_w - cell_w * 0.25
    y0 <- yc + total_h + cell_h * 0.23
  } else if (rug_position == "centre") {
    x0 <- xc - total_w / 2
    y0 <- yc + total_h / 2
  } else {
    x0 <- xc + cell_w * 0.25
    y0 <- yc + total_h / 2
  }
  cbind(x0, x0 + total_w, y0 - total_h, y0)
}

#' x position of every tip, as ape::plot.phylo() places it (rightward trees)
#'
#' @param tree A phylo object.
#' @param use_bl Logical. Use branch lengths (phylogram) or not (cladogram).
#' @param root_edge Logical. Is a root edge drawn?
#' @param node_depth 1 or 2, as ape's `node.depth` (cladograms only).
#' @return Numeric vector of length Ntip.
#' @noRd
tip_depths <- function(tree, use_bl = TRUE, root_edge = FALSE,
                       node_depth = 1) {
  n <- ape::Ntip(tree)
  if (use_bl) {
    d <- ape::node.depth.edgelength(tree)[seq_len(n)]
    if (root_edge && !is.null(tree$root.edge)) d <- d + tree$root.edge
  } else {
    nd <- ape::node.depth(tree, method = node_depth)
    d  <- (max(nd) - nd)[seq_len(n)]
  }
  d
}

# auto_canvas -----------------------------------------------------------------
#' Compute canvas dimensions from actual tree properties
#'
#' Height is set by per_tip. Width is computed from three real measurements:
#'
#' 1. TREE DEPTH , if branch lengths exist, the max root-to-tip distance
#'    determines how much horizontal room the phylogram needs. Deeper trees
#'    get more space (log-scaled, so it doesn't explode). If no branch
#'    lengths, falls back to a cladogram estimate from tip count.
#'
#' 2. LABEL WIDTH , longest tip label * character width at taxa_cex.
#'
#' 3. LEGEND BAND , scales with n_tree and mode.
#'
#' This prevents unnecessary stretching when branches are short, and ensures
#' deep phylograms get enough room to show branch-length variation.
#'
#' @param backbone The backbone tree.
#' @param ntip Integer.
#' @param n_tree Integer.
#' @param mode Character.
#' @param has_legend Logical.
#' @param per_tip Numeric.
#' @param taxa_cex Numeric.
#' @noRd
auto_canvas <- function(backbone,
                        ntip,
                        n_tree     = 4L,
                        mode       = "presence",
                        has_legend = TRUE,
                        per_tip    = 0.15,
                        taxa_cex   = 0.6) {

  # --- Height ---
  height <- max(6, ntip * per_tip)

  # --- Width component 1: Tree depth (inches) ---
  has_bl <- !is.null(backbone$edge.length) &&
    length(backbone$edge.length) > 0 &&
    any(backbone$edge.length > 0, na.rm = TRUE)

  if (has_bl) {
    # Phylogram: use actual root-to-tip distance.
    # node.depth.edgelength() returns distances from root for each node/tip.
    # Max value = deepest root-to-tip path = total tree span on x-axis.
    depths    <- ape::node.depth.edgelength(backbone)
    max_depth <- max(depths)

    # Convert tree depth to inches via log scale.
    # Log prevents tiny-depth trees from being too narrow and deep trees

    tree_width <- max(2, min(8, 2 * log2(1 + max_depth * 50)))
  } else {
    # Cladogram: no branch lengths. Width from tip count (log-scaled).
    tree_width <- max(2, min(6, 1.5 * log2(ntip)))
  }

  # --- Width component 2: Label width (inches) ---
  max_nchar   <- max(nchar(backbone$tip.label))
  label_width <- max_nchar * 0.065 * taxa_cex

  # --- Width component 3: Rug space ---
  rug_width <- 0.5

  # --- Width component 4: Legend band ---
  leg_width <- 0
  if (has_legend) {
    leg_width <- max(2.5, n_tree * 0.25 + 1.5) + 3.5
  }

  # --- Total width ---
  width <- max(7, tree_width + label_width + rug_width + leg_width)

  list(width = width, height = height)
}

#' Choose a near-square grid shape for the per-node rug
#'
#' Decides how many rows and columns the rug grid at each node should have, so
#' that one cell per comparison tree forms a compact, near-square block. Given
#' `n_cells`, it takes `ceiling(sqrt(n_cells))` columns and then the rows needed
#' to hold them all: 4 trees give a 2x2 grid, 5 give 3 columns by 2 rows, 9 give
#' 3x3.
#'
#' @param n_cells Integer. Number of cells to lay out (one per comparison tree).
#'
#' @return A list with `n_rows` and `n_cols` (integers).
#'
#' @seealso [plot_phylorug()], which calls this to lay out each node's rug.
#'
#' @noRd
choose_grid <- function(n_cells) {
  n_cols <- ceiling(sqrt(n_cells))
  n_rows <- ceiling(n_cells / n_cols)
  list(n_rows = n_rows, n_cols = n_cols)
}
#' Draw the position legend (numbered grid + analysis table)
#'
#' Draws the top-left legend of [plot_phylorug()]: a numbered grid of square
#' cells (matching the rug's own layout) and, to its right, a two-column table
#' (value | label) listing each analysis, then an optional dot row and an
#' optional backbone-support row. Called once per plot when `legend = TRUE`.
#'
#' @details
#' `cell_w`/`cell_h` are the size of one table row as a square unit (same
#' physical length in x and y). The caller sizes it so the whole legend has
#' the same total height as the threshold legend. The grid spans exactly the
#' analysis rows, so grid row 1 starts level with analysis 1 and the dot and
#' backbone rows always start below the grid. Cell borders form the container,
#' the same visual language as `draw_threshold_legend()`.
#'
#' @param analyses Character vector of comparison-tree names.
#' @param n_cols Integer. Columns in the numbered grid, from `choose_grid()`.
#' @param cell_w,cell_h Numeric. One table row as a square unit, in user
#'   coordinates.
#' @param x0,y0 Numeric. Top-left anchor, in user coordinates.
#' @param text_cex Numeric. Font size for all legend text.
#' @param show_dot Logical. Draw the dot row.
#' @param dot_col Colour of the identical-clade dot.
#' @param backbone_support_line Character or NULL. Label for the backbone
#'   row; NULL skips the row.
#' @param backbone_value_str Character or NULL. Value shown in the left cell
#'   of the backbone row; NULL shows "NA".
#' @param support_label_col Colour of the backbone row text.
#' @param dot_label Character. Text of the dot row. Default
#'   `"Recovered by all compared analyses"`; the caller passes a stricter
#'   sentence in support mode when `dot_on_high = TRUE`, since a dot
#'   means something more specific there.
#'
#' @return Invisibly, the y-coordinate below the last table row.
#'
#' @noRd
draw_position_legend <- function(analyses, n_cols, cell_w, cell_h,
                                 x0, y0, text_cex = 0.5,
                                 mode = "presence",
                                 show_dot = FALSE, dot_col,
                                 backbone_support_line = NULL,
                                 backbone_value_str = NULL,
                                 support_label_col,
                                 dot_label = "Recovered by all compared analyses",
                                 pal = rug_palette("grey")) {
  n_an        <- length(analyses)
  n_grid_rows <- ceiling(n_an / n_cols)
  grid_lwd    <- 0.7
  grid_border <- "grey40"
  padx        <- cell_w * 0.4

  # --- 1. Numbered grid: square cells spanning the analysis rows ---------
  # Each grid cell is as tall as (rows / grid rows) text rows, but never
  # more than 2, so a 3 x 3 grid for 9 analyses stays the size of a 2 x 2.
  g_scale <- min(2, n_an / n_grid_rows)
  g_w     <- cell_w * g_scale
  g_h     <- cell_h * g_scale
  support_fills <- unname(pal[c("high", "moderate", "low")])
  # Chessboard squares: "white" ones are where row + column is odd. In
  # support mode they alternate moderate and low, in order (white_rank).
  ks         <- seq_len(n_an)
  is_white   <- ((ceiling(ks / n_cols) + ((ks - 1) %% n_cols) + 1) %% 2) == 1
  white_rank <- cumsum(is_white)

  for (k in seq_len(n_an)) {
    row_idx <- ceiling(k / n_cols)
    col_idx <- ((k - 1) %% n_cols) + 1
    xleft   <- x0 + (col_idx - 1) * g_w
    ytop    <- y0 - (row_idx - 1) * g_h

    if (mode == "presence") {
      cell_fill <- if ((row_idx + col_idx) %% 2 == 0) "black" else "white"
      text_col  <- if (cell_fill == "black") "white" else "black"
    } else {
      # Chessboard, like the presence legend: the "black" squares take the
      # high colour, and the "white" squares alternate moderate and low.
      # For a 2 x 2 grid this gives high, moderate / low, high.
      fill_idx <- if (!is_white[k]) {
        1L
      } else if (white_rank[k] %% 2 == 1) {
        2L
      } else {
        3L
      }
      cell_fill <- support_fills[fill_idx]
      text_col  <- if (fill_idx %in% c(1, 2)) "white" else "black"
    }

    graphics::rect(xleft, ytop - g_h, xleft + g_w, ytop,
                   col = cell_fill, border = grid_border, lwd = grid_lwd)
    graphics::text(xleft + g_w / 2, ytop - g_h / 2,
                   labels = k, cex = text_cex, col = text_col,
                   family = "sans")
  }

  # --- 2. Table rows: analyses, then dot, then backbone -------------------
  rows <- lapply(seq_len(n_an), function(k) {
    list(value = as.character(k), label = analyses[k],
         col = "black", is_dot = FALSE)
  })
  if (isTRUE(show_dot)) {
    rows <- c(rows, list(list(value = "",
                              label = dot_label,
                              col = "black", is_dot = TRUE)))
  }
  if (!is.null(backbone_support_line)) {
    rows <- c(rows, list(list(value = backbone_value_str %||% "NA",
                              label = backbone_support_line,
                              col = support_label_col, is_dot = FALSE)))
  }

  # --- 3. Column widths measured from actual content -----------------------
  vals  <- vapply(rows, function(r) r$value, character(1))
  labs  <- vapply(rows, function(r) r$label, character(1))
  val_w <- max(cell_w * 1.5,
               max(graphics::strwidth(vals, units = "user", cex = text_cex)) +
                 2 * padx)
  lab_w <- max(graphics::strwidth(labs, units = "user", cex = text_cex)) +
    2 * padx

  tbl_left  <- x0 + n_cols * g_w + cell_w   # one unit gap after the grid
  tbl_mid   <- tbl_left + val_w
  tbl_right <- tbl_mid + lab_w

  # --- 4. Draw the label rows (alternating band shading, no borders) --------
  val_cx     <- (tbl_left + tbl_mid) / 2      # centre of the value column
  stripe_col <- "#F0F0F0"                     # very light grey for even rows

  for (i in seq_along(rows)) {
    r    <- rows[[i]]
    ytop <- y0 - (i - 1) * cell_h
    ybot <- ytop - cell_h
    ymid <- (ytop + ybot) / 2

    # Alternating row background (no border, just a subtle fill)
    if (i %% 2 == 0) {
      graphics::rect(tbl_left, ybot, tbl_right, ytop,
                     col = stripe_col, border = NA)
    }

    if (r$is_dot) {
      graphics::points(val_cx, ymid,
                       pch = 16, col = dot_col, cex = text_cex * 1.2)
    } else {
      graphics::text(val_cx, ymid, labels = r$value,
                     adj = c(0.5, 0.5), cex = text_cex, col = r$col,
                     family = "sans")
    }
    graphics::text(tbl_mid + padx, ymid, labels = r$label,
                   adj = c(0, 0.5), cex = text_cex, col = r$col,
                   family = "sans")
  }
  invisible(y0 - length(rows) * cell_h)
}
#' Draw the support-threshold colour key
#'
#' Draws the top-right legend of [plot_phylorug()] in support mode: the colour
#' key explaining what each cell fill means: the three tiers (High,
#' Moderate, Low), white for not recovered, and the not-computed colour.
#' Called only when `mode = "support"`.
#'
#' @details
#' Colours come from the same palette as the cells (`rug_palette()`), so
#' the legend always matches the rug plots.
#'
#' Rows stack downward from `y0`: row `i` sits `(i - 1) * (sq_h + gap)` below
#' the top, where `gap` is 40 percent of a square's height. Each row is a filled
#' square on the left plus its label, vertically centred, `text_gap` (30 percent
#' of a square's width) to its right. All coordinates are in user units; the
#' caller converts inches to user units before passing `x0`, `y0`, `sq_h`,
#' and `sq_w`.
#'
#' @param x0,y0 Numeric. Top-left anchor of the legend, in user coordinates.
#'   `x0` can be `NULL` when `x_right` is given.
#'   The caller computes `x0` so the squares plus the longest label fit against
#'   the right edge of the plot.
#' @param sq_h,sq_w Numeric. Height and width of one colour square, in user
#'   coordinates.
#' @param text_cex Numeric. Font size for the labels.
#'
#' @return Invisibly, the y-coordinate below the last row.
#'
#' @seealso [plot_phylorug()] (Section 10) for the caller, and
#'   `draw_position_legend()` for the companion numbered analysis key.
#'
#' @param x_right,x_left Numeric or `NULL`. Used when `x0` is `NULL`: the
#'   table starts at `x_left` if it fits before `x_right`, otherwise its
#'   right edge sits on `x_right`. In user coordinates.
#' @noRd
draw_threshold_legend <- function(x0, y0,
                                  sq_h, sq_w,
                                  text_cex = 0.5,
                                  universal = FALSE,
                                  support_type = NULL,
                                  thresholds = NULL,
                                  pal = rug_palette("grey"),
                                  x_right = NULL,
                                  x_left = NULL) {
  gap      <- sq_h * 0.4
  text_gap <- sq_w * 0.3

  bin_words <- c("High", "Moderate", "Low")
  fills     <- unname(pal[c("high", "moderate", "low")])
  tiers     <- c("high", "moderate", "low")

  # -- Build column headers and their four values ---------------------------
  # Numbers come from whatever bin_support() is actually using: user-passed
  # thresholds when present, otherwise default_thresholds(). This is the
  # single-source-of-truth guarantee -- the legend cannot lie about colours.
  #
  # Column count follows what the user actually has:
  #   - universal mode: one column, "Support", values as percentages
  #   - non-universal:  one column per unique support type, in the user's own
  #     order (unique() preserves first appearance), header = pretty metric name

  pretty <- c(ufboot = "UFBoot2", sh_alrt = "SH-aLRT", lpp = "LPP",
              posterior = "Posterior", jackknife = "Jackknife",
              bootstrap = "Bootstrap", bremer_ratio = "Bremer",
              transfer_boot = "Transfer boot")

  # Format one metric's four cut-offs as display strings. Always shown as
  # percentages when values are on the 0-100 scale (UFBoot2/SH-aLRT and any
  # user "universal" threshold divided-by-100'd). LPP/posterior stay 0-1.
  fmt_col <- function(type_key) {
    th <- if (!is.null(thresholds) && !is.null(thresholds[[type_key]])) {
      thresholds[[type_key]]
    } else {
      default_thresholds(type_key)
    }
    is_pct <- th[["high"]] > 1
    if (universal && !is_pct) {
      # universal mode always displays as percentages
      th <- th * 100
      is_pct <- TRUE
    }
    step <- if (is_pct) 1 else 0.01
    fmt  <- if (is_pct) {
      function(x) as.character(round(x))
    } else {
      function(x) sprintf("%.2f", x)
    }
    c(
      paste0(">=", fmt(th[["high"]])),
      paste0(fmt(th[["moderate"]]), "-", fmt(th[["high"]] - step)),
      paste0("<",  fmt(th[["moderate"]]))
    )
  }

  if (universal) {
    col_headers <- "Support (%)"
    col_values  <- list(fmt_col("universal"))
  } else {
    types_in_order <- unique(support_type)
    types_in_order <- types_in_order[!is.na(types_in_order)]
    if (length(types_in_order) == 0L) {
      # Fallback: support_type was supplied but empty -- treat as universal.
      col_headers <- "Support (%)"
      col_values  <- list(fmt_col("universal"))
    } else {
      col_headers <- vapply(types_in_order, function(t) {
        if (t %in% names(pretty)) pretty[[t]] else t
      }, character(1))
      col_values <- lapply(types_in_order, fmt_col)
    }
  }
  n_cols_th <- length(col_headers)

  # -- Column geometry ------------------------------------------------------
  # Each column reserved wide enough for its widest content (header or any
  # value in that column) plus a small padding. Bin word column measured
  # against its own longest word. All measurements in user coords so table
  # scales with the plot.
  col1_w <- max(graphics::strwidth(bin_words, units = "user",
                                   cex = text_cex)) * 1.25

  metric_col_widths <- vapply(seq_len(n_cols_th), function(k) {
    max(graphics::strwidth(
      c(col_headers[k], col_values[[k]]),
      units = "user", cex = text_cex
    ))
  }, numeric(1)) * 1.4

  # Anchor: either the left edge (x0) or the right edge (x_right) is given.
  table_w <- sq_w + text_gap + col1_w + sum(metric_col_widths)
  if (is.null(x0)) {
    x0 <- if (!is.null(x_left) && x_left + table_w <= x_right) {
      x_left
    } else {
      x_right - table_w
    }
  }
  xright <- x0 + sq_w
  col1_x <- xright + text_gap

  metric_col_x <- numeric(n_cols_th)
  running_x    <- col1_x + col1_w
  for (k in seq_len(n_cols_th)) {
    metric_col_x[k] <- running_x
    running_x <- running_x + metric_col_widths[k]
  }
  # -- Draw with modern minimal style: no cell borders, alternating shading --
  grid_lwd    <- 0.7
  grid_border <- "grey40"
  padx        <- text_gap
  stripe_col  <- "#F0F0F0"

  swatch_w    <- xright - x0
  bin_col_r   <- col1_x + col1_w
  metric_edges <- c(metric_col_x,
                    metric_col_x[n_cols_th] +
                      metric_col_widths[n_cols_th])
  table_right <- metric_edges[length(metric_edges)]

  total_rows <- 1L + length(tiers) + 2L

  # ---- Header row (bold text, no fill) ---------------------------------
  y_top_h <- y0
  y_bot_h <- y_top_h - sq_h
  y_mid_h <- (y_top_h + y_bot_h) / 2

  graphics::text(col1_x + padx, y_mid_h, "Bin", adj = c(0, 0.5),
                 cex = text_cex, family = "sans", font = 2)
  for (k in seq_len(n_cols_th)) {
    graphics::text(metric_col_x[k] + padx, y_mid_h, col_headers[k],
                   adj = c(0, 0.5), cex = text_cex, family = "sans", font = 2)
  }

  # ---- Four bin rows (swatch + bin word + values) ----------------------
  for (i in seq_along(tiers)) {
    ytop <- y_bot_h - (i - 1) * sq_h
    ybot <- ytop - sq_h
    ymid <- (ytop + ybot) / 2
    row_num <- 1L + i

    if (row_num %% 2 == 0) {
      graphics::rect(xright, ybot, table_right, ytop,
                     col = stripe_col, border = NA)
    }

    graphics::rect(x0, ybot, xright, ytop,
                   col = fills[i], border = grid_border, lwd = grid_lwd)
    graphics::text(col1_x + padx, ymid, bin_words[i], adj = c(0, 0.5),
                   cex = text_cex, family = "sans")
    for (k in seq_len(n_cols_th)) {
      graphics::text(metric_col_x[k] + padx, ymid, col_values[[k]][i],
                     adj = c(0, 0.5), cex = text_cex, family = "sans")
    }
  }

  # ---- Two note rows (swatch + label, no cell borders) -----------------
  note_rows <- list(
    list(fill = pal[["absent"]],       label = "Clade not recovered"),
    list(fill = pal[["not_computed"]], label = "Not computed")
  )
  notes_top <- y_bot_h - length(tiers) * sq_h
  for (i in seq_along(note_rows)) {
    r    <- note_rows[[i]]
    ytop <- notes_top - (i - 1) * sq_h
    ybot <- ytop - sq_h
    ymid <- (ytop + ybot) / 2
    row_num <- 1L + length(tiers) + i

    if (row_num %% 2 == 0) {
      graphics::rect(xright, ybot, table_right, ytop,
                     col = stripe_col, border = NA)
    }

    graphics::rect(x0, ybot, xright, ytop,
                   col = r$fill, border = grid_border, lwd = grid_lwd)
    graphics::text(col1_x + padx, ymid, r$label, adj = c(0, 0.5),
                   cex = text_cex, family = "sans")
  }

  invisible(notes_top - length(note_rows) * sq_h)
}
