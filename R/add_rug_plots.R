#' Add rug plots to a tree that is already plotted
#'
#' Draws phylorug rug plots (and dots) on top of a tree drawn by another
#' plotting function, such as [ape::plot.phylo()] or the phytools functions
#' `plotTree()`, `plotSimmap()` and `contMap()`. Use it when you want to keep
#' the other function's options (painted branches, mapped traits, branch
#' colours) and only add the rug plots. [plot_phylorug()] remains the
#' one-call option that draws the tree, rug plots and legends together.
#'
#' @details
#' ape and phytools store the position of every node of the last plotted
#' tree (`last_plot.phylo` in `ape::.PlotPhyloEnv`). `add_rug_plots()` reads
#' these positions, so the tree on screen must be the backbone used to build
#' `npm` (same tips and nodes in the same order). A tree with painted regimes
#' from `phytools::paintSubTree()` or a `contMap` object keeps the backbone's
#' node numbers and works. The function stops if the plotted tree does not have
#' the backbone's number of tips and nodes. Rightward trees (the usual
#' layout) are the main use; fan and radial layouts also work, but may need a
#' smaller `cell_scale`.
#'
#' Dots and rug plots follow the same rules as [plot_phylorug()]: in presence
#' mode a dot marks a clade recovered by every comparison analysis; in support
#' mode a dot marks a clade recovered by every analysis with support in the
#' top tier.
#' Nodes not recovered by any analysis are left bare.
#'
#' @param npm A node presence matrix from [node_presence_matrix()].
#' @param backbone The backbone `phylo` object used to build `npm`. Used to
#'   check that the plotted tree matches.
#' @param mode One of `"support"` (default) or `"presence"`.
#' @param support_idx Integer. Which support matrix to use (`support_1`,
#'   `support_2`, ...). Default `1`.
#' @param palette Cell colours; see the `palette` argument of
#'   [plot_phylorug()]. Default `"grey"`.
#' @param rug_position One of `"centre"` (default), `"inside"` or
#'   `"outside"`; see [plot_phylorug()].
#' @param cell_scale Numeric. Cell height as a fraction of the tip spacing.
#'   Default `0.45`.
#' @param thresholds Optional custom thresholds; see [plot_phylorug()].
#' @param dot_col,dot_cex Colour and size of the dots. Defaults `"black"` and
#'   `1`.
#' @param legend Logical. If `TRUE`, draws the position legend (top left) and,
#'   in support mode, the colour key (top right). Leave room for them, for
#'   example with `ylim` in `phytools::plotTree()`. Default `FALSE`.
#' @param legend_cex Numeric. Size of the legends. Default `1`.
#'
#' @return `invisible(NULL)`. Called for its side effect of drawing on the
#'   current plot.
#'
#' @seealso [plot_phylorug()] to draw tree, rug plots and legends in one call.
#'
#' @export
#'
#' @examples
#' backbone <- sample_trees[["70p_uce"]]
#' others   <- sample_trees[names(sample_trees) != "70p_uce"]
#' npm <- node_presence_matrix(backbone, others,
#'   support_type = c("70p_ASTRAL_partition_entropy" = "lpp",
#'                    "70p_ASTRAL_uce"               = "lpp",
#'                    "70p_ghost"                    = "sh_alrt",
#'                    "70p_partition_entropy"        = "sh_alrt"))
#'
#' tmp <- tempfile(fileext = ".pdf")
#' grDevices::pdf(tmp, width = 9, height = 6)
#'
#' # Any ape plot: here one clade's branches are coloured
#' cols <- rep("black", nrow(backbone$edge))
#' cols[ape::which.edge(backbone, backbone$tip.label[1:4])] <- "darkorange"
#' ape::plot.phylo(backbone, edge.color = cols, edge.width = 2,
#'                 y.lim = c(0, ape::Ntip(backbone) + 5))
#' add_rug_plots(npm, backbone, palette = "classic", legend = TRUE)
#'
#' # With phytools (if installed)
#' if (requireNamespace("phytools", quietly = TRUE)) {
#'   phytools::plotTree(backbone, ylim = c(0, ape::Ntip(backbone) + 5))
#'   add_rug_plots(npm, backbone, palette = "okabe_ito", legend = TRUE)
#' }
#' grDevices::dev.off()
#' unlink(tmp)
add_rug_plots <- function(npm, backbone,
                          mode         = c("support", "presence"),
                          support_idx  = 1,
                          palette      = "grey",
                          rug_position = c("centre", "inside", "outside"),
                          cell_scale   = 0.45,
                          thresholds   = NULL,
                          dot_col      = "black",
                          dot_cex      = 1,
                          legend       = FALSE,
                          legend_cex   = 1) {
  # --- 1. Checks ---------------------------------------------------------------
  if (!inherits(backbone, "phylo"))
    stop("`backbone` must be a phylo object.", call. = FALSE)
  if (!is.list(npm) || !("presence" %in% names(npm)))
    stop("`npm` must be a valid node presence matrix.", call. = FALSE)
  mode <- match.arg(mode)
  if (identical(rug_position, "center")) rug_position <- "centre"
  rug_position <- match.arg(rug_position)
  validate_thresholds(thresholds)
  pal <- rug_palette(palette)

  if (!exists("last_plot.phylo", envir = ape::.PlotPhyloEnv))
    stop("No tree has been plotted yet. Plot the backbone first, e.g. with ",
         "ape::plot.phylo() or phytools::plotTree().", call. = FALSE)
  lp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  if (lp$Ntip != ape::Ntip(backbone) || lp$Nnode != backbone$Nnode)
    stop("The plotted tree has ", lp$Ntip, " tips and ", lp$Nnode,
         " internal nodes, but `backbone` has ", ape::Ntip(backbone),
         " and ", backbone$Nnode, ". Plot the same backbone tree that was ",
         "used in node_presence_matrix().", call. = FALSE)

  presence     <- npm$presence
  support      <- NULL
  support_type <- attr(npm, "support_type")
  if (mode == "support") {
    key <- paste0("support_", support_idx)
    if (!(key %in% names(npm)))
      stop("Support matrix `", key, "` not found in `npm`.", call. = FALSE)
    support <- npm[[key]]
  }

  # --- 2. Cell size from the plotted tree ------------------------------------
  ntip   <- lp$Ntip
  pin    <- graphics::par("pin")
  usr    <- graphics::par("usr")
  # Tip spacing: along y for rightward/leftward trees, along x for upward/
  # downward trees. For fan, radial and unrooted layouts there is no single
  # spacing; half the plot height per tip keeps the rug plots small.
  dy <- if (identical(lp$type, "phylogram") || identical(lp$type, "cladogram")) {
    if (lp$direction %in% c("rightwards", "leftwards")) {
      stats::median(diff(sort(lp$yy[seq_len(ntip)])))
    } else {
      stats::median(diff(sort(lp$xx[seq_len(ntip)]))) *
        (diff(usr[3:4]) / pin[2]) / (diff(usr[1:2]) / pin[1])
    }
  } else {
    diff(usr[3:4]) / (2 * ntip)
  }
  cell_h <- dy * cell_scale
  cell_w <- cell_h * (diff(usr[1:2]) / pin[1]) / (diff(usr[3:4]) / pin[2])
  n_cols <- choose_grid(ncol(presence))$n_cols

  # --- 3. Dot or rug plot (same rules as plot_phylorug) ----------------------
  unanimous   <- apply(presence, 1, function(r) all(r == 1))
  unsupported <- apply(presence, 1, function(r) all(r == 0, na.rm = TRUE))
  if (mode == "support") {
    types <- if (is.null(support_type)) {
      rep(NA_character_, ncol(support))
    } else {
      support_type[colnames(support)]
    }
    dot_rows <- vapply(seq_len(nrow(presence)), function(i) {
      if (!unanimous[i]) return(FALSE)
      bins <- mapply(bin_support, as.numeric(support[i, ]), types,
                     MoreArgs = list(thresholds = thresholds))
      all(!is.na(bins) & bins == 3L)
    }, logical(1))
  } else {
    dot_rows <- unanimous
  }
  rug_rows <- !dot_rows & !unsupported
  node_ids <- as.integer(rownames(presence))

  # --- 4. Draw ---------------------------------------------------------------
  if (any(dot_rows)) {
    graphics::points(lp$xx[node_ids[dot_rows]], lp$yy[node_ids[dot_rows]],
                     pch = 16, cex = dot_cex, col = dot_col)
  }
  if (any(rug_rows)) {
    cell_h_in  <- cell_h * pin[2] / diff(usr[3:4])
    plot_node_rug(
      npm          = presence[rug_rows, , drop = FALSE],
      support      = if (is.null(support)) NULL else
        support[rug_rows, , drop = FALSE],
      support_type = support_type,
      thresholds   = thresholds,
      cell_h       = cell_h,
      cell_w       = cell_w,
      n_cols       = n_cols,
      rug_position = rug_position,
      border_lwd   = min(0.6, max(0.15, cell_h_in * 4)),
      palette      = pal,
      last_pp      = lp
    )
  }

  # --- 5. Legends (optional) -------------------------------------------------
  if (isTRUE(legend)) {
    row_in   <- 0.16 * legend_cex
    text_cex <- 0.55 * legend_cex
    x_left   <- usr[1] + diff(usr[1:2]) * 0.01
    y_top    <- usr[4] - diff(usr[3:4]) * 0.01
    dot_label <- if (mode == "support") {
      "Recovered with high support by all compared analyses"
    } else {
      "Recovered by all compared analyses"
    }
    draw_position_legend(colnames(presence), n_cols,
                         cell_w = graphics::xinch(row_in),
                         cell_h = graphics::yinch(row_in),
                         x0 = x_left, y0 = y_top, text_cex = text_cex,
                         mode = mode, show_dot = any(dot_rows),
                         dot_col = dot_col, support_label_col = "black",
                         dot_label = dot_label, pal = pal)
    if (mode == "support") {
      longest  <- "Clade not recovered   0.50-0.94   50-79"
      width_in <- graphics::strwidth(longest, units = "inches",
                                     cex = text_cex) + row_in + 0.2
      draw_threshold_legend(
        x0 = usr[2] - diff(usr[1:2]) * 0.01 - graphics::xinch(width_in),
        y0 = y_top, sq_h = graphics::yinch(row_in),
        sq_w = graphics::xinch(row_in), text_cex = text_cex,
        universal = is.null(support_type), support_type = support_type,
        thresholds = thresholds, pal = pal)
    }
  }
  invisible(NULL)
}
