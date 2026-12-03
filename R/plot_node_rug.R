#' Draw the rug at every internal node of a plotted tree
#'
#' @description
#' For each internal node of the backbone tree, paints a small grid of
#' rectangles, one per comparison tree, showing whether that tree recovered the
#' node's clade and, in support mode, how strongly. Together these grids are the
#' rug.
#'
#' The appearance is set by a tier, resolved from which arguments are supplied
#' rather than named directly. ([plot_phylorug()] selects the tier for the user
#' through its `mode` argument.)
#' \itemize{
#'   \item Tier 1, presence: `support` is `NULL`. Cells are black for present
#'     and white for absent. Grey cells appear only when `pool_threshold = 0`
#'     was used in [node_presence_matrix()], indicating partial recovery
#'     across a pool of equally optimal trees.
#'   \item Tier 2, support: `support` is non-NULL. Recovered cells are
#'     coloured by support in three tiers (High, Moderate, Low), using the
#'     chosen `palette`. A cell is white when the tree does not recover the
#'     clade at all, and gets the not-computed colour (red in the default
#'     palette) when the tree recovers the clade but carries no support
#'     value for it.
#' }
#'
#' Users do not call this directly; [plot_phylorug()] calls it after drawing the
#' tree and working out the cell geometry.
#'
#' @param npm The presence matrix from [node_presence_matrix()]. One row per
#'   internal backbone node (node numbers as rownames), one column per
#'   comparison tree. Cells are `1` (recovered), `0` (not recovered), or
#'   a proportion between 0 and 1 when `pool_threshold = 0` was used.
#'
#' @param support Support matrix of the same shape as `npm`, or `NULL`. When
#'   `NULL`, the rug is drawn in presence mode.
#'
#' @param support_type Named character vector mapping each comparison tree to
#'   its support measure (e.g. `"ufboot"`, `"sh_alrt"`, `"lpp"`,
#'   `"jackknife"`, `"bremer_ratio"`), or `NULL`. When `NULL`, values >1
#'   are auto-normalized to 0-1 and binned against universal thresholds.
#'
#' @param thresholds Optional list overriding the built-in bin thresholds, keyed
#'   by support type.`NULL` uses the literature defaults.
#'
#' @param cell_h,cell_w Numeric. Height and width of one cell, in the tree's
#'   plotting coordinates.
#'
#' @param n_cols Integer. Columns in each node's grid.
#'
#' @param x_offset,y_offset Numeric. Shift the whole grid away from the node, as
#'   a fraction of the tree's width and height.
#'
#' @param rug_position One of `"inside"` (default), `"outside"` or `"centre"`
#'   (`"center"` is also accepted). `"centre"` puts the middle of the grid on
#'   the node.
#'
#' @param palette Cell colours: a preset name or a named character vector of
#'   colours. See the `palette` argument of [plot_phylorug()].
#'
#' @param border_lwd Line width of the neutral grey border drawn around every
#'   cell. Default `0.2`. [plot_phylorug()] overrides this with a value scaled
#'   to the actual rendered size of the cell (via `par("pin")` / `par("usr")`),
#'   so the border stays visible on tiny cells and doesn't overpower big ones.
#'   The default matters only for direct calls to `plot_node_rug()`, e.g. in
#'   tests.
#'
#' @param last_pp Plot coordinates from [ape::plot.phylo()] giving the x/y
#'   position of every node and tip, used to place each rug grid at its node.
#'   [plot_phylorug()] always supplies this. If called directly with `NULL`,
#'   the coordinates are fetched from the most recently drawn tree.
#'
#' @return `invisible(NULL)`. Called internally by [plot_phylorug()] to
#'   handle cell-level drawing and geometry at each node.
#'
#' @keywords internal
plot_node_rug <- function(npm,
                          support      = NULL,
                          support_type = NULL,
                          thresholds   = NULL,
                          cell_h,
                          cell_w,
                          n_cols,
                          x_offset     = 0,
                          y_offset     = 0,
                          rug_position = c("inside", "outside", "centre"),
                          border_lwd   = 0.2,
                          palette      = "grey",
                          last_pp      = NULL) {

  if (!is.matrix(npm)) {
    stop("`npm` must be a matrix.", call. = FALSE)
  }
  if (!is.null(support) && !identical(dim(support), dim(npm))) {
    stop("`support` must have the same dimensions as `npm`.", call. = FALSE)
  }
  if (identical(rug_position, "center")) rug_position <- "centre"
  rug_position <- match.arg(rug_position)
  pal <- rug_palette(palette)

  if (is.null(last_pp)) {
    last_pp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  }

  # Tier is resolved from what was supplied.
  tier <- resolve_tier(support, support_type)

  # Node ids come from the rownames now, not a first column.
  node_ids <- as.integer(rownames(npm))

  dx_offset <- max(last_pp$xx) * x_offset
  dy_offset <- max(last_pp$yy) * y_offset

  n_nodes <- nrow(npm)
  n_tree  <- ncol(npm)
  n_rows  <- ceiling(n_tree / n_cols)
  total_w <- n_cols * cell_w
  total_h <- n_rows * cell_h

  tree_names <- colnames(npm)

  for (i in seq_len(n_nodes)) {
    node_id <- node_ids[i]
    p_vals  <- as.numeric(npm[i, ])
    s_vals  <- if (is.null(support)) {
      rep(NA_real_, n_tree)
    } else {
      as.numeric(support[i, ])
    }

    x_center <- last_pp$xx[node_id] + dx_offset
    y_center <- last_pp$yy[node_id] + dy_offset

    # outside: centred on the node.
    # inside: tucked into the crook, left of the branch and lifted up.
    if (rug_position == "inside") {
      gap_x <- cell_w * 0.25
      gap_y <- cell_h * 0.23
      x0    <- x_center - total_w - gap_x
      y0    <- y_center + total_h + gap_y
    } else if (rug_position == "centre") {
      x0 <- x_center - total_w / 2
      y0 <- y_center + total_h / 2
    } else {
      x0 <- x_center + cell_w * 0.25
      y0 <- y_center + total_h / 2
    }

    for (k in seq_len(n_tree)) {
      row_idx <- ceiling(k / n_cols)
      col_idx <- ((k - 1) %% n_cols) + 1

      xleft   <- x0 + (col_idx - 1) * cell_w
      xright  <- xleft + cell_w
      ytop    <- y0 - (row_idx - 1) * cell_h
      ybottom <- ytop - cell_h

      st <- if (is.null(support_type)) {
        NA_character_
      } else {
        support_type[[tree_names[k]]]
      }

      cell <- resolve_cell(
        p            = p_vals[k],
        s            = s_vals[k],
        support_type = st,
        thresholds   = thresholds,
        tier         = tier,
        pal          = pal
      )

      draw_cell(xleft, ybottom, xright, ytop, cell, lwd = border_lwd)
    }
  }

  invisible(NULL)
}


#' Resolve which tier to draw from the supplied arguments
#'
#' @noRd
resolve_tier <- function(support, support_type) {
  if (is.null(support)) {
    return(1L)   # presence
  }
  2L             # support, fully specified (support_type guaranteed by caller)
}


#' Decide one cell's fill and pattern
#'
#' Internal. Returns a list describing how to draw one cell: `fill` colour,
#' `pattern`, and `border`. This is the single place where the cell colour
#' grammar lives; both tiers route through it.
#'
#' State priority is the same across tiers:
#'  not computed (presence NA)  ->  not recovered (presence 0)  ->  present.
#'
#' @noRd
resolve_cell <- function(p, s, support_type, thresholds, tier,
                         pal = rug_palette("grey")) {
  # Not computed.
  if (is.na(p)) {
    return(list(fill = pal[["not_computed"]], pattern = "none",
                border = "grey40"))
  }
  # Not recovered.
  if (p == 0) {
    return(list(fill = pal[["absent"]], pattern = "none", border = "grey40"))
  }
  # Tier 1 (presence): greyscale by recovery proportion.
  if (tier == 1L) {
    grey <- 1 - p
    return(list(fill = grDevices::rgb(grey, grey, grey),
                pattern = "none", border = "grey40"))
  }
  # Tier 2 (support): recovered but no support value -> treat as not-computed.
  if (is.na(s)) {
    return(list(fill = pal[["not_computed"]], pattern = "none",
                border = "grey40"))
  }
  # Tier 2 (support): bin the value.
  bin  <- bin_support(s, support_type, thresholds)
  spec <- bin_fill(bin, pal)
  list(fill = spec$fill, pattern = spec$pattern, border = "grey40")
}

#' Draw one resolved cell
#'
#' @param lwd Border line width. Defaults to 0.2 for safety on direct calls;
#'   [plot_phylorug()] computes a value scaled to the actual rendered size of
#'   the cell (so the border stays visible on tiny cells and doesn't overpower
#'   big ones) and passes it through [plot_node_rug()].
#'
#' @noRd
draw_cell <- function(xleft, ybottom, xright, ytop, cell, lwd = 0.2) {
  graphics::rect(
    xleft, ybottom, xright, ytop,
    col    = cell$fill,
    border = cell$border,
    lwd    = lwd
  )
  invisible(NULL)
}

#' Map a support value to an integer bin
#'
#' Internal. Returns an integer tier: 3 = high, 2 = moderate, 1 = low.
#' NA passes through. When `support_type` is a recognized string,
#' metric-specific thresholds are applied. When `support_type` is NULL,
#' values >1 are divided by 100 and binned against universal 0-1 thresholds.
#' Custom thresholds override both, keyed by metric name or `"universal"`.
#'
#' @noRd
bin_support <- function(value, support_type = NULL, thresholds = NULL) {
  if (is.na(value)) {
    return(NA_integer_)
  }

  th <- if (!is.null(thresholds) && !is.null(support_type) &&
            !is.null(thresholds[[support_type]])) {
    # User custom thresholds for a named metric
    thresholds[[support_type]]
  } else if (!is.null(thresholds) &&
             (is.null(support_type) || is.na(support_type)) &&
             !is.null(thresholds[["universal"]])) {
    # User custom universal thresholds
    thresholds[["universal"]]
  } else {
    # Named metric defaults or universal defaults
    default_thresholds(support_type)
  }

  # Auto-normalize when thresholds are on 0-1 scale but value is > 1
  if (value > 1 && all(th <= 1)) {
    value <- value / 100
  }

  if (value >= th[["high"]])     return(3L)
  if (value >= th[["moderate"]]) return(2L)
  1L
}
#' Built-in bin thresholds per support measure
#'
#' Internal. Lower bound of the High and Moderate tiers (Low is
#' everything below `moderate`). When `support_type` is NULL,
#' returns universal 0-1 thresholds for use with auto-normalized values.
#' When a recognized string is passed, returns metric-specific thresholds
#' on each metric's native scale. Unrecognized strings fall through to
#' universal 0-1 thresholds.
#'
#' @noRd
default_thresholds <- function(support_type) {
  if (is.null(support_type) || is.na(support_type)) {
    return(c(high = 0.95, moderate = 0.50))
  }
  switch(
    support_type,
    ufboot         = c(high = 95,   moderate = 50),
    sh_alrt        = c(high = 80,   moderate = 50),
    lpp            = c(high = 0.95, moderate = 0.50),
    posterior      = c(high = 0.99, moderate = 0.50),
    jackknife      = c(high = 95,   moderate = 50),
    bootstrap      = c(high = 95,   moderate = 50),
    bremer_ratio   = c(high = 0.95, moderate = 0.50),
    transfer_boot  = c(high = 95,   moderate = 50),
    # Unrecognized string: universal 0-1 thresholds
    c(high = 0.95, moderate = 0.50)
  )
}

#' Check that every custom threshold set names both required cutoffs
#'
#' Internal. `bin_support()`, `draw_threshold_legend()`'s `fmt_col()`, and the
#' support-mode dot rule in `plot_phylorug()` all look up `th[["high"]]`
#' directly. A threshold vector missing that name returns `NULL` from `[[`,
#' which then fails deep inside whichever of those three runs first with an
#' unhelpful "argument is of length zero". This runs once, early, so a bad
#' custom threshold produces one clear message instead of three possible
#' cryptic ones.
#'
#' @param thresholds The user's `thresholds` argument, or `NULL`.
#'
#' @noRd
validate_thresholds <- function(thresholds) {
  if (is.null(thresholds)) return(invisible(NULL))
  required <- c("high", "moderate")
  keys <- names(thresholds)
  for (i in seq_along(thresholds)) {
    key     <- if (!is.null(keys) && nzchar(keys[i])) keys[i] else paste0("[[", i, "]]")# nolint: line_length_linter.
    given   <- names(thresholds[[i]])
    if ("very_high" %in% given) {
      stop(
        "`thresholds$", key, "` uses `very_high`, which was removed in ",
        "phylorug 0.2.0. Support now has three tiers and two cutoffs: ",
        "c(high = ..., moderate = ...). Use your old `very_high` value as ",
        "`high`, e.g. c(high = 95, moderate = 50).",
        call. = FALSE
      )
    }
    missing <- setdiff(required, given)
    if (length(missing) > 0L) {
      stop(
        "`thresholds$", key, "` is missing ",
        if (length(missing) == 1L) "a required cutoff: " else "required cutoffs: ",
        paste(missing, collapse = ", "),
        ". Custom thresholds must name both cutoffs -- high and moderate -- ",
        "e.g. c(high = 95, moderate = 50). Got: ",
        if (length(given) == 0L) "(no names)" else paste(given, collapse = ", "),# nolint: line_length_linter.
        ".",
        call. = FALSE
      )
    }
    th <- thresholds[[i]]
    if (!(th[["high"]] > th[["moderate"]])) {
      stop("`thresholds$", key, "`: `high` must be larger than `moderate`.",
           call. = FALSE)
    }
  }
  invisible(NULL)
}

#' Fill and pattern for an integer support bin
#'
#' Internal. Looks up the palette colour for a support tier
#' (3 = high, 2 = moderate, 1 = low). The not-recovered (white) and
#' not-computed states are handled in `resolve_cell()`, not here.
#'
#' @noRd
bin_fill <- function(bin, pal = rug_palette("grey")) {
  if (is.na(bin)) {
    return(list(fill = pal[["high"]], pattern = "none"))
  }
  switch(
    as.character(bin),
    "3" = list(fill = pal[["high"]],     pattern = "none"),
    "2" = list(fill = pal[["moderate"]], pattern = "none"),
    "1" = list(fill = pal[["low"]],      pattern = "none"),
    list(fill = pal[["high"]], pattern = "none")
  )
}

#' Colour palettes for rug cells
#'
#' Returns the named colours used for rug cells and legends: one colour per
#' support tier (High, Moderate, Low), plus not recovered and not computed.
#'
#' @param palette A preset name (see the `palette` argument of
#'   [plot_phylorug()]) or a named character vector with all of `high`,
#'   `moderate`, `low`, `absent` and `not_computed`.
#'
#' @return A named character vector of colours.
#' @noRd
rug_palette <- function(palette = "grey") {
  mk3 <- function(high, moderate, low, not_computed) {
    c(high = high, moderate = moderate, low = low,
      absent = "white", not_computed = not_computed)
  }
  presets <- list(
    #                    High       Moderate   Low        Not computed
    grey          = mk3("#000000", "#8C8A82", "#D6D4C9", "#D64545"),
    classic       = mk3("#1B9E77", "#3B7DC9", "#D3D3D3", "#D9A93A"),
    # RColorBrewer::brewer.pal(): Set1, Paired, Dark2
    brewer_set1   = mk3("#377EB8", "#4DAF4A", "#D3D3D3", "#FF7F00"),
    brewer_paired = mk3("#1F78B4", "#A6CEE3", "#D3D3D3", "#FF7F00"),
    brewer_dark2  = mk3("#1B9E77", "#7570B3", "#D3D3D3", "#E6AB02"),
    # grDevices::palette.colors(palette = "Okabe-Ito"), colour-blind safe
    okabe_ito     = mk3("#0072B2", "#56B4E9", "#D3D3D3", "#E69F00"),
    # ggsci::pal_npg(), pal_lancet(), pal_nejm()
    npg           = mk3("#3C5488", "#4DBBD5", "#D3D3D3", "#E64B35"),
    lancet        = mk3("#00468B", "#0099B4", "#D3D3D3", "#ED0000"),
    nejm          = mk3("#20854E", "#0072B5", "#D3D3D3", "#E18727"),
    # scales::hue_pal()(4), the ggplot2 default colours
    ggplot2_hue   = mk3("#00BFC4", "#C77CFF", "#D3D3D3", "#F8766D")
  )
  required <- names(presets$grey)

  if (is.character(palette) && length(palette) == 1L &&
      is.null(names(palette))) {
    if (!palette %in% names(presets)) {
      stop("`palette` must be one of ",
           paste0("\"", names(presets), "\"", collapse = ", "),
           ", or a named character vector of colours.", call. = FALSE)
    }
    return(presets[[palette]])
  }

  if ("very_high" %in% names(palette)) {
    stop("A custom `palette` uses `very_high`, which was removed in ",
         "phylorug 0.1.1. Name the colours ",
         paste(required, collapse = ", "),
         " (your old `very_high` colour is now `high`).", call. = FALSE)
  }
  missing <- setdiff(required, names(palette))
  if (!is.character(palette) || length(missing) > 0L) {
    stop("A custom `palette` must be a named character vector with all of: ",
         paste(required, collapse = ", "), ". Missing: ",
         paste(missing, collapse = ", "), ".", call. = FALSE)
  }
  palette[required]
}

#' Infix operator: return `x` if non-NULL, otherwise `y`
#'
#' @noRd
`%||%` <- function(x, y) if (is.null(x)) y else x
