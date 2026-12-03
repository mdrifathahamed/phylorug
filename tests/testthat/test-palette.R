# Tests for rug_palette() and the palette argument (three-tier presets)

pal_backbone <- function() ape::read.tree(text = "(((A,B),C),(D,E));")

pal_npm <- function() {
  nodes <- as.character(6:9)
  cols  <- c("iqtree", "astral")
  presence  <- matrix(c(1, 0, 1, 1,  1, 1, 0, 1), nrow = 4,
                      dimnames = list(nodes, cols))
  support_1 <- matrix(c(99, NA, 85, 70,  0.99, 0.60, NA, 0.97), nrow = 4,
                      dimnames = list(nodes, cols))
  out <- list(presence = presence, support_1 = support_1)
  attr(out, "node_id")      <- 6:9
  attr(out, "pool_sizes")   <- c(iqtree = 1L, astral = 1L)
  attr(out, "support_type") <- c(iqtree = "sh_alrt", astral = "lpp")
  out
}

presets <- c("grey", "classic", "brewer_set1", "brewer_paired",
             "brewer_dark2", "okabe_ito", "npg", "lancet", "nejm",
             "ggplot2_hue")

test_that("grey is the default preset", {
  expect_identical(rug_palette(), rug_palette("grey"))
  expect_identical(rug_palette()[["high"]], "#000000")
})
test_that("legend_cex and scale_bar are validated", {
  tmp <- tempfile(fileext = ".pdf")
  expect_error(plot_phylorug(pal_backbone(), pal_npm(), legend_cex = 0,
                             file = tmp), "legend_cex")
  expect_error(plot_phylorug(pal_backbone(), pal_npm(), scale_bar = "a",
                             file = tmp), "scale_bar")
  unlink(tmp)
})

test_that("legend_cex and scale_bar draw without error", {
  bb <- ape::read.tree(text = "(((A:1,B:1)90:1,C:2)80:1,(D:2,E:2)70:1);")
  tmp <- tempfile(fileext = ".pdf")
  expect_error(plot_phylorug(bb, pal_npm(), mode = "support",
                             palette = "classic", legend_cex = 2,
                             scale_bar = 1,
                             dot_on_high = FALSE, file = tmp), NA)
  expect_true(file.exists(tmp))
  unlink(tmp)
})
test_that("a support label moves when its first spot covers another rug", {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp)
  on.exit({ grDevices::dev.off(); unlink(tmp) })
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 10), ylim = c(0, 10))
  # Node 1 at (5, 5) carries a rug; a second rug sits just left-below it,
  # exactly where spot 1 (left, below the branch) would put the label.
  lp      <- list(xx = c(5, 4), yy = c(5, 4.6))
  rug_box <- rbind(c(4.7, 5.3, 4.7, 5.3),    # rug of node 1
                   c(3.7, 4.4, 4.3, 4.9))    # neighbouring rug
  chosen <- place_support_labels("93.5", nodes = 1L, last_pp = lp,
                                 rug_ids = c(1L, 2L), rug_box = rug_box,
                                 cex = 1, col = "black")
  # Covers neither rug, and stays next to its node.
  ov <- function(b, r) max(0, min(b[2], r[2]) - max(b[1], r[1])) *
    max(0, min(b[4], r[4]) - max(b[3], r[3]))
  expect_equal(ov(chosen[1, ], rug_box[1, ]), 0)
  expect_equal(ov(chosen[1, ], rug_box[2, ]), 0)
  expect_lt(max(abs(range(chosen[1, 1:2]) - 5)), 1.5)
})

test_that("a support label sits right next to its centred rug", {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp)
  on.exit({ grDevices::dev.off(); unlink(tmp) })
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 10), ylim = c(0, 10))
  lp      <- list(xx = 5, yy = 5)
  rug_box <- rbind(c(4.7, 5.3, 4.7, 5.3))
  chosen <- place_support_labels("100", nodes = 1L, last_pp = lp,
                                 rug_ids = 1L, rug_box = rug_box,
                                 cex = 1, col = "black")
  b <- chosen[1, ]
  # Does not cover the rug ...
  expect_true(b[2] <= 4.7 || b[1] >= 5.3 || b[4] <= 4.7 || b[3] >= 5.3)
  # ... and its nearest edge is within half a label height of the rug.
  gap <- max(4.7 - b[2], b[1] - 5.3, 4.7 - b[4], b[3] - 5.3)
  expect_lt(gap, 0.5 * (b[4] - b[3]))
})

test_that("centred rugs with support labels draw without error", {
  bb <- ape::read.tree(text = "(((A:1,B:1)90:1,C:2)80:1,(D:2,E:2)70:1);")
  tmp <- tempfile(fileext = ".pdf")
  expect_error(plot_phylorug(bb, pal_npm(), mode = "support",
                             palette = "classic", rug_position = "centre",
                             dot_on_high = FALSE, file = tmp), NA)
  unlink(tmp)
})
test_that("every preset has the five named colours and three tiers", {
  for (p in presets) {
    pal <- rug_palette(p)
    expect_identical(names(pal), c("high", "moderate", "low",
                                   "absent", "not_computed"))
    expect_false(identical(pal[["high"]], pal[["moderate"]]))
    expect_false(identical(pal[["moderate"]], pal[["low"]]))
    expect_identical(pal[["absent"]], "white")
  }
})

test_that("classic is green / blue / light grey / yellow", {
  pal <- rug_palette("classic")
  expect_identical(unname(pal[c("high", "moderate", "low", "not_computed")]),
                   c("#1B9E77", "#3B7DC9", "#D3D3D3", "#D9A93A"))
})

test_that("unknown or incomplete palettes give clear errors", {
  expect_error(rug_palette("rainbow"), "okabe_ito")
  expect_error(rug_palette(c(high = "red")), "Missing")
  # The 0.1.0 name gives a clear message, not a silent wrong colour.
  expect_error(rug_palette(c(very_high = "black", high = "grey",
                             moderate = "grey", low = "white",
                             absent = "white", not_computed = "red")),
               "very_high")
})

test_that("cells take their colours from the palette", {
  pal <- rug_palette("classic")
  expect_identical(bin_fill(3L, pal)$fill, pal[["high"]])
  expect_identical(bin_fill(2L, pal)$fill, pal[["moderate"]])
  expect_identical(bin_fill(1L, pal)$fill, pal[["low"]])
  expect_identical(resolve_cell(NA, NA, NA, NULL, 1L, pal)$fill,
                   pal[["not_computed"]])
  expect_identical(resolve_cell(0, NA, NA, NULL, 2L, pal)$fill, "white")
})

test_that("presence mode is unchanged by the palette", {
  expect_identical(resolve_cell(0.5, NA, NA, NULL, 1L)$fill,
                   grDevices::rgb(0.5, 0.5, 0.5))
})

test_that("plot_phylorug() draws with every preset", {
  for (p in presets) {
    tmp <- tempfile(fileext = ".pdf")
    expect_error(plot_phylorug(pal_backbone(), pal_npm(), mode = "support",
                               palette = p, dot_on_high = FALSE,
                               file = tmp), NA)
    expect_true(file.exists(tmp))
    unlink(tmp)
  }
})

test_that("plot_phylorug() rejects an unknown palette", {
  tmp <- tempfile(fileext = ".pdf")
  expect_error(plot_phylorug(pal_backbone(), pal_npm(), palette = "rainbow",
                             file = tmp), "must be one of")
  unlink(tmp)
})
test_that("rug_position = 'centre' (and 'center') draws", {
  for (pos in c("centre", "center")) {
    tmp <- tempfile(fileext = ".pdf")
    expect_error(plot_phylorug(pal_backbone(), pal_npm(), mode = "support",
                               rug_position = pos, dot_on_high = FALSE,
                               file = tmp), NA)
    expect_true(file.exists(tmp))
    unlink(tmp)
  }
})

test_that("a centred rug has the node in its middle", {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp)
  on.exit({ grDevices::dev.off(); unlink(tmp) })
  tr <- ape::read.tree(text = "((A:1,B:1):1,C:2);")
  ape::plot.phylo(tr)
  lp  <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  npm <- matrix(1, nrow = 1, ncol = 4, dimnames = list("5", paste0("t", 1:4)))
  rects <- list()
  local_mocked_bindings(draw_cell = function(xleft, ybottom, xright, ytop,
                                             cell, lwd = 0.2) {
    rects[[length(rects) + 1L]] <<- c(xleft, ybottom, xright, ytop)
  })
  plot_node_rug(npm, cell_h = 0.2, cell_w = 0.1, n_cols = 2,
                rug_position = "centre", last_pp = lp)
  r <- do.call(rbind, rects)
  expect_equal(mean(range(r[, c(1, 3)])), lp$xx[5])   # x centre = node
  expect_equal(mean(range(r[, c(2, 4)])), lp$yy[5])   # y centre = node
})

test_that("a support label moves off a branch that crosses spot 1", {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp)
  on.exit({ grDevices::dev.off(); unlink(tmp) })
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 10), ylim = c(0, 10))
  # Node 2 at (5, 5); its parent (node 1) is at (4.8, 3), so the parent's
  # vertical line runs through the left-below spot.
  lp <- list(xx = c(4.8, 5, 9), yy = c(3, 5, 1), Ntip = 0L,
             edge = rbind(c(1L, 2L), c(1L, 3L)))
  chosen <- place_support_labels("100", nodes = 2L, last_pp = lp,
                                 edge_lwd = 3, cex = 1, col = "black")
  crosses <- chosen[1, 1] < 4.8 && chosen[1, 2] > 4.8 &&
    chosen[1, 3] < 5 && chosen[1, 4] > 3
  expect_false(crosses)
})

test_that("tight layout: tip labels end at the right edge of the plot", {
  bb <- ape::read.tree(text = "(((A:1,B:1)90:1,C:2)80:1,(D:2,E:2)70:1);")
  bb$tip.label <- paste0(bb$tip.label, "_a_long_tip_label")
  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp, width = 8, height = 5)
  on.exit({ grDevices::dev.off(); unlink(tmp) })
  plot_phylorug(bb, pal_npm(), legend = FALSE)
  lp  <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  outer <- min(0.5, max(0.15, 0.025 * 8))          # default outer margin
  pin <- 8 - 2 * outer
  k   <- pin / diff(lp$x.lim)                      # inches per unit
  end <- (max(lp$xx[1:5]) - lp$x.lim[1] + lp$label.offset) * k +
    max(graphics::strwidth(bb$tip.label, "inches", cex = lp$cex, font = 3))
  expect_lt(pin - end, 0.1)                        # < 0.1 in left over
  expect_gte(pin - end, 0)                         # and nothing cut off
})

test_that("support_label_pos accepts \"auto\" and \"under\" only", {
  bb <- ape::read.tree(text = "(((A:1,B:1)90:1,C:2)80:1,(D:2,E:2)70:1);")
  tmp <- tempfile(fileext = ".pdf")
  on.exit(unlink(tmp))
  expect_error(plot_phylorug(bb, pal_npm(), support_label_pos = "under",
                             file = tmp), NA)
  expect_error(plot_phylorug(bb, pal_npm(), support_label_pos = "auto",
                             file = tmp), NA)
  expect_error(plot_phylorug(bb, pal_npm(), support_label_pos = "topleft",
                             file = tmp), "should be one of")
})

test_that("tight layout also fits an evenly spaced cladogram", {
  bb <- ape::read.tree(text = "(((A:1,B:1)90:1,C:2)80:1,(D:2,E:2)70:1);")
  bb$tip.label <- paste0(bb$tip.label, "_a_long_tip_label")
  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp, width = 8, height = 5)
  on.exit({ grDevices::dev.off(); unlink(tmp) })
  plot_phylorug(bb, pal_npm(), legend = FALSE,
                use.edge.length = FALSE, node.depth = 2)
  lp    <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  outer <- min(0.5, max(0.15, 0.025 * 8))
  pin   <- 8 - 2 * outer
  k     <- pin / diff(lp$x.lim)
  end   <- (max(lp$xx[1:5]) - lp$x.lim[1] + lp$label.offset) * k +
    max(graphics::strwidth(bb$tip.label, "inches", cex = lp$cex, font = 3))
  expect_lt(pin - end, 0.1)
  expect_gte(pin - end, 0)
})

test_that("a cladogram drops the scale bar and its band", {
  bb <- ape::read.tree(text = "(((A:1,B:1)90:1,C:2)80:1,(D:2,E:2)70:1);")
  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp, width = 6, height = 5)
  on.exit({ grDevices::dev.off(); unlink(tmp) })
  expect_warning(plot_phylorug(bb, pal_npm(), legend = FALSE,
                               scale_bar = 0.5,
                               use.edge.length = FALSE, node.depth = 2),
                 NA)
  lp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  expect_equal(lp$y.lim[1], 0.5)     # no room reserved below the tips
})
