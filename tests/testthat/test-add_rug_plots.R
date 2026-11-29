# Tests for add_rug_plots(): rugs on a tree plotted by another function

ar_data <- function() {
  backbone <- sample_trees[["70p_uce"]]
  others   <- sample_trees[names(sample_trees) != "70p_uce"]
  npm <- node_presence_matrix(backbone, others, support_type = c(
    "70p_ASTRAL_partition_entropy" = "lpp", "70p_ASTRAL_uce" = "lpp",
    "70p_ghost" = "sh_alrt", "70p_partition_entropy" = "sh_alrt"))
  list(backbone = backbone, npm = npm)
}

with_pdf <- function(code) {
  tmp <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp)
  on.exit({ grDevices::dev.off(); unlink(tmp) })
  force(code)
}

test_that("add_rug_plots() draws on an ape plot with coloured branches", {
  d <- ar_data()
  with_pdf({
    cols <- rep("black", nrow(d$backbone$edge))
    cols[ape::which.edge(d$backbone, d$backbone$tip.label[1:4])] <- "orange"
    ape::plot.phylo(d$backbone, edge.color = cols)
    expect_error(add_rug_plots(d$npm, d$backbone, palette = "classic",
                          legend = TRUE), NA)
  })
})

test_that("add_rug_plots() works in presence mode and every position", {
  d <- ar_data()
  with_pdf({
    for (pos in c("centre", "center", "inside", "outside")) {
      ape::plot.phylo(d$backbone)
      expect_error(add_rug_plots(d$npm, d$backbone, mode = "presence",
                            rug_position = pos), NA)
    }
  })
})

test_that("add_rug_plots() puts each rug plot on its node", {
  d <- ar_data()
  with_pdf({
    ape::plot.phylo(d$backbone)
    lp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
    centres <- list()
    local_mocked_bindings(plot_node_rug = function(npm, ..., last_pp) {
      ids <- as.integer(rownames(npm))
      centres[[1]] <<- cbind(last_pp$xx[ids], last_pp$yy[ids])
    })
    add_rug_plots(d$npm, d$backbone, mode = "presence")
    ids <- as.integer(rownames(d$npm$presence))
    expect_true(all(centres[[1]][, 1] %in% lp$xx[ids]))
  })
})

test_that("add_rug_plots() stops when the plotted tree is not the backbone", {
  d <- ar_data()
  with_pdf({
    ape::plot.phylo(ape::rtree(5))
    expect_error(add_rug_plots(d$npm, d$backbone), "Plot the same backbone")
  })
})

test_that("add_rug_plots() checks its inputs", {
  d <- ar_data()
  with_pdf({
    ape::plot.phylo(d$backbone)
    expect_error(add_rug_plots(d$npm, "not a tree"), "phylo")
    expect_error(add_rug_plots(list(a = 1), d$backbone), "node presence matrix")
    expect_error(add_rug_plots(d$npm, d$backbone, support_idx = 3), "support_3")
    expect_error(add_rug_plots(d$npm, d$backbone, palette = "rainbow"),
                 "must be one of")
  })
})

test_that("add_rug_plots() works on phytools plots", {
  skip_if_not_installed("phytools")
  d <- ar_data()
  with_pdf({
    phytools::plotTree(d$backbone)
    expect_error(add_rug_plots(d$npm, d$backbone, palette = "okabe_ito"), NA)

    nd <- ape::getMRCA(d$backbone, d$backbone$tip.label[1:4])
    painted <- phytools::paintSubTree(d$backbone, node = nd, state = "B",
                                      anc.state = "A")
    phytools::plotSimmap(painted,
                         colors = c(A = "grey40", B = "darkorange"))
    expect_error(add_rug_plots(d$npm, d$backbone, palette = "classic",
                          legend = TRUE), NA)
  })
})
