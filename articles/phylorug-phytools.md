# phylorug with ape and phytools

[`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
draws the tree, the rug plots and the legends in one call. Many users
already draw their trees with other tools, for example to colour
branches, to show regimes painted on the tree or to map a continuous
trait. This tutorial shows two ways to combine those plots with phylorug
rug plots:

1.  pass branch colours (and other
    [`ape::plot.phylo()`](https://rdrr.io/pkg/ape/man/plot.phylo.html)
    options) straight to
    [`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md);
2.  draw the tree with ape or phytools, then add the rug plots with
    [`add_rug_plots()`](https://mdrifathahamed.github.io/phylorug/reference/add_rug_plots.md).

## The data

We use the dung beetle trees that come with phylorug: one IQ-TREE
backbone and four comparison analyses (two IQ-TREE, two ASTRAL).

``` r

library(phylorug)
library(ape)

trees <- read_trees(system.file("extdata", "beetles_70p", package = "phylorug"))
#> Read 5 analyses (5 trees) from: /home/runner/work/_temp/Library/phylorug/extdata/beetles_70p

outgroup <- c("NicorbUCE", "NicvesUCE")
trees <- lapply(trees, function(tr) {
  tr <- root(tr, outgroup = outgroup, resolve.root = TRUE)
  drop.tip(tr, outgroup)
})

backbone <- trees[["70p_uce"]]
others   <- trees[names(trees) != "70p_uce"]

npm <- node_presence_matrix(backbone, others,
  support_col  = 1,
  support_type = c("70p_ASTRAL_partition_entropy" = "lpp",
                   "70p_ASTRAL_uce"               = "lpp",
                   "70p_ghost"                    = "sh_alrt",
                   "70p_partition_entropy"        = "sh_alrt"))
```

The IQ-TREE node labels hold two values, “SH-aLRT/UFBoot2”. With
`support_col = 1` the first value, SH-aLRT, is read, so the IQ-TREE
analyses are declared as `"sh_alrt"`.

## 1. Branch colours inside plot_phylorug()

Every argument that
[`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
does not know is passed on to
[`ape::plot.phylo()`](https://rdrr.io/pkg/ape/man/plot.phylo.html).
`edge.color` takes one colour per branch, so a clade can be highlighted.
[`ape::which.edge()`](https://rdrr.io/pkg/ape/man/which.edge.html) finds
the branches of a clade from its tips.

``` r

clade <- extract.clade(backbone,
                       getMRCA(backbone, c("STL10302Laevis", "STL10298Muell")))
cols  <- rep("black", nrow(backbone$edge))
cols[which.edge(backbone, clade$tip.label)] <- "darkorange"

plot_phylorug(backbone, npm,
              mode         = "support",
              palette      = "classic",
              rug_position = "centre",
              edge.color   = cols,
              edge.width   = 2)
```

![](phylorug-phytools_files/figure-html/colour-clade-1.png)

The same way works for `edge.width`, `edge.lty` and `tip.color`.

## 2. Draw with another tool, then add_rug_plots()

[`add_rug_plots()`](https://mdrifathahamed.github.io/phylorug/reference/add_rug_plots.md)
draws the rug plots on the tree that is already plotted. It reads the
node positions that ape and phytools store after every plot, so the
plotted tree must be the backbone used in
[`node_presence_matrix()`](https://mdrifathahamed.github.io/phylorug/reference/node_presence_matrix.md).
It stops with a clear message if it is not.

### ape

``` r

plot.phylo(backbone, edge.color = cols, edge.width = 2, cex = 0.6,
           y.lim = c(0, Ntip(backbone) + 8))      # room for the legends
add_rug_plots(npm, backbone, palette = "classic", cell_scale = 0.6,
         legend = TRUE)
```

![](phylorug-phytools_files/figure-html/ape-layer-1.png)

### phytools: plotTree()

``` r

library(phytools)
#> Loading required package: maps

plotTree(backbone, fsize = 0.6, ftype = "i", lwd = 2,
         ylim = c(-1, Ntip(backbone) + 8))
add_rug_plots(npm, backbone, palette = "okabe_ito", cell_scale = 0.6,
         legend = TRUE)
```

![](phylorug-phytools_files/figure-html/plottree-1.png)

### phytools: a painted clade with plotSimmap()

[`paintSubTree()`](https://rdrr.io/pkg/phytools/man/paintSubTree.html)
paints a regime on part of the tree. The painted tree keeps the
backbone’s node numbers, so the rug plots land on the right nodes.

``` r

node    <- getMRCA(backbone, c("STL10302Laevis", "STL10298Muell"))
painted <- paintSubTree(backbone, node = node, state = "B", anc.state = "A")

plotSimmap(painted, colors = c(A = "grey30", B = "darkorange"),
           fsize = 0.6, ftype = "i", lwd = 3,
           ylim = c(-1, Ntip(backbone) + 8))
add_rug_plots(npm, backbone, palette = "classic", cell_scale = 0.6,
         legend = TRUE)
```

![](phylorug-phytools_files/figure-html/simmap-1.png)

### phytools: a continuous trait with contMap()

Here the trait values are simulated only to show the plot.

``` r

set.seed(1)
trait <- fastBM(backbone)
cmap  <- contMap(backbone, trait, plot = FALSE)

plot(cmap, fsize = c(0.6, 0.8), ftype = "i", lwd = 4, legend = 0.02)
add_rug_plots(npm, backbone, palette = "grey", cell_scale = 0.6)
```

![](phylorug-phytools_files/figure-html/contmap-1.png)

## Which to use

| You want | Use |
|----|----|
| The standard phylorug figure, with legends placed for you | [`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md) |
| Branch colours, widths or line types | `plot_phylorug(..., edge.color = )` |
| Painted regimes, mapped traits or any phytools plot | the phytools function, then [`add_rug_plots()`](https://mdrifathahamed.github.io/phylorug/reference/add_rug_plots.md) |

[`add_rug_plots()`](https://mdrifathahamed.github.io/phylorug/reference/add_rug_plots.md)
uses the same colours, tiers and dot rules as
[`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md).
Its legends are optional (`legend = TRUE`); leave room for them at the
top of the plot, for example with `ylim`.
