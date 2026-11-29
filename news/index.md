# Changelog

## phylorug 0.1.1

### Bug fixes

- [`node_presence_matrix()`](https://mdrifathahamed.github.io/phylorug/reference/node_presence_matrix.md)
  now prunes comparison-tree taxa that are not in the backbone before
  comparing clades. Previously, an extra taxon inside a clade caused
  that clade, and every clade above it, to be scored as absent.

### New features

- [`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
  gains a `palette` argument with ten presets: `"grey"` (default),
  `"classic"`, `"brewer_set1"`, `"brewer_paired"`, `"brewer_dark2"`,
  `"okabe_ito"`, `"npg"`, `"lancet"`, `"nejm"` and `"ggplot2_hue"`, or a
  named vector of custom colours.
- `rug_position = "centre"` (or `"center"`) centres the rug plot on the
  node. Backbone support labels are then placed beside the rug plot, at
  the first spot that covers no rug plot.
- New
  [`add_rug_plots()`](https://mdrifathahamed.github.io/phylorug/reference/add_rug_plots.md)
  draws the rug plots (and dots) on a tree that is already plotted, for
  example with
  [`ape::plot.phylo()`](https://rdrr.io/pkg/ape/man/plot.phylo.html) or
  the phytools functions
  [`plotTree()`](https://rdrr.io/pkg/phytools/man/plotTree.html),
  [`plotSimmap()`](https://rdrr.io/pkg/phytools/man/plotSimmap.html) and
  [`contMap()`](https://rdrr.io/pkg/phytools/man/contMap.html). This
  keeps branch colours, painted regimes and mapped traits from those
  functions.
- New vignette, “phylorug with ape and phytools”, shows branch colours
  in
  [`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
  and
  [`add_rug_plots()`](https://mdrifathahamed.github.io/phylorug/reference/add_rug_plots.md)
  on phytools plots.
- `legend_cex` scales both legends.
- `scale_bar` draws a branch-length scale bar in tree units, e.g.
  `scale_bar = 0.02`.

### Changes in display

- Support is now shown in three tiers: High (SH-aLRT \>= 80, UFBoot2 \>=
  95, LPP \>= 0.95), Moderate (e.g. SH-aLRT 50-79) and Low (\< 50). The
  four internal bins and the `thresholds` argument are unchanged: the
  high and moderate bins share one colour and the legend shows three
  rows. This changes the shading of existing greyscale plots.
- Backbone support labels are formatted one by one (“100”, not “100.0”
  next to “93.5”).
