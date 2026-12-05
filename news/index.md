# Changelog

## phylorug 0.2.0

CRAN release: 2026-12-04

### Breaking changes

- `dot_on_very_high` is renamed to `dot_on_high`, because support now
  has three tiers. Using the old name stops with an error that gives the
  new one.
- Figures fill the page they are drawn on (see “Figure layout”). The
  same `width` and `height` as in 0.1.0 therefore give a fuller figure,
  with larger-looking text, rug cells and lines. Pick a smaller page to
  get the old proportions.

### Bug fixes

- [`node_presence_matrix()`](https://mdrifathahamed.github.io/phylorug/reference/node_presence_matrix.md)
  now prunes comparison-tree taxa that are not in the backbone before
  comparing clades. Previously, an extra taxon inside a clade caused
  that clade, and every clade above it, to be scored as absent.
- [`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
  now applies `mar`.
  [`ape::plot.phylo()`](https://rdrr.io/pkg/ape/man/plot.phylo.html)
  ignores `mar` passed in `...`, so it used to have no effect.

### New features

- [`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
  gains a `palette` argument with ten presets: `"grey"` (default),
  `"classic"`, `"brewer_set1"`, `"brewer_paired"`, `"brewer_dark2"`,
  `"okabe_ito"`, `"npg"`, `"lancet"`, `"nejm"` and `"ggplot2_hue"`, or a
  named vector of custom colours.
- `rug_position = "centre"` (or `"center"`) centres the rug plot on the
  node.
- New `support_label_pos` sets where backbone support labels go:
  - `"auto"` (default): each label takes the closest free spot around
    its node. A spot is free when it keeps clear of branches, rug plots,
    dots, tip labels and other labels. It must also be closer to its own
    node’s rug plot, dot or node than to any other, so it is clear whose
    support it is. Labels prefer the spot under the branch, left of the
    node. Where there is no free spot (very crowded parts of large
    trees), a label goes to that spot anyway.
  - `"under"`: every label under its branch, left of the node, with no
    collision check (the placement in 0.1.0).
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
- `scale_bar` draws a branch-length scale bar in tree units, e.g.
  `scale_bar = 0.02`. It is drawn with the branch line width, and its
  label is sized to the tip labels. It is left out when the tree is
  drawn as a cladogram (`use.edge.length = FALSE`).
- `legend_cex` scales both legends.

### Figure layout

- The figure is fitted to the page instead of leaving empty margins:
  - Tip labels end at the right edge. The space they need is computed
    from their measured width, replacing ape’s estimate, which reserved
    too much.
  - The outer margin is 2.5 % of the page’s longer side, between 0.15
    and 0.5 in (set `mar` to change it), with no extra axis padding.
  - The legend band and the scale-bar band are measured, so they take
    only the space they need.
- Large trees with very short internal branches can be drawn as a
  cladogram with evenly spaced nodes
  (`use.edge.length = FALSE, node.depth = 2`). The layout fits both
  kinds of cladogram correctly.

### Legends

- Both legends use the same row height and text size, so they line up
  row by row. Row height is 0.8 % of the page width (at least 0.14 in),
  times `legend_cex`.
- The support-threshold legend starts where the tip labels start. It is
  right-aligned instead if it would not fit.
- The legend grid keeps the same cell size for any number of analyses.
  In support mode its colours follow the same chessboard as in presence
  mode.

### Changes in display

- Support is now shown in three tiers: High (SH-aLRT \>= 80, UFBoot2 \>=
  95, LPP \>= 0.95), Moderate (e.g. SH-aLRT 50-79) and Low (\< 50). The
  four internal bins and the `thresholds` argument are unchanged: the
  high and moderate bins share one colour, and the legend shows three
  rows. This changes the shading of existing greyscale plots.
- Backbone support labels are formatted one by one (“100”, not “100.0”
  next to “93.5”).

## phylorug 0.1.0

CRAN release: 2026-11-06

- Initial CRAN release.
