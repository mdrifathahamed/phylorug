# Draw the rug at every internal node of a plotted tree

For each internal node of the backbone tree, paints a small grid of
rectangles, one per comparison tree, showing whether that tree recovered
the node's clade and, in support mode, how strongly. Together these
grids are the rug.

The appearance is set by a tier, resolved from which arguments are
supplied rather than named directly.
([`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
selects the tier for the user through its `mode` argument.)

- Tier 1, presence: `support` is `NULL`. Cells are black for present and
  white for absent. Grey cells appear only when `pool_threshold = 0` was
  used in
  [`node_presence_matrix()`](https://mdrifathahamed.github.io/phylorug/reference/node_presence_matrix.md),
  indicating partial recovery across a pool of equally optimal trees.

- Tier 2, support: `support` is non-NULL. Recovered cells are coloured
  by support in three tiers (High, Moderate, Low), using the chosen
  `palette`. A cell is white when the tree does not recover the clade at
  all, and gets the not-computed colour (red in the default palette)
  when the tree recovers the clade but carries no support value for it.

Users do not call this directly;
[`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
calls it after drawing the tree and working out the cell geometry.

## Usage

``` r
plot_node_rug(
  npm,
  support = NULL,
  support_type = NULL,
  thresholds = NULL,
  cell_h,
  cell_w,
  n_cols,
  x_offset = 0,
  y_offset = 0,
  rug_position = c("inside", "outside", "centre"),
  border_lwd = 0.2,
  palette = "grey",
  last_pp = NULL
)
```

## Arguments

- npm:

  The presence matrix from
  [`node_presence_matrix()`](https://mdrifathahamed.github.io/phylorug/reference/node_presence_matrix.md).
  One row per internal backbone node (node numbers as rownames), one
  column per comparison tree. Cells are `1` (recovered), `0` (not
  recovered), or a proportion between 0 and 1 when `pool_threshold = 0`
  was used.

- support:

  Support matrix of the same shape as `npm`, or `NULL`. When `NULL`, the
  rug is drawn in presence mode.

- support_type:

  Named character vector mapping each comparison tree to its support
  measure (e.g. `"ufboot"`, `"sh_alrt"`, `"lpp"`, `"jackknife"`,
  `"bremer_ratio"`), or `NULL`. When `NULL`, values \>1 are
  auto-normalized to 0-1 and binned against universal thresholds.

- thresholds:

  Optional list overriding the built-in bin thresholds, keyed by support
  type.`NULL` uses the literature defaults.

- cell_h, cell_w:

  Numeric. Height and width of one cell, in the tree's plotting
  coordinates.

- n_cols:

  Integer. Columns in each node's grid.

- x_offset, y_offset:

  Numeric. Shift the whole grid away from the node, as a fraction of the
  tree's width and height.

- rug_position:

  One of `"inside"` (default), `"outside"` or `"centre"` (`"center"` is
  also accepted). `"centre"` puts the middle of the grid on the node.

- border_lwd:

  Line width of the neutral grey border drawn around every cell. Default
  `0.2`.
  [`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
  overrides this with a value scaled to the actual rendered size of the
  cell (via `par("pin")` / `par("usr")`), so the border stays visible on
  tiny cells and doesn't overpower big ones. The default matters only
  for direct calls to `plot_node_rug()`, e.g. in tests.

- palette:

  Cell colours: a preset name or a named character vector of colours.
  See the `palette` argument of
  [`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md).

- last_pp:

  Plot coordinates from
  [`ape::plot.phylo()`](https://rdrr.io/pkg/ape/man/plot.phylo.html)
  giving the x/y position of every node and tip, used to place each rug
  grid at its node.
  [`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
  always supplies this. If called directly with `NULL`, the coordinates
  are fetched from the most recently drawn tree.

## Value

`invisible(NULL)`. Called internally by
[`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
to handle cell-level drawing and geometry at each node.
