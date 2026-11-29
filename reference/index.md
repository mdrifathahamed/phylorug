# Package index

## Read and prepare trees

- [`read_trees()`](https://mdrifathahamed.github.io/phylorug/reference/read_trees.md)
  : Import phylogenetic trees from a directory
- [`check_taxa()`](https://mdrifathahamed.github.io/phylorug/reference/check_taxa.md)
  : Diagnose taxon consistency between backbone and comparison trees
- [`translate_tips()`](https://mdrifathahamed.github.io/phylorug/reference/translate_tips.md)
  : Relabel tips across a list of trees using a lookup table
- [`prune_to_shared()`](https://mdrifathahamed.github.io/phylorug/reference/prune_to_shared.md)
  : Trim the backbone and its comparison trees to their shared set of
  taxa

## Compare trees

- [`node_presence_matrix()`](https://mdrifathahamed.github.io/phylorug/reference/node_presence_matrix.md)
  : Tabulate clade recovery and support across trees
- [`add_tree()`](https://mdrifathahamed.github.io/phylorug/reference/add_tree.md)
  : Add a comparison tree to an existing node presence matrix

## Plot

[`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
draws the whole figure.
[`add_rug_plots()`](https://mdrifathahamed.github.io/phylorug/reference/add_rug_plots.md)
adds rug plots to a tree you have already drawn with ape or phytools.

- [`plot_phylorug()`](https://mdrifathahamed.github.io/phylorug/reference/plot_phylorug.md)
  : Draw a phylorug: a backbone tree with rug plots on every internal
  node
- [`add_rug_plots()`](https://mdrifathahamed.github.io/phylorug/reference/add_rug_plots.md)
  : Add rug plots to a tree that is already plotted

## Example data

- [`sample_trees`](https://mdrifathahamed.github.io/phylorug/reference/sample_trees.md)
  : Sample beetle phylogenies (15-taxon subset)
