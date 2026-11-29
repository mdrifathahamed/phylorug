# phylorug 0.1.1

## Bug fixes

* `node_presence_matrix()` now prunes comparison-tree taxa that are not in
  the backbone before comparing clades. Previously, an extra taxon inside a
  clade caused that clade, and every clade above it, to be scored as absent.
