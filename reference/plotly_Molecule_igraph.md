# Plot a Molecule_igraph with Plotly

Twin of `ggplot_Molecule_igraph`. Uses the same RDKit 2D coordinates,
bond segments, wedges, and atom labels. Not exported.

## Usage

``` r
plotly_Molecule_igraph(mol.ig, show_id = TRUE, label = c("id", "name"))
```

## Arguments

- mol.ig:

  A `Molecule_igraph`.

- show_id:

  If `TRUE`, label every atom. If `FALSE`, label heteroatoms with the
  element symbol.

- label:

  With `show_id = TRUE`, `"id"` draws `C_1` and `"name"` draws the
  consecutive label `C1`.

## Value

A plotly object.
