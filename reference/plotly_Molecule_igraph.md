# Plot a Molecule_igraph with Plotly

Twin of `ggplot_Molecule_igraph`. Uses the same RDKit 2D coordinates,
bond segments, wedges, and atom labels. Not exported.

## Usage

``` r
plotly_Molecule_igraph(mol.ig, show_id = TRUE)
```

## Arguments

- mol.ig:

  A `Molecule_igraph`.

- show_id:

  If `TRUE`, label every atom with its vertex id. If `FALSE`, label
  heteroatoms with the element symbol.

## Value

A plotly object.
