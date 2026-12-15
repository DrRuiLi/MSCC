# Plotly sunburst of one sample's isotopomer composition

Twin of `plot_Molecular_igraph_isotopomer_circle`. The polar ggplot
becomes a sunburst: isotopologue is the parent, isotopomer is the child,
and FSIS is on the hover text. Not exported.

## Usage

``` r
plotly_Molecular_igraph_isotopomer_circle(mol.ig)
```

## Arguments

- mol.ig:

  A `Molecule_igraph`.

## Value

A plotly object, or `NULL` when there is no abundance.
