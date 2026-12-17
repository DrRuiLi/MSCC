# Map many reaction SMILES in one RXNMapper process.

Map many reaction SMILES in one RXNMapper process.

## Usage

``` r
rxnmapper_map_batch(reactions)
```

## Arguments

- reactions:

  A named character vector of reaction SMILES.

## Value

A named list of results. Each result has `mapped_rxn`, `confidence`, and
`error`.
