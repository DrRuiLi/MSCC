# Map one reaction SMILES with RXNMapper.

Map one reaction SMILES with RXNMapper.

## Usage

``` r
rxnmapper_map(reaction_smiles)
```

## Arguments

- reaction_smiles:

  One reaction SMILES, `substrates>>products`.

## Value

A list with `mapped_rxn` and `confidence`. `confidence` is `NA` when the
model does not report one.
