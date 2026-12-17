# Canonical atom ids for many HumanCyc compounds.

Canonical atom ids for many HumanCyc compounds.

## Usage

``` r
rdkit_inchi_records(compounds)
```

## Arguments

- compounds:

  A list of lists with `compound_id`, `smiles`, and `charges`. Each
  charge has `index` and `charge`.

## Value

A list of records with canonical `smiles`, `atoms`, and `ok`.
