# SMILES with atom-map numbers in InChI heavy-atom order.

Map number `k` is the 1-based position of that heavy atom in the InChI
atom order. HumanCyc `ATOM-CHARGES` uses these positions. The 0-based
index used by `ATOM-MAPPINGS` is `k - 1`.

## Usage

``` r
rdkit_inchi_map(smiles)

rdkit_inchi_mapped_smiles(smiles)
```

## Arguments

- smiles:

  One SMILES string.

## Value

The mapped SMILES.
