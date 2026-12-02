# Data

## Input (`input/`)

| File | Content | Lines |
| --- | --- | --- |
| `chebi_labelled_compounds.tsv` | ChEBI compounds of the class prediction of the original study: ChEBI ID, SMILES, classes (separated by `;`) | 16,822 |
| `chebi_3star_compounds.tsv` | all ChEBI three-star compounds with a valid SMILES code: ChEBI ID, unique SMILES code | 52,578 |
| `biosynthetic_chains_smiles.tsv` | not included, downloaded (see below): the 486 biosynthetic reaction chains of the original study (from MetaCyc), as published; one chain per line, one SMILES per position, an empty cell is a position without structure | 486 |
| `chain_molecules.tsv` | not included, written by `analysis/python/chain_molecules.py` from the chains: the distinct molecules of the chains, in the order of first occurrence: index, SMILES | 2,752 |
| `figure_examples.smi` | the example molecules of Fig. 1 and Fig. 3a: SMILES, name, figure | 9 |

| Data | Source | Licence |
| --- | --- | --- |
| ChEBI compounds | ChEBI three-star SDF of release 241 (2 Apr 2025), now in the legacy archive: https://ftp.ebi.ac.uk/pub/databases/chebi/archive/chebi_legacy/archive/rel241/SDF/ChEBI_complete_3star.sdf.gz (SHA-256 of the compressed file 93eedc81fae8efa41090cdf3ffc4cb68b723d9253d8b1dbe82165684bb68737d) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) |
| class labels | Zenodo 14791205, version 1.0.0 (doi:10.5281/zenodo.14791205), `ChEBI_3star_classifications.tsv` | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and MIT (both listed for the record) |
| reaction chains (not included) | Zenodo 14791205, version 1.0.0, `biosynthetic_chains_smiles.tsv`; derived from MetaCyc | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) and MIT for the record; MetaCyc data must not be redistributed, see below |
| example molecules | this work | MIT, like the code |

The reaction chains come from MetaCyc, whose licence does not allow redistribution, so they are not part of this
repository. `analysis/python/download_chains.py` downloads them from the Zenodo record of the original study
(https://zenodo.org/records/14791205, MD5 5fe6d319ed122c1a408fb0272e98cc94), and `analysis/python/chain_molecules.py`
writes `chain_molecules.tsv`; `run_analyses.sh` does both. The counts of the chain molecules in `counts/` and
`reference/` contain only the molecule index of `chain_molecules.tsv`, no structures.

`chebi_labelled_compounds.tsv` is the result of the data preparation of the original study (its pipeline with RDKit,
applied to the SDF and the class annotations above): SMILES as written by RDKit, classes after its filters. It is
written by `analysis/python/prepare_chebi_labelled.py`, which repeats this preparation (RDKit 2025.03.6); the classes of
a compound are in alphabetical order.

`chebi_3star_compounds.tsv` was written from the SDF above with `CountMatrix sdf` (hydrogen atoms suppressed, unique
SMILES code in Kekulé form without stereochemistry). Of the 52,597 SDF records, 19 yield no valid SMILES code and are left out:
CHEBI:5015, CHEBI:5044, CHEBI:26401, CHEBI:33418, CHEBI:35905, CHEBI:38349, CHEBI:38350, CHEBI:48572, CHEBI:50252,
CHEBI:51730, CHEBI:51736, CHEBI:52729, CHEBI:52748, CHEBI:52749, CHEBI:60095, CHEBI:60153, CHEBI:60261, CHEBI:61290,
CHEBI:84633 (mostly metal complexes, boron clusters, and generic structures).

## Counts (`counts/`)

Biosynfoni count fingerprints written by `CountMatrix counts`, without overlap filters (as in the original study):

| File | Content |
| --- | --- |
| `<set>_original.tsv` | original fingerprint (original patterns of Biosynfoni full_1103) |
| `<set>_variants.tsv` | refined fingerprint (all 13 pattern variants) |

`<set>` is `chebi_labelled`, `chebi_3star`, or `chain_molecules`. Every file has a header and one line per compound in
the order of its input file: the identifier (ChEBI ID or molecule index) and the 39 counts in the key order of
Biosynfoni full_1103 (columns `co_coa` to `r_c10`).

## Reference counts (`reference/`)

Counts of the Python reference implementation of Biosynfoni (version full_1103, commit 0ba4620 of
https://github.com/lucinamay/biosynfoni, RDKit 2025.03.6), without overlap filters, written by
`analysis/python/reference_counts.py` in the format of `counts/` (Reproducibility section of the brief report):

| File | Content |
| --- | --- |
| `chebi_labelled_python.tsv` | the 16,822 compounds of `chebi_labelled_compounds.tsv` |
| `chain_molecules_python.tsv` | the 2,752 molecules of `chain_molecules.tsv` |

Both are byte-identical to the corresponding `counts/<set>_original.tsv`.

For the atom-order test, `analysis/python/atom_order_reference.py` wrote every labelled ChEBI compound as its canonical
SMILES code and as five randomised SMILES codes of RDKit (random seed 42) and computed the counts of the reference
implementation with the intra-substructure filter (intra, both) for each of them and without it (none, inter) for the
canonical one; both files are compressed with `gzip -n`:

| File | Content |
| --- | --- |
| `atom_order_smiles.tsv.gz` | the six SMILES codes of every compound (`chebi_smiles.tsv` of the README procedure) |
| `atom_order_python.tsv.gz` | the counts of the reference implementation for every SMILES code and filter mode (`chebi_py.tsv`) |

The counts are licensed like the code (MIT); the SMILES codes are derived from ChEBI and keep its licence
([CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)).
