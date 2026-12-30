# Results of the brief report and how to reproduce them

Every number, figure, and table of the brief report, with the command that reproduces it from the root of this
repository and the place where the result is printed or written. `run_analyses.sh` runs all steps marked "pipeline"
in one go (about 7 min on an Apple M4 Pro); the other steps need additional software or data, as stated. The folder `out/` is created by
these runs and is not part of the repository; `data/counts` and `data/reference` are.

Abbreviations of the commands:

```bash
mvn -q compile dependency:build-classpath -Dmdep.outputFile=target/classpath.txt   # once
CP="target/classes:$(cat target/classpath.txt)"
run() { java -cp "$CP" "de.unijena.cheminf.biosynfoni.analysis.$@"; }
BIOSYNFONI_PYTHON=<python of the Biosynfoni environment>   # https://github.com/lucinamay/biosynfoni, commit 0ba4620, RDKit 2025.03.6
```

## Reproducibility section (and abstract)

| # | Result | Value | Reproduce | Read |
| --- | --- | --- | --- | --- |
| 1 | original fingerprint equals the Python reference, without filters, labelled ChEBI compounds | 16,822 of 16,822 | `$BIOSYNFONI_PYTHON -I analysis/python/reference_counts.py data/input/chebi_labelled_compounds.tsv data/counts/chebi_labelled_original.tsv data/reference/chebi_labelled_python.tsv`, then `cmp data/reference/chebi_labelled_python.tsv data/counts/chebi_labelled_original.tsv` (the `cmp` alone checks the stored reference counts without RDKit) | no output of `cmp` |
| 2 | the same with the inter-substructure filter | 16,822 of 16,822 | atom-order procedure (row 4) | `atom_order_compare.py`: "inter canonical SMILES: identical 16822/16822" |
| 3 | original fingerprint equals the Python reference, without filters, molecules of the reaction chains | 2,752 of 2,752 | `$BIOSYNFONI_PYTHON -I analysis/python/reference_counts.py data/input/chain_molecules.tsv data/counts/chain_molecules_original.tsv data/reference/chain_molecules_python.tsv`, then `cmp data/reference/chain_molecules_python.tsv data/counts/chain_molecules_original.tsv` (as row 1) | no output of `cmp` |
| 4 | intra-substructure filter, six atom orders per compound (canonical and five randomised SMILES of RDKit, seed 42): order-dependent compounds in the reference implementation; in ours | 13,633 (81%), mostly ethyl, acetyl, isoprene; ours 0 | atom-order procedure in the README (`atom_order_reference.py` with `$BIOSYNFONI_PYTHON`, or without RDKit the stored results in `data/reference`; then `AtomOrderCounts`, `atom_order_compare.py`, `atom_order_range.py`) | `atom_order_compare.py`: "intra … input-order dependent (6 atom orders): Python 13633, fingerprinter 0" and its key list |
| 5 | largest difference of one key between atom orders | 25 | as row 4 | `atom_order_range.py`: "largest spread (25, …)" |
| 6 | both filters: order-dependent compounds | 12,853 (76%); ours 0 | as row 4 | `atom_order_compare.py`: "both … Python 12853, fingerprinter 0" |
| 7 | run time, refined fingerprints of the 16,822 compounds, single thread, without and with both filters | about 10 s (Apple M4 Pro) | `run FingerprintRuntime data/input/chebi_labelled_compounds.tsv` (pipeline) | `out/runtime.txt`, rounds 1–3; depends on the computer |

## Effect of the refined patterns (and abstract)

| # | Result | Value | Reproduce | Read |
| --- | --- | --- | --- | --- |
| 8 | ChEBI three-star compounds with at least one changed count, refined vs original patterns | 35,243 of 52,578 (67%) | `python3 -I analysis/python/changed_compounds.py data` (pipeline) | printed; also first row ("any key") of `out/key_statistics.tsv` (row 11) |
| 9 | ChEBI three-star entries without a valid SMILES code | 19 of 52,597 | `run CountMatrix sdf ChEBI_complete_3star.sdf compounds.tsv` with the SDF of ChEBI release 241 (link and checksum in `data/README.md`); writes `data/input/chebi_3star_compounds.tsv` byte-identically | standard error: "52597 records, 52578 written, 19 left out" and the 19 IDs |
| 10 | labelled ChEBI compounds with at least one changed count | 13,339 of 16,822 (79%) | `changed_compounds.py` (row 8) | printed |
| 11 | ChEBI three-star compounds whose count of a key changes, per key: 21 of the 39 keys change, from 17 (NADH) to 13,040 (methylmalonyl unit), e.g. phosphate 9,099, open-chain pentose 7,840, open-chain hexose 6,628, carbocycle C10 5,084; mostly lower counts, higher counts mainly for the amino acid keys and the hydroxyl key | see `out/key_statistics.tsv` | `python3 -I analysis/python/key_statistics.py data/counts/chebi_3star_original.tsv data/counts/chebi_3star_variants.tsv out/key_statistics.tsv` (pipeline) | columns `changed`, `lower`, `higher`; Fig. 2a |
| 12 | class prediction with both fingerprints (multilabel random forests, 1,000 trees, maximum depth 100, same random five-fold split): F1 similar in all seven classes | see table | `python3 -I analysis/python/classification.py data out/classification` (pipeline) | `out/classification/classification_summary.tsv`, `classification_metrics_per_fold.tsv`; Fig. 2b |
| 13 | Tanimoto similarity along the 486 reaction chains decreases with the number of reaction steps, no marked differences between the pattern sets | see tables | `python3 -I analysis/python/reaction_chains.py data out/chains` (pipeline) | `out/chains/similarity_per_separation.tsv`, `separation_statistics.tsv`; Additional file 2 |
| 14 | changed compounds in the reaction chain molecules (counts in `data/counts`) | 1,930 of 2,752 | `changed_compounds.py` (row 8) | printed |

## Figures, tables, additional files

| # | Element | Reproduce | Output |
| --- | --- | --- | --- |
| 15 | Fig. 1, matches of eight keys with the original and the refined pattern, with the counts in the caption (1 → 0, 4 → 1, 2 → 0, 3 → 2, 0 → 1) | `run MatchExamples out/match_examples`; `python3 -I analysis/python/figure1.py out/match_examples out` (pipeline) | `out/match_examples.png/.svg`, counts in `out/match_examples/counts.tsv` |
| 16 | Table 1, original and refined SMARTS patterns | `run ExportSmarts out/smarts.tsv`; `python3 -I analysis/python/table1.py out/smarts.tsv out/table1` (pipeline) | `out/table1/table1.md`, `table1.tsv` |
| 17 | Fig. 2, (a) changed compounds per key, (b) F1 scores | `python3 -I analysis/python/figure2.py out/key_statistics.tsv out/classification/classification_metrics_per_fold.tsv out/Figure_2` (pipeline, after rows 11 and 12) | `out/Figure_2.png/.svg` |
| 18 | Fig. 3, Items view and settings dialog of MORTAR with the five molecules of `data/input/figure_examples.smi` marked "Fig. 3a"; text: without the aromatic phenyl ring variant, menthol has two phenyl-C2 units; L-tyrosine with the representative structure of the standard, L-DOPA with that of the non-standard amino acids | screenshots of MORTAR (branch `feat-biosynfoni-fragmenter`), not scripted; the menthol count as row 15 | `out/match_examples/counts.tsv` |
| 19 | Additional file 2, Fig. S13 | `python3 -I analysis/python/additional_file_2.py out/chains/biosynthetic_similarity_original_vs_variant.png out/Additional_file_2.pdf` (pipeline) | `out/Additional_file_2.pdf` |
| 20 | count fingerprints of all compounds (`data/counts`), original and refined | `run CountMatrix counts data/input/<set>_compounds.tsv data/counts/<set>` for `chebi_labelled` and `chebi_3star`, and `run CountMatrix counts data/input/chain_molecules.tsv data/counts/chain_molecules` (pipeline) | `data/counts/` |
| 21 | input of the reaction chains (from MetaCyc, not included): download from Zenodo and the distinct chain molecules | `python3 -I analysis/python/download_chains.py data/input/biosynthetic_chains_smiles.tsv` (MD5 checked), then `python3 -I analysis/python/chain_molecules.py data/input/biosynthetic_chains_smiles.tsv data/input/chain_molecules.tsv` (pipeline; needed before rows 3, 13, and 20) | `data/input/biosynthetic_chains_smiles.tsv`, `data/input/chain_molecules.tsv` |
| 22 | input of the class prediction: the labelled ChEBI compounds | `$BIOSYNFONI_PYTHON -I analysis/python/prepare_chebi_labelled.py ChEBI_complete_3star.sdf.gz ChEBI_3star_classifications.tsv data/input/chebi_labelled_compounds.tsv` with the SDF of ChEBI release 241 and the class annotations of Zenodo 14791205 (links in `data/README.md`); writes the file byte-identically with RDKit 2025.03.6 | `data/input/chebi_labelled_compounds.tsv` |
| 23 | Additional file 1, Figs. S1 to S12: every pattern variant with problem, refinement, reason, changed ChEBI three-star compounds per key (as in Fig. 2a), and 50 example molecules with the matches of the original and the refined pattern | `run VariantExamples out/variant_examples` (checks every count against the fingerprinter); `python3 -I analysis/python/additional_file_1.py out/variant_examples out/key_statistics.tsv out/Additional_file_1.pdf` (pipeline, after row 11) | `out/Additional_file_1.pdf`, counts in `out/variant_examples/examples.tsv` |

The statements on the patterns themselves (39 keys, refined patterns that change 14 SMARTS patterns and the matching of
the 8 ring keys, the examples of the refinements) are covered by the tests in `src/test/java`, e.g.
`testOriginalVersusRefined`, `testRefinedCounts`, and `testOriginalFingerprintSetting` (`mvn test`).
