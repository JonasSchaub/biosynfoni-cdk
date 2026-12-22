# biosynfoni-cdk

Stand-alone Biosynfoni fingerprinter based on the [Chemistry Development Kit (CDK)](https://cdk.github.io), and the
analyses of the brief report "Implementation and refinement of the Biosynfoni fingerprint in the molecular
fragmentation framework MORTAR".

[Biosynfoni](https://github.com/lucinamay/biosynfoni) (Nollen et al., J Cheminform 17:136, 2025,
doi:10.1186/s13321-025-01081-6) is a count fingerprint of 39 substructure keys named after biosynthetic building
blocks. This repository provides it for the CDK with two pattern sets:

- **original**: the SMARTS patterns of the reference implementation (version `full_1103`);
- **refined** (default): the patterns with 12 refinements (pattern variants) that make them match what their key names
  state, e.g. open-chain sugar patterns that no longer match sugar rings, one phosphate per phosphorus atom, and ring
  keys determined by ring perception instead of cyclic SMARTS paths.

The fingerprint keeps its 39 positions and their order in both cases.

## Relation to MORTAR and the CDK

The same keys, patterns, matching, and overlap filters are implemented in the Biosynfoni fragmenter of
[MORTAR](https://github.com/FelixBaensch/MORTAR), which returns every match as a fragment, so that the matches can be
inspected in the GUI; there, each of the 12 pattern variants can also be switched on separately. The fingerprinter is
the Biosynfoni fingerprinter for the CDK by Marlon Raffelt, Manuel Schauer and Jonas Schaub with the refined patterns
of this work, which we intend to contribute to the CDK; its source file and test are therefore included unchanged, in
the package of the CDK (`org.openscience.cdk.fingerprint`).

## Usage

Requirements: Java 17 or later, Maven.

```bash
mvn test
```

```java
// org.openscience.cdk.fingerprint.BiosynfoniFingerprinter
BiosynfoniFingerprinter refined = new BiosynfoniFingerprinter();                       // refined, no overlap filters
BiosynfoniFingerprinter original = new BiosynfoniFingerprinter(false, false, true);    // original patterns
ICountFingerprint counts = refined.getCountFingerprint(molecule);   // count of key i: counts.getCountForHash(i)
```

The two optional overlap filters of the reference implementation are the first two constructor arguments
(intra-substructure, inter-substructure). The intra-substructure filter selects the matches in a canonical atom order,
so the counts do not depend on the input atom order. Explicit hydrogen atoms are suppressed before matching. The class
documentation describes every key, its refinement, and the differences to the reference implementation.

## Reproducing the analyses

```bash
./run_analyses.sh
```

downloads the reaction chains of the original study from Zenodo (they come from MetaCyc, whose licence does not
allow redistribution, so they are not included) and computes, from `data/input`, the count matrices in `data/counts`
and the numbers, figures, and tables of the brief report in `out/` ([REPRODUCIBILITY.md](REPRODUCIBILITY.md) lists every result of the brief report with its command): changes of every key between the pattern sets (`out/key_statistics.tsv`, Fig. 2a), class prediction
(`out/classification`, Fig. 2b), similarity along the reaction chains (`out/chains`, Additional file 1), match
examples (Fig. 1), Table 1, the pattern variants with example matches (Additional file 2), and the run time. Requirements: Java 17 or later, Maven, Python 3 with the packages in
`requirements.txt` (tested with Python 3.12; `pip install -r requirements.txt`). The whole run
takes about 7 min on a laptop (Apple M4 Pro), mostly for the count fingerprints and the run-time measurement.

Atom-order test (Reproducibility section): the SMILES codes of the six atom orders and the counts of the Python
reference implementation are computed with the Python environment of [Biosynfoni](https://github.com/lucinamay/biosynfoni)
(RDKit), or taken from `data/reference`, where they are stored:

```bash
mkdir -p out/atom_order && cd out/atom_order
# either with the Python environment of Biosynfoni
tail -n +2 ../../data/input/chebi_labelled_compounds.tsv | awk -F'\t' '{print $2"\t"$1}' > chebi_input.smi
<Biosynfoni python> -I ../../analysis/python/atom_order_reference.py chebi_input.smi chebi chebi_smiles.tsv chebi_py.tsv
# or without it
gunzip -c ../../data/reference/atom_order_smiles.tsv.gz > chebi_smiles.tsv
gunzip -c ../../data/reference/atom_order_python.tsv.gz > chebi_py.tsv
# then
java -cp "../../target/classes:$(cat ../../target/classpath.txt)" \
    de.unijena.cheminf.biosynfoni.analysis.AtomOrderCounts chebi_smiles.tsv chebi_fingerprinter.tsv
python3 -I ../../analysis/python/atom_order_compare.py chebi
python3 -I ../../analysis/python/atom_order_range.py chebi
```

| Folder | Content |
| --- | --- |
| `src/main/java/org/openscience/cdk/fingerprint` | the fingerprinter, as contributed to the CDK |
| `src/main/java/de/unijena/cheminf/biosynfoni/analysis` | programs of the analyses (count matrices, atom-order counts, SMARTS export, match examples, run time) |
| `src/test/java/org/openscience/cdk/fingerprint` | tests of the fingerprinter, as contributed to the CDK |
| `analysis/python` | statistics, figures, and tables; preparation of the labelled ChEBI compounds and the chain molecules; counts and atom orders of the Python reference implementation |
| `data/input` | input data with their sources and preparation, see `data/README.md` |
| `data/counts` | count fingerprints of all input compounds, original and refined |
| `data/reference` | results of the Python reference implementation: counts of the labelled ChEBI compounds and the chain molecules, SMILES codes and counts of the atom-order test |

## Verification

- The original fingerprint equals the Python reference implementation (version full_1103, commit 0ba4620 of
  https://github.com/lucinamay/biosynfoni, RDKit 2025.03.6) for all 16,822 labelled ChEBI compounds, without overlap
  filters and with the inter-substructure filter, and for all 2,752 molecules of the reaction chains without
  filters. The reference counts without filters are stored in `data/reference`, so that `cmp` with `data/counts`
  checks this without RDKit.

## Authors and citation

Manuel Schauer, Marlon Raffelt, Achim Zielesny (Westphalian University of Applied Sciences), Christoph Steinbeck, and
Jonas Schaub (Friedrich Schiller University Jena). Please cite the brief report (in preparation) and this repository
(see `CITATION.cff`).

## Licence

The code (Java and Python) and the count fingerprints in `data/counts` and `data/reference` are licensed under the MIT
License (see `LICENSE`). Excepted are the fingerprinter and its test: they keep the header of the CDK and are licensed
under the GNU Lesser General Public License, version 2.1 or later (see `LICENSE-LGPL-2.1`). The original SMARTS
patterns are taken from Biosynfoni (MIT licence, see `NOTICE`). The data in `data/input` and the SMILES codes of the
atom-order test in `data/reference` keep their licences as given in `data/README.md`.
