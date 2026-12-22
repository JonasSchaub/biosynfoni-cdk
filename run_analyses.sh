#!/bin/sh
# Recomputes the counts, numbers, figures, and tables of the brief report from data/input (see README.md).
# Requirements: Java 17+, Maven, Python 3 with the packages in requirements.txt, internet access for the download of the
# reaction chains (Zenodo).
set -e
cd "$(dirname "$0")"
mvn -q compile dependency:build-classpath -Dmdep.outputFile=target/classpath.txt
CP="target/classes:$(cat target/classpath.txt)"
OUT=out
mkdir -p "$OUT" data/counts
run() { java -cp "$CP" "de.unijena.cheminf.biosynfoni.analysis.$@"; }

# reaction chains of the original study (from MetaCyc, not included): download from Zenodo, distinct chain molecules
[ -f data/input/biosynthetic_chains_smiles.tsv ] \
    || python3 -I analysis/python/download_chains.py data/input/biosynthetic_chains_smiles.tsv
python3 -I analysis/python/chain_molecules.py data/input/biosynthetic_chains_smiles.tsv data/input/chain_molecules.tsv

# count fingerprints (data/counts), original and refined (all 12 pattern variants), without overlap filters
for SET in chebi_labelled chebi_3star; do
    run CountMatrix counts "data/input/${SET}_compounds.tsv" "data/counts/$SET"
done
run CountMatrix counts data/input/chain_molecules.tsv data/counts/chain_molecules
# compounds with changed counts (text)
python3 -I analysis/python/changed_compounds.py data > "$OUT/changed_compounds.txt"

# changes of every key between the original and the refined patterns (text, Fig. 2a)
python3 -I analysis/python/key_statistics.py data/counts/chebi_3star_original.tsv data/counts/chebi_3star_variants.tsv \
    "$OUT/key_statistics.tsv"
# class prediction (text, Fig. 2b) and Fig. 2
python3 -I analysis/python/classification.py data "$OUT/classification"
python3 -I analysis/python/figure2.py "$OUT/key_statistics.tsv" \
    "$OUT/classification/classification_metrics_per_fold.tsv" "$OUT/Figure_2"
# reaction chains (text, Additional file 1)
python3 -I analysis/python/reaction_chains.py data "$OUT/chains"
python3 -I analysis/python/additional_file_1.py "$OUT/chains/biosynthetic_similarity_original_vs_variant.png" \
    "$OUT/Additional_file_1.pdf"
# Fig. 1
mkdir -p "$OUT/match_examples"
run MatchExamples "$OUT/match_examples"
python3 -I analysis/python/figure1.py "$OUT/match_examples" "$OUT"
# Table 1
run ExportSmarts "$OUT/smarts.tsv"
python3 -I analysis/python/table1.py "$OUT/smarts.tsv" "$OUT/table1"
# Additional file 2 (pattern variants with example matches, after the key statistics)
mkdir -p "$OUT/variant_examples"
run VariantExamples "$OUT/variant_examples"
python3 -I analysis/python/additional_file_2.py "$OUT/variant_examples" "$OUT/key_statistics.tsv" \
    "$OUT/Additional_file_2.pdf"
# run time (text)
run FingerprintRuntime data/input/chebi_labelled_compounds.tsv > "$OUT/runtime.txt"
echo "done, results in $OUT and data/counts"
