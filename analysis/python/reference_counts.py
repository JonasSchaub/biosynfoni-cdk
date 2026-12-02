"""Writes the counts of the Python reference implementation of Biosynfoni (full_1103, RDKit) for the SMILES codes of a
compound list, without overlap filters, in the format of the count files in data/counts (Reproducibility), so that
they can be compared with the original counts of the fingerprinter by cmp. Needs the Python environment of Biosynfoni
(https://github.com/lucinamay/biosynfoni).

Usage: <Biosynfoni python> -I reference_counts.py <compounds.tsv> <counts_original.tsv> <reference_out.tsv>
The header of <counts_original.tsv> is copied, so that equal counts give byte-identical files.
"""
import sys
from rdkit import Chem, RDLogger
from biosynfoni.concerto_fp import Biosynfoni

RDLogger.DisableLog("rdApp.*")


def main(compounds_path, counts_path, out_path):
    with open(counts_path) as f:
        header = f.readline()
    with open(compounds_path) as f, open(out_path, "w") as out:
        next(f)
        out.write(header)
        for line in f:
            fields = line.rstrip("\n").split("\t")
            fingerprint = Biosynfoni(Chem.MolFromSmiles(fields[1]), intersub_overlap=True,
                                     intrasub_overlap=True).fingerprint
            out.write(fields[0] + "\t" + "\t".join(str(x) for x in fingerprint) + "\n")


if __name__ == "__main__":
    main(*sys.argv[1:4])
