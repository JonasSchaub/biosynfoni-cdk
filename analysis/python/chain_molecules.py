"""Distinct molecules of the biosynthetic reaction chains of the original study (Zenodo 14791205,
biosynthetic_chains_smiles.tsv), in the order of their first occurrence: writes input/chain_molecules.tsv
(molecule index, SMILES as given in the chain table), the input of the count matrices of the chain molecules.

Usage: python3 -I chain_molecules.py <biosynthetic_chains_smiles.tsv> <chain_molecules.tsv>
"""
import csv
import sys


def main(chains_tsv, out_tsv):
    smiles = []
    seen = set()
    for row in csv.reader(open(chains_tsv), delimiter="\t"):
        for s in row:
            if s and s not in seen:
                seen.add(s)
                smiles.append(s)
    with open(out_tsv, "w") as out:
        out.write("molecule_index\tsmiles\n")
        for i, s in enumerate(smiles):
            out.write(f"{i}\t{s}\n")
    print(f"{len(smiles)} distinct molecules")


if __name__ == "__main__":
    main(*sys.argv[1:])
