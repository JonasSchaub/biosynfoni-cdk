"""Number of compounds with at least one changed count between the original and the refined fingerprint (all 13
pattern variants), per count set in data/counts (Effect of the pattern variants).

Usage: python3 -I changed_compounds.py <data folder>
"""
import sys
from pathlib import Path


def rows(path):
    with open(path) as f:
        next(f)
        return [line.rstrip("\n") for line in f]


def main(data_dir):
    for name in ("chebi_labelled", "chebi_3star", "chain_molecules"):
        original = rows(Path(data_dir) / "counts" / f"{name}_original.tsv")
        variants = rows(Path(data_dir) / "counts" / f"{name}_variants.tsv")
        changed = sum(a != b for a, b in zip(original, variants))
        print(f"{name}: {changed:,} of {len(original):,} compounds changed ({100 * changed / len(original):.0f}%)")


if __name__ == "__main__":
    main(sys.argv[1])
