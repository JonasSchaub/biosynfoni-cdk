"""Changes of every Biosynfoni key between the original and the refined fingerprint (Fig. 2a): for every key, the number
of compounds whose count changes, split into compounds with a lower and a higher count with the refined patterns, and
the sum of the counts over all compounds with both pattern sets. Without overlap filters, every key is counted
independently of the other keys, so the change of a key results only from its own refined pattern. The first row
("any key") gives the number of compounds with at least one changed count.

Usage: python3 -I key_statistics.py <counts_original.tsv> <counts_refined.tsv> <output.tsv>
The count files are those of data/counts (CountMatrix counts), e.g. chebi_3star_original.tsv and
chebi_3star_variants.tsv.
"""
import csv
import sys


def read_counts(path):
    with open(path) as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader)
        rows = [(row[0], [int(x) for x in row[1:]]) for row in reader]
    return header[1:], rows


def main(original_path, refined_path, out_path):
    keys, original = read_counts(original_path)
    keys_refined, refined = read_counts(refined_path)
    assert keys == keys_refined and [r[0] for r in original] == [r[0] for r in refined]
    any_change = sum(o != r for (_, o), (_, r) in zip(original, refined))
    with open(out_path, "w") as out:
        out.write("key\tcompounds\tchanged\tlower\thigher\tsum_original\tsum_refined\n")
        out.write(f"any key\t{len(original)}\t{any_change}\t\t\t\t\n")
        for j, key in enumerate(keys):
            lower = sum(r[j] < o[j] for (_, o), (_, r) in zip(original, refined))
            higher = sum(r[j] > o[j] for (_, o), (_, r) in zip(original, refined))
            out.write(f"{key}\t{len(original)}\t{lower + higher}\t{lower}\t{higher}\t"
                      f"{sum(o[j] for _, o in original)}\t{sum(r[j] for _, r in refined)}\n")
    print(f"{any_change:,} of {len(original):,} compounds with at least one changed count")


if __name__ == "__main__":
    main(*sys.argv[1:4])
