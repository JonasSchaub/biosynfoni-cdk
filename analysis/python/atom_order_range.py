"""Spread of the counts of the Python reference implementation over the six atom orders of the atom-order test
(Reproducibility), for the modes with the intra-substructure filter (intra, both): for every key count, whether the
count of the fingerprinter lies between the minimum and the maximum of the six reference counts; the distribution of
the spreads (maximum minus minimum) and the largest spread with its compound and key.

Usage: python3 -I atom_order_range.py <set name, e.g. chebi> (reads <set>_py.tsv of atom_order_reference.py and
<set>_fingerprinter.tsv of AtomOrderCounts.java in the current folder)
"""
import csv, sys
from collections import Counter
def load(path):
    d = {}
    with open(path) as f:
        r = csv.reader(f, delimiter="\t"); h = next(r); labels = h[4:]
        for row in r: d[(row[1], int(row[2]), row[3])] = tuple(int(x) for x in row[4:])
    return labels, d
for s in sys.argv[1:]:
    labels, py = load(f"{s}_py.tsv"); _, mo = load(f"{s}_fingerprinter.tsv")
    ids = sorted({k[0] for k in py})
    for mode in ("intra", "both"):
        inside = outside = 0; spread = Counter(); maxspread = (0, None, None)
        for i in ids:
            for j, l in enumerate(labels):
                vals = [py[(i, v, mode)][j] for v in range(6)]
                lo, hi, m = min(vals), max(vals), mo[(i, 0, mode)][j]
                if lo <= m <= hi: inside += 1
                else: outside += 1
                if hi - lo > 0: spread[hi - lo] += 1
                if hi - lo > maxspread[0]: maxspread = (hi - lo, i, l)
        print(f"{s} {mode}: fingerprinter count within Python min-max over 6 orders: {inside}/{inside+outside} key counts; spread distribution {dict(sorted(spread.items())[:6])}; largest spread {maxspread}")
