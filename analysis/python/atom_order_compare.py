"""Comparison of the counts of the fingerprinter and of the Python reference implementation in the atom-order test
(Reproducibility): for every mode (none, inter, intra, both), the number of compounds whose counts are identical in the
canonical atom order, with the keys that differ; for the modes with the intra-substructure filter (intra, both), the
number of compounds whose counts depend on the atom order (six atom orders) in either implementation, the keys
concerned in the reference implementation, and the number of compounds for which the fingerprinter equals the
reference implementation in at least one of the six atom orders.

Usage: python3 -I atom_order_compare.py <set name, e.g. chebi> (reads <set>_py.tsv of atom_order_reference.py and
<set>_fingerprinter.tsv of AtomOrderCounts.java in the current folder)
"""
import csv, sys
from collections import defaultdict, Counter
def load(path):
    d = {}
    with open(path) as f:
        r = csv.reader(f, delimiter="\t"); h = next(r); labels = h[4:]
        for row in r:
            d[(row[1], int(row[2]), row[3])] = tuple(int(x) for x in row[4:])
    return labels, d
for s in sys.argv[1:]:
    labels, py = load(f"{s}_py.tsv"); _, mo = load(f"{s}_fingerprinter.tsv")
    ids = sorted({k[0] for k in py})
    print(f"=== {s}: {len(ids)} molecules")
    for mode in ("none", "inter", "intra", "both"):
        diff_mols, diff_keys = [], Counter()
        for i in ids:
            a, b = py[(i, 0, mode)], mo[(i, 0, mode)]
            if a != b:
                diff_mols.append(i)
                for l, x, y in zip(labels, a, b):
                    if x != y: diff_keys[l] += 1
        print(f"  {mode:5s} canonical SMILES: identical {len(ids)-len(diff_mols)}/{len(ids)}; differing keys: {dict(diff_keys.most_common(8))}")
        if mode in ("intra", "both"):
            py_dep = [i for i in ids if len({py[(i, v, mode)] for v in range(6)}) > 1]
            mo_dep = [i for i in ids if len({mo[(i, v, mode)] for v in range(6)}) > 1]
            dep_keys = Counter()
            for i in py_dep:
                for j, l in enumerate(labels):
                    if len({py[(i, v, mode)][j] for v in range(6)}) > 1: dep_keys[l] += 1
            within = sum(1 for i in ids if mo[(i, 0, mode)] in {py[(i, v, mode)] for v in range(6)})
            print(f"        input-order dependent (6 atom orders): Python {len(py_dep)}, fingerprinter {len(mo_dep)}; Python keys: {dict(dep_keys.most_common(6))}")
            print(f"        fingerprinter equals Python for at least one of the 6 orders: {within}/{len(ids)}")
