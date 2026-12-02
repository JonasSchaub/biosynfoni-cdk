"""Composes the match-example figure (a-d left, e-h right; a-f original patterns that match beyond the key name,
g-h original patterns that miss structures the key name describes) from the depictions of MatchExamples.java (all matches of a key highlighted
together): one row per example, original pattern left, variant right, the number of matches below each depiction.
The key name is written above each pair; the molecule names are given in the figure caption.
Usage: python3 -I figure1.py <output folder of MatchExamples> <target folder> (writes match_examples.png/.svg)"""
import csv
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.image as mpimg

LEFT = ["glucopyranose", "tryptamine", "methyl_phosphate", "naphthalene"]  # a-d: original patterns that match beyond the key name
RIGHT = ["menthol", "chloramphenicol", "L-DOPA", "dihydroartemisinin"]  # e-f: likewise; g-h: original patterns that miss what the name describes
# name of the key whose pattern is shown, written above each pair (the molecule names are in the caption)
KEY = {"glucopyranose": "Open-chain hexose (C6O6)", "tryptamine": "Phenyl-C2-N unit", "methyl_phosphate": "Phosphate",
       "naphthalene": "Carbocycle C10", "L-DOPA": "Non-standard amino acid", "dihydroartemisinin": "Hydroxyl group",
       "menthol": "Phenyl-C2 unit", "chloramphenicol": "Hydroxyl group"}

out, target = sys.argv[1], sys.argv[2]
counts = {(r["example"], r["pattern set"]): int(r["matches"]) for r in csv.DictReader(open(f"{out}/counts.tsv"), delimiter="\t")}
fig = plt.figure(figsize=(7.4, 8.4))
# five columns: two per block and a narrow spacer with the separator line
grid = fig.add_gridspec(4, 5, width_ratios=[1, 1, 0.08, 1, 1], left=0.01, right=0.995, top=0.925, bottom=0.025,
                        wspace=0.04, hspace=0.42)
columns = {0: (0, 1), 1: (3, 4)}
for block, names in enumerate((LEFT, RIGHT)):
    for i, name in enumerate(names):
        pair = []
        for j, pattern_set in enumerate(("original", "variant")):
            ax = fig.add_subplot(grid[i, columns[block][j]])
            pair.append(ax)
            ax.imshow(mpimg.imread(f"{out}/{name}_{pattern_set}.png"))
            ax.set_xticks([]); ax.set_yticks([])
            for side in ax.spines.values():
                side.set_visible(False)
            n = counts[(name, pattern_set)]
            ax.set_xlabel(f"{n} match" + ("" if n == 1 else "es"), fontsize=8.5, labelpad=1)
            if i == 0:
                ax.text(0.5, 1.30, "Original pattern" if pattern_set == "original" else "Variant", transform=ax.transAxes,
                        fontsize=9.5, fontweight="bold", ha="center", va="bottom", color="#555555")
        # key name above the pair, with the panel letter
        left, right = pair[0].get_position(), pair[1].get_position()
        fig.text((left.x0 + right.x1) / 2, left.y1 + 0.006, f"{'abcdefgh'[4 * block + i]}   {KEY[name]}", fontsize=11.5,
                 fontweight="bold", ha="center", va="bottom")
spacer = grid[0, 2].get_position(fig)
x = (spacer.x0 + spacer.x1) / 2
fig.add_artist(plt.Line2D([x, x], [0.025, 0.975], color="#c8c8c8", lw=0.8))
fig.savefig(f"{target}/match_examples.png", dpi=300)
fig.savefig(f"{target}/match_examples.svg")
