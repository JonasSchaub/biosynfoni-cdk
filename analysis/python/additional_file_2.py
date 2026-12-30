"""Additional file 2 of the brief report (PDF, one A4 page): Fig. S13, the ridge plot of reaction_chains.py, with its
caption.
Usage: python3 -I additional_file_2.py <biosynthetic_similarity_original_vs_variant.png> <output .pdf>"""
import sys
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt

TITLE = ("Implementation and refinement of the Biosynfoni natural product fingerprint in the molecular fragmentation "
         "framework MORTAR")
AUTHORS = "Manuel Schauer, Marlon Raffelt, Achim Zielesny, Christoph Steinbeck, Jonas Schaub"
CAPTION = ("Fig. S13 Count-based Tanimoto similarity of compound pairs along the 486 biosynthetic reaction chains of "
           "the original study (from MetaCyc), by the number of reactions between the two compounds (1 to 6), and "
           "of random compound pairs, computed with the original patterns and with all 12 pattern variants, without "
           "overlap filters. Curves are kernel density estimates; n is the number of pairs. As in the original "
           "study, pairs with a missing structure are left out, and the similarity of two empty fingerprints is "
           "set to 0. The similarity decreases with the number of reactions for both pattern sets, and the two "
           "curves are similar in every row.")

fig = plt.figure(figsize=(8.27, 11.69))
fig.text(0.08, 0.955, "Additional file 2", fontsize=15, fontweight="bold", va="top")
fig.text(0.08, 0.925, "\n".join(textwrap.wrap(TITLE, 95)), fontsize=10, va="top")
fig.text(0.08, 0.888, AUTHORS, fontsize=9, va="top", color="#444444")
ax = fig.add_axes([0.1, 0.25, 0.8, 0.62])
ax.imshow(mpimg.imread(sys.argv[1]))
ax.axis("off")
fig.text(0.08, 0.225, "\n".join(textwrap.wrap(CAPTION, 112)), fontsize=9, va="top", linespacing=1.4)
fig.savefig(sys.argv[2])
print(sys.argv[2])
