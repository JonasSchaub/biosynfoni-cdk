"""Fig. 2 of the brief report. (a) Number of ChEBI three-star compounds whose count of each key changes between the
original and the refined patterns, split into a lower (solid) and a higher (hatched) count with the refined patterns,
and the number of compounds with at least one changed count (top bar); no overlap filters; output of key_statistics.py.
(b, inset in the free space of a) F1 score of the class prediction per class, one dot per fold of the five-fold
cross-validation and pattern set, drawn as Fig. 3b of the original study (colour legend instead of axis labels).
Usage: python3 -I figure2.py <key_statistics.tsv of key_statistics.py> <classification_metrics_per_fold.tsv of
classification.py> <output file without extension; .png and .svg are written>"""
import csv
import sys
from collections import defaultdict
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter

# key names as in Table 1
NAMES = {"co_nadh": "NADH", "allstnd_aminos": "Standard amino acid", "nonstnd_aminos": "Non-standard amino acid",
         "s_openpyr_C6O6": "Open-chain hexose (C6O6)", "s_openfur_C5O5": "Open-chain pentose (C5O5)",
         "d_phenylC2N_9": "Phenyl-C2-N unit", "d_phenylC3_9_strict": "Phenyl-C3 unit",
         "d_phenylC2_8_strict": "Phenyl-C2 unit", "d_phenylC1_7_strict": "Phenyl-C1 unit",
         "d2_methylmalonyl_C3": "Methylmalonyl (C3)", "phosphate_2": "Phosphate", "sulfonate_2": "Sulfonate",
         "n_nitrate_1": "Terminal nitrogen", "o_ether_1": "Ether oxygen", "o_hydroxyl_1": "Hydroxyl group"}
NAMES.update({f"r_c{n}": f"Carbocycle C{n}" for n in range(3, 11)})
BLUE, LIGHT_BLUE, GREY = "#2a78d6", "#9ec5f4", "#8a8a85"

rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
total, any_change = int(rows[0]["compounds"]), int(rows[0]["changed"])
keys = sorted((r for r in rows[1:] if int(r["changed"]) > 0), key=lambda r: -int(r["changed"]))
labels = ["Any key"] + [NAMES[r["key"]] for r in keys]
lower = [0] + [int(r["lower"]) for r in keys]
higher = [0] + [int(r["higher"]) for r in keys]
values = [any_change] + [int(r["changed"]) for r in keys]

f1 = defaultdict(list)
classes = []
for r in csv.DictReader(open(sys.argv[2]), delimiter="\t"):
    f1[(r["class"], r["fingerprint"])].append(float(r["f1"]))
    if r["class"] not in classes:
        classes.append(r["class"])
# original patterns: dark orange circles, refined patterns: blue triangles (distinguishable without colour)
SETS = {"original": ("#c25e00", "original patterns", "o"), "variant": ("#2b5a8c", "refined patterns", "^")}

fig, ax = plt.subplots(figsize=(7.2, 6.4))
y = [0] + [i + 0.5 for i in range(1, len(labels))]  # small gap below the bar of any key
ax.barh(y[:1], values[:1], color=GREY, height=0.7)
ax.barh(y[1:], lower[1:], color=BLUE, height=0.7)
ax.barh(y[1:], higher[1:], left=lower[1:], color=LIGHT_BLUE, edgecolor=BLUE, hatch="////", linewidth=0.6, height=0.7)
ax.legend(handles=[Patch(color=BLUE, label="lower count with the refined patterns"),
                   Patch(facecolor=LIGHT_BLUE, edgecolor=BLUE, hatch="////", linewidth=0.6,
                         label="higher count with the refined patterns")],
          fontsize=7.5, frameon=False, loc="upper right", bbox_to_anchor=(0.93, 0.92))
for yi, v in zip(y, values):
    share = 100 * v / total
    text = "0" if v == 0 else f"{v:,}" + (f" ({share:.0f}%)" if share >= 1 else f" ({share:.1f}%)" if share >= 0.05 else " (<0.1%)")
    ax.text(v + total * 0.006, yi, text, va="center", fontsize=8, color="#3b3b3b")
ax.set_yticks(y, labels, fontsize=8.5)
ax.get_yticklabels()[0].set_fontweight("bold")
ax.invert_yaxis()
ax.set_xlim(0, total * 1.03)
# reference: all compounds of the data set
ax.axvline(total, ymin=0, ymax=0.97, color="#b5b5b5", lw=0.9, ls="--", zorder=0)
# label above the end of the line (x in data, y in axes coordinates), so that the line does not run through it
ax.text(total, 0.985, f"all {total:,}", transform=ax.get_xaxis_transform(), ha="center", va="bottom",
        fontsize=7.5, color="#7a7a7a", clip_on=False)
ax.set_xlabel(f"ChEBI three-star compounds with changed counts (of {total:,})", fontsize=8.5)
# thousands separated by commas, as in the text
ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{int(x):,}"))
ax.tick_params(axis="x", labelsize=8)
for side in ("top", "right"):
    ax.spines[side].set_visible(False)
ax.text(-0.27, 1.02, "a", transform=ax.transAxes, fontsize=13, fontweight="bold", va="bottom")

# inset in the free lower right part of the bar chart: F1 per class as in Fig. 3b of the original study
inset = ax.inset_axes([0.39, 0.17, 0.55, 0.40])
for i, class_name in enumerate(classes):
    for offset, fp_name in ((-0.17, "original"), (0.17, "variant")):
        values_f1 = f1[(class_name, fp_name)]
        inset.scatter([i + offset] * len(values_f1), values_f1, s=14, alpha=0.75, color=SETS[fp_name][0],
                      marker=SETS[fp_name][2], edgecolors="none")
    if i > 0:
        inset.axvline(i - 0.5, color="#bdbdbd", lw=0.6)
SHORT = {"alkaloid": "alkaloid", "amino_acid": "amino\nacid", "carbohydrate": "carbo-\nhydrate", "fatty_acid": "fatty\nacid",
         "isoprenoid": "iso-\nprenoid", "phenylpropanoid": "phenyl-\npropanoid", "polyketide": "poly-\nketide"}
inset.set_xticks(range(len(classes)), [SHORT.get(c, c) for c in classes], fontsize=6.2)
inset.set_xlim(-0.5, len(classes) - 0.5)
inset.set_ylim(0.71, 1.02)
inset.set_ylabel("F1 score", fontsize=7.5)
inset.tick_params(axis="y", labelsize=7)
inset.tick_params(axis="x", length=0)
inset.grid(True, axis="y", linestyle="--", alpha=0.5)
for fp_name, (colour, label, marker) in SETS.items():
    inset.scatter([], [], s=16, color=colour, marker=marker, label=label)
inset.legend(fontsize=7, frameon=False, ncol=2, loc="lower left", bbox_to_anchor=(0.0, 1.0), handletextpad=0.2, columnspacing=1.0)
inset.text(-0.13, 1.10, "b", transform=inset.transAxes, fontsize=13, fontweight="bold", va="bottom")
fig.tight_layout()
for ext in ("png", "svg"):
    fig.savefig(f"{sys.argv[3]}.{ext}", dpi=300)
print(sys.argv[3], "written; classes", len(classes), "; total", total, "any change", any_change)
